"""Adaptive ODE simulation and tabular result handling."""
from __future__ import annotations

from dataclasses import dataclass
import csv
from pathlib import Path
import warnings
from typing import Mapping

import numpy as np
from scipy.integrate import solve_ivp

from .network import ReactionNetwork


@dataclass
class SimulationResult:
    time: np.ndarray
    species: tuple[str, ...]
    concentrations: np.ndarray  # shape: (n_species, n_time_points)
    forward_rates: np.ndarray   # shape: (n_reactions, n_time_points)
    reverse_rates: np.ndarray   # shape: (n_reactions, n_time_points)
    net_rates: np.ndarray       # shape: (n_reactions, n_time_points)
    method: str
    success: bool
    message: str
    nfev: int
    njev: int | None
    nlu: int | None

    def concentration(self, species: str) -> np.ndarray:
        try:
            index = self.species.index(species)
        except ValueError as exc:
            raise KeyError(f"Species {species!r} is not in this result.") from exc
        return self.concentrations[index].copy()

    def to_csv(self, path: str | Path) -> Path:
        destination = Path(path)
        destination.parent.mkdir(parents=True, exist_ok=True)
        with destination.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle)
            writer.writerow(["time", *self.species])
            for column, time_value in enumerate(self.time):
                writer.writerow([
                    f"{time_value:.12g}",
                    *[f"{value:.12g}" for value in self.concentrations[:, column]],
                ])
        return destination


def simulate(
    network: ReactionNetwork,
    initial_concentrations: Mapping[str, float],
    t_span: tuple[float, float],
    *,
    t_eval: np.ndarray | None = None,
    output_points: int = 1001,
    method: str = "RK45",
    rtol: float = 1e-7,
    atol: float = 1e-10,
    max_step: float = np.inf,
    negative_warning_tolerance: float = 1e-9,
) -> SimulationResult:
    """Integrate the network with :func:`scipy.integrate.solve_ivp`.

    ``solve_ivp`` controls local integration error but does not impose a hard
    non-negativity constraint. Tiny negative values may therefore appear from
    numerical error. Kinetic rates are evaluated using non-negative trial
    concentrations; the returned state is not silently clipped.
    """
    if not isinstance(network, ReactionNetwork):
        raise TypeError("network must be a ReactionNetwork.")
    if len(t_span) != 2:
        raise ValueError("t_span must contain exactly (start_time, end_time).")
    t0, tf = map(float, t_span)
    if not np.isfinite(t0) or not np.isfinite(tf) or tf <= t0:
        raise ValueError("t_span must be finite and end_time must exceed start_time.")
    if not np.isfinite(rtol) or rtol <= 0 or not np.isfinite(atol) or atol <= 0:
        raise ValueError("rtol and atol must be finite and positive.")
    if max_step <= 0 or np.isnan(max_step):
        raise ValueError("max_step must be positive.")
    if not np.isfinite(negative_warning_tolerance) or negative_warning_tolerance < 0:
        raise ValueError("negative_warning_tolerance must be finite and non-negative.")
    if output_points < 2:
        raise ValueError("output_points must be at least 2.")

    y0 = network.initial_state(initial_concentrations)
    if t_eval is None:
        times = np.linspace(t0, tf, int(output_points))
    else:
        times = np.asarray(t_eval, dtype=float)
        if times.ndim != 1 or times.size == 0:
            raise ValueError("t_eval must be a non-empty one-dimensional array.")
        if not np.all(np.isfinite(times)):
            raise ValueError("t_eval must contain only finite values.")
        if np.any(np.diff(times) <= 0):
            raise ValueError("t_eval must be strictly increasing with no duplicates.")
        if times[0] < t0 or times[-1] > tf:
            raise ValueError("Every t_eval value must lie within t_span.")

    if y0.size:
        solution = solve_ivp(
            network.rhs,
            (t0, tf),
            y0,
            method=method,
            t_eval=times,
            rtol=rtol,
            atol=atol,
            max_step=max_step,
        )
        if not solution.success:
            raise RuntimeError(f"ODE integration failed using {method}: {solution.message}")
        output_times = solution.t
        dynamic_solution = solution.y
        nfev = int(solution.nfev)
        njev = getattr(solution, "njev", None)
        nlu = getattr(solution, "nlu", None)
        success = bool(solution.success)
        message = str(solution.message)
    else:
        # A network whose every species is fixed has no differential state.
        # Its concentration profile is constant, although reaction fluxes can
        # be nonzero because the fixed reservoirs maintain the state.
        output_times = times
        dynamic_solution = np.zeros((0, times.size), dtype=float)
        nfev, njev, nlu = 0, 0, 0
        success = True
        message = "No dynamic species; fixed-concentration state retained."

    n_times = output_times.size
    concentrations = np.zeros((len(network.species), n_times), dtype=float)
    if network.dynamic_species:
        concentrations[network._dynamic_indices, :] = dynamic_solution
    for species, value in network.fixed_concentrations.items():
        concentrations[network.species.index(species), :] = value

    forward = np.empty((len(network.reactions), n_times), dtype=float)
    reverse = np.empty_like(forward)
    for col in range(n_times):
        forward[:, col], reverse[:, col] = network.reaction_rates(concentrations[:, col])
    net = forward - reverse

    minimum = float(np.min(concentrations)) if concentrations.size else 0.0
    if minimum < -abs(negative_warning_tolerance):
        warnings.warn(
            f"The numerical trajectory reached a negative concentration ({minimum:.3g}). "
            "Try a smaller max_step, tighter tolerances, or a stiff solver such as Radau/BDF. "
            "The returned values were not clipped.",
            RuntimeWarning,
            stacklevel=2,
        )

    return SimulationResult(
        time=output_times.copy(),
        species=network.species,
        concentrations=concentrations,
        forward_rates=forward,
        reverse_rates=reverse,
        net_rates=net,
        method=method,
        success=success,
        message=message,
        nfev=nfev,
        njev=njev,
        nlu=nlu,
    )
