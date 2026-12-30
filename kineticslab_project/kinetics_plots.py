"""Compatibility facade for the user-supplied 2024 ``kinetics_plots.py`` API.

The old ``plot_reactions`` entry point is retained, but its numerical engine
now delegates to KineticsLab's adaptive SciPy integrator.
"""
from __future__ import annotations

import numpy as np

from kineticslab import Reaction, ReactionNetwork, simulate, plot_concentrations


def plot_reactions(
    reaction_list: list,
    initial_concentration_dict: dict,
    time_step: float = 0.01,
    time_range: list | tuple = (0, 1000),
    concentration_unit: str = "M",
    time_unit: str = "s",
    constant_concentrations: set | None = None,
    plot: set | None = None,
    return_matrices: bool = False,
):
    """Legacy wrapper with the original function's argument names.

    Unlike the original Euler implementation, the first matrix row now
    corresponds to the requested initial time, and no extra step is performed
    after the final requested time.
    """
    if time_step <= 0 or not np.isfinite(time_step):
        raise ValueError("time_step must be finite and > 0.")
    if len(time_range) != 2:
        raise ValueError("time_range must be [start, end].")
    start, end = map(float, time_range)
    if end <= start:
        raise ValueError("time_range end must exceed start.")
    constant_concentrations = set(constant_concentrations or set())
    fixed = {}
    for species in constant_concentrations:
        if species not in initial_concentration_dict:
            raise KeyError(f"Fixed species {species!r} needs an initial concentration.")
        fixed[species] = float(initial_concentration_dict[species])

    network = ReactionNetwork(reaction_list, fixed_concentrations=fixed)
    times = np.arange(start, end, time_step, dtype=float)
    if times.size == 0 or not np.isclose(times[0], start):
        times = np.insert(times, 0, start)
    result = simulate(
        network,
        initial_concentration_dict,
        (start, end),
        t_eval=times,
    )
    selected = sorted(network.species if plot is None else set(plot))
    unknown = set(selected) - set(network.species)
    if unknown:
        raise KeyError(f"Unknown species in plot selection: {sorted(unknown)}")
    figure, _ = plot_concentrations(
        result,
        species=selected,
        concentration_unit=concentration_unit,
        time_unit=time_unit,
    )
    if return_matrices:
        matrix = np.column_stack([result.concentration(name) for name in selected])
        return figure, matrix, result.time.copy()
    return figure


__all__ = ["Reaction", "ReactionNetwork", "plot_reactions"]
