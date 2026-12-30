"""Estimate selected reaction-rate constants from concentration-time data.

The primary backend is lmfit (when installed). A SciPy least-squares fallback
is included so the project remains testable in minimal environments.
"""
from __future__ import annotations

from dataclasses import dataclass
from collections.abc import Mapping
import warnings

import numpy as np
from scipy.optimize import least_squares

from .network import ReactionNetwork
from .simulation import simulate


@dataclass(frozen=True)
class ParameterSpec:
    value: float
    minimum: float = 0.0
    maximum: float = np.inf

    def __post_init__(self) -> None:
        if (
            not np.isfinite(self.value)
            or not np.isfinite(self.minimum)
            or np.isnan(self.maximum)
            or self.minimum < 0
        ):
            raise ValueError("Parameter value/minimum must be finite, minimum >= 0, and maximum cannot be NaN.")
        if not (self.minimum <= self.value <= self.maximum):
            raise ValueError("Parameter value must lie between minimum and maximum.")
        if self.maximum <= self.minimum:
            raise ValueError("Parameter maximum must exceed minimum.")


@dataclass
class KineticsFitResult:
    parameters: dict[str, float]
    standard_errors: dict[str, float | None]
    covariance: np.ndarray | None
    success: bool
    message: str
    backend: str
    r_squared: float
    rmse: float
    chi_square: float
    reduced_chi_square: float
    aic: float
    bic: float
    n_observations: int
    n_parameters: int


def _validate_parameter_name(name: str, network: ReactionNetwork) -> None:
    pieces = name.split(".")
    if len(pieces) != 2 or not pieces[0].startswith("r") or pieces[1] not in {"k_forward", "k_reverse"}:
        raise ValueError(f"Invalid parameter {name!r}; use 'r0.k_forward' or 'r0.k_reverse'.")
    try:
        index = int(pieces[0][1:])
    except ValueError as exc:
        raise ValueError(f"Invalid reaction index in {name!r}.") from exc
    if not 0 <= index < len(network.reactions):
        raise IndexError(f"Reaction index in {name!r} is out of range.")


def fit_rate_constants(
    network: ReactionNetwork,
    times: np.ndarray,
    observations: Mapping[str, np.ndarray],
    parameter_specs: Mapping[str, ParameterSpec],
    *,
    initial_concentrations: Mapping[str, float] | None = None,
    sigma: Mapping[str, float | np.ndarray] | None = None,
    backend: str = "auto",
    method: str = "RK45",
    rtol: float = 1e-7,
    atol: float = 1e-10,
    max_nfev: int = 500,
) -> KineticsFitResult:
    """Fit parameters named ``r0.k_forward`` / ``r1.k_reverse``.

    ``observations`` maps species names to one-dimensional measured values at
    ``times``. If ``sigma`` is supplied, residuals are divided by their known
    standard deviations. Otherwise, ordinary least squares is used.
    """
    if not observations:
        raise ValueError("At least one observed species is required.")
    if not parameter_specs:
        raise ValueError("At least one parameter must be fitted.")
    if backend not in {"auto", "lmfit", "scipy"}:
        raise ValueError("backend must be 'auto', 'lmfit', or 'scipy'.")

    time_values = np.asarray(times, dtype=float)
    if time_values.ndim != 1 or time_values.size < 2 or not np.all(np.isfinite(time_values)):
        raise ValueError("times must be a finite one-dimensional array with at least two values.")
    if np.any(np.diff(time_values) <= 0):
        raise ValueError("times must be strictly increasing.")

    obs_names = list(observations)
    observed_arrays: dict[str, np.ndarray] = {}
    sigma_arrays: dict[str, np.ndarray] = {}
    for species in obs_names:
        if species not in network.species:
            raise KeyError(f"Observed species {species!r} is not in the reaction network.")
        values = np.asarray(observations[species], dtype=float)
        if values.shape != time_values.shape or not np.all(np.isfinite(values)):
            raise ValueError(f"Observations for {species!r} must match times and be finite.")
        observed_arrays[species] = values
        if sigma is None or species not in sigma:
            sigma_arrays[species] = np.ones_like(values)
        else:
            uncertainty = np.asarray(sigma[species], dtype=float)
            if uncertainty.ndim == 0:
                uncertainty = np.full_like(values, float(uncertainty))
            if uncertainty.shape != values.shape or not np.all(np.isfinite(uncertainty)) or np.any(uncertainty <= 0):
                raise ValueError(f"sigma for {species!r} must be positive and match its observations.")
            sigma_arrays[species] = uncertainty

    names = list(parameter_specs)
    for name, spec in parameter_specs.items():
        _validate_parameter_name(name, network)
        if not isinstance(spec, ParameterSpec):
            raise TypeError("Every parameter_specs value must be a ParameterSpec.")
        if name.endswith("k_reverse"):
            rxn_index = int(name.split(".")[0][1:])
            if network.reactions[rxn_index].reverse_rate == 0 and spec.value == 0 and spec.minimum == 0:
                # It is legal to fit a currently zero reverse constant, this is a reminder only.
                pass

    def predict(values: Mapping[str, float]) -> dict[str, np.ndarray]:
        candidate = network.copy_with_rates(values)
        result = simulate(
            candidate,
            # The initial state is specified explicitly or inferred from the
            # first observation of each measured species.
            _initial_concentrations,
            (float(time_values[0]), float(time_values[-1])),
            t_eval=time_values,
            method=method,
            rtol=rtol,
            atol=atol,
        )
        return {species: result.concentration(species) for species in obs_names}

    # ``simulate`` needs an initial state. The fit API infers it from the first
    # observed value for measured species and uses zero for unmeasured species
    # unless the caller supplies the complete initial-state mapping.
    inferred_initial = {
        species: float(values[0]) for species, values in observed_arrays.items()
    }
    _initial_concentrations = dict(initial_concentrations) if initial_concentrations is not None else inferred_initial
    if not set(_initial_concentrations).issubset(set(network.species)):
        raise KeyError("initial_concentrations contains species not present in the network.")

    # When no full initial-state mapping is supplied, observed species are
    # initialized from their first measurement and unobserved species start at
    # zero. For multi-species experiments, pass initial_concentrations explicitly.
    n_obs = len(time_values) * len(obs_names)

    def residual_vector(values: Mapping[str, float]) -> np.ndarray:
        predicted = predict(values)
        pieces = []
        for species in obs_names:
            pieces.append((predicted[species] - observed_arrays[species]) / sigma_arrays[species])
        return np.concatenate(pieces)

    use_lmfit = backend in {"auto", "lmfit"}
    lmfit_module = None
    if use_lmfit:
        try:
            import lmfit as lmfit_module  # type: ignore[no-redef]
        except ImportError:
            if backend == "lmfit":
                raise ImportError("lmfit is not installed. Install it with 'python -m pip install lmfit'.")
            warnings.warn(
                "lmfit is not installed; using scipy.optimize.least_squares as a tested fallback.",
                RuntimeWarning,
                stacklevel=2,
            )
            use_lmfit = False

    if use_lmfit:
        from lmfit import Minimizer, Parameters
        params = Parameters()
        for name, spec in parameter_specs.items():
            internal_name = name.replace(".", "__")
            params.add(internal_name, value=spec.value, min=spec.minimum, max=spec.maximum)

        def lm_residual(parameters):
            values = {name: parameters[name.replace(".", "__")].value for name in names}
            return residual_vector(values)

        lm_result = Minimizer(lm_residual, params, nan_policy="raise").minimize(method="least_squares", max_nfev=max_nfev)
        fitted = {name: float(lm_result.params[name.replace(".", "__")].value) for name in names}
        errors = {
            name: (
                float(lm_result.params[name.replace(".", "__")].stderr)
                if lm_result.params[name.replace(".", "__")].stderr is not None else None
            )
            for name in names
        }
        covariance = getattr(lm_result, "covar", None)
        backend_used = "lmfit"
        success = bool(lm_result.success)
        message = str(lm_result.message)
    else:
        x0 = np.array([parameter_specs[name].value for name in names], dtype=float)
        lower = np.array([parameter_specs[name].minimum for name in names], dtype=float)
        upper = np.array([parameter_specs[name].maximum for name in names], dtype=float)

        def scipy_residual(vector):
            values = dict(zip(names, vector))
            return residual_vector(values)

        opt = least_squares(
            scipy_residual, x0, bounds=(lower, upper), max_nfev=max_nfev,
            method="trf", x_scale="jac",
        )
        fitted = dict(zip(names, map(float, opt.x)))
        errors = {name: None for name in names}
        covariance = None
        degrees_freedom = max(n_obs - len(names), 1)
        try:
            jtj_inverse = np.linalg.pinv(opt.jac.T @ opt.jac)
            covariance = jtj_inverse * (2.0 * opt.cost / degrees_freedom)
            diagonal = np.diag(covariance)
            errors = {
                name: (float(np.sqrt(value)) if value >= 0 and np.isfinite(value) else None)
                for name, value in zip(names, diagonal)
            }
        except np.linalg.LinAlgError:
            pass
        backend_used = "scipy.optimize.least_squares"
        success = bool(opt.success)
        message = str(opt.message)

    predictions = predict(fitted)
    raw_residuals = np.concatenate([
        predictions[species] - observed_arrays[species] for species in obs_names
    ])
    weighted_residuals = residual_vector(fitted)
    chi_square = float(np.sum(weighted_residuals ** 2))
    dof = max(n_obs - len(names), 1)
    reduced_chi_square = chi_square / dof
    rmse = float(np.sqrt(np.mean(raw_residuals ** 2)))
    observed_flat = np.concatenate([observed_arrays[s] for s in obs_names])
    ss_total = float(np.sum((observed_flat - np.mean(observed_flat)) ** 2))
    r_squared = 1.0 - float(np.sum(raw_residuals ** 2)) / ss_total if ss_total > 0 else float("nan")
    safe_chi = max(chi_square, np.finfo(float).tiny)
    aic = float(n_obs * np.log(safe_chi / n_obs) + 2 * len(names))
    bic = float(n_obs * np.log(safe_chi / n_obs) + len(names) * np.log(n_obs))

    return KineticsFitResult(
        parameters=fitted,
        standard_errors=errors,
        covariance=np.asarray(covariance) if covariance is not None else None,
        success=success,
        message=message,
        backend=backend_used,
        r_squared=r_squared,
        rmse=rmse,
        chi_square=chi_square,
        reduced_chi_square=reduced_chi_square,
        aic=aic,
        bic=bic,
        n_observations=n_obs,
        n_parameters=len(names),
    )


def fit_rate_constants_with_initial_state(
    network: ReactionNetwork,
    initial_concentrations: Mapping[str, float],
    times: np.ndarray,
    observations: Mapping[str, np.ndarray],
    parameter_specs: Mapping[str, ParameterSpec],
    **kwargs,
) -> KineticsFitResult:
    """Convenience wrapper for fits with a fully specified initial state."""
    return fit_rate_constants(
        network, times, observations, parameter_specs,
        initial_concentrations=initial_concentrations, **kwargs,
    )

