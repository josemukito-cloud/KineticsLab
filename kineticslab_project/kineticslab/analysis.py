"""Steady-state, Jacobian, stability, and conservation-law analysis."""
from __future__ import annotations

from dataclasses import dataclass
import numpy as np
from scipy.linalg import null_space

from .network import ReactionNetwork
from .simulation import SimulationResult


@dataclass(frozen=True)
class SteadyStateReport:
    is_steady: bool
    final_derivative_inf_norm: float
    final_window_relative_change: float
    absolute_derivative_tolerance: float
    relative_change_tolerance: float


@dataclass(frozen=True)
class StabilityReport:
    eigenvalues: np.ndarray
    classification: str
    max_real_part: float
    jacobian: np.ndarray


def steady_state_report(
    network: ReactionNetwork,
    result: SimulationResult,
    *,
    window_points: int = 20,
    derivative_tolerance: float = 1e-8,
    relative_change_tolerance: float = 1e-4,
) -> SteadyStateReport:
    """Check whether the end of a trajectory is approximately stationary.

    The derivative threshold has concentration/time units. The window-change
    threshold is dimensionless. These are numerical criteria, not a proof that
    the system has reached a thermodynamic equilibrium.
    """
    if window_points < 2:
        raise ValueError("window_points must be at least 2.")
    if derivative_tolerance < 0 or relative_change_tolerance < 0:
        raise ValueError("Steady-state tolerances must be non-negative.")
    if len(result.time) < 2:
        raise ValueError("At least two output points are required.")

    dynamic = np.array([result.species.index(s) for s in network.dynamic_species], dtype=int)
    final_dynamic = result.concentrations[dynamic, -1]
    derivative = network.rhs(float(result.time[-1]), final_dynamic)
    derivative_norm = float(np.linalg.norm(derivative, ord=np.inf)) if derivative.size else 0.0

    start = max(0, len(result.time) - int(window_points))
    window = result.concentrations[:, start:]
    if window.shape[1] < 2:
        relative_change = np.inf
    else:
        change = np.max(window, axis=1) - np.min(window, axis=1)
        scale = np.maximum(np.max(np.abs(window), axis=1), 1e-12)
        relative_change = float(np.max(change / scale)) if len(change) else 0.0

    is_steady = (
        derivative_norm <= derivative_tolerance
        and relative_change <= relative_change_tolerance
    )
    return SteadyStateReport(
        is_steady=bool(is_steady),
        final_derivative_inf_norm=derivative_norm,
        final_window_relative_change=relative_change,
        absolute_derivative_tolerance=float(derivative_tolerance),
        relative_change_tolerance=float(relative_change_tolerance),
    )


def numerical_jacobian(
    network: ReactionNetwork,
    state: np.ndarray,
    *,
    relative_step: float | None = None,
) -> np.ndarray:
    """Estimate df/dC with a centered finite-difference approximation."""
    y = np.asarray(state, dtype=float)
    if y.shape != (len(network.dynamic_species),):
        raise ValueError("state must contain one value for each dynamic species.")
    if not np.all(np.isfinite(y)):
        raise ValueError("state must contain finite values.")
    if relative_step is None:
        relative_step = np.cbrt(np.finfo(float).eps)
    if relative_step <= 0 or not np.isfinite(relative_step):
        raise ValueError("relative_step must be finite and positive.")

    n = y.size
    jac = np.zeros((n, n), dtype=float)
    for column in range(n):
        step = float(relative_step) * max(abs(y[column]), 1e-6)
        plus = y.copy()
        minus = y.copy()
        plus[column] += step
        minus[column] -= step
        jac[:, column] = (network.rhs(0.0, plus) - network.rhs(0.0, minus)) / (2.0 * step)
    return jac


def stability_analysis(
    network: ReactionNetwork,
    state: np.ndarray,
    *,
    eigenvalue_tolerance: float = 1e-8,
) -> StabilityReport:
    """Classify local linear stability from Jacobian eigenvalues.

    All eigenvalues with negative real parts imply local asymptotic stability
    for the linearized ODE. Any positive real part implies instability. If one
    or more eigenvalues are near the imaginary axis, the linear test is
    inconclusive (often because conservation laws create zero eigenvalues).
    """
    jac = numerical_jacobian(network, state)
    eigenvalues = np.linalg.eigvals(jac)
    max_real = float(np.max(eigenvalues.real)) if eigenvalues.size else -np.inf
    min_real = float(np.min(eigenvalues.real)) if eigenvalues.size else -np.inf
    tolerance = abs(eigenvalue_tolerance)
    if eigenvalues.size == 0:
        classification = "no dynamic variables"
    elif max_real < -tolerance:
        classification = "locally asymptotically stable"
    elif min_real > tolerance:
        classification = "unstable (all modes grow)"
    elif max_real > tolerance:
        classification = "unstable (at least one growing mode)"
    else:
        # Conserved totals create neutral directions in the full state space.
        # A fixed-composition trajectory can still decay back to equilibrium.
        dynamic_stoichiometry = network.stoichiometric_matrix[network._dynamic_indices, :]
        expected_conservation_modes = (
            len(network.dynamic_species) - np.linalg.matrix_rank(dynamic_stoichiometry)
        )
        near_zero = int(np.sum(np.abs(eigenvalues) <= tolerance))
        decaying_modes = eigenvalues.real[np.abs(eigenvalues) > tolerance]
        if (
            expected_conservation_modes > 0
            and near_zero == expected_conservation_modes
            and decaying_modes.size > 0
            and np.all(decaying_modes < -tolerance)
        ):
            classification = (
                "locally asymptotically stable within its stoichiometric compatibility class "
                "(conserved directions are neutral)"
            )
        else:
            classification = "non-hyperbolic or marginal; linear test is inconclusive"
    return StabilityReport(
        eigenvalues=eigenvalues,
        classification=classification,
        max_real_part=max_real,
        jacobian=jac,
    )


def conservation_laws(network: ReactionNetwork, *, tolerance: float = 1e-10) -> np.ndarray:
    """Return a basis of vectors ``w`` satisfying ``w.T @ S = 0``.

    Each row is one linear conserved quantity: ``sum_i w[i] * C[i]``.
    These are stoichiometric invariants of the complete reaction scheme.
    Chemostatted/fixed species act as external reservoirs, so the corresponding
    quantity need not be conserved by the *integrated dynamic sub-system*.
    """
    basis_columns = null_space(network.stoichiometric_matrix.T, rcond=tolerance)
    return basis_columns.T.copy()


def conservation_drift(
    result: SimulationResult,
    law_vectors: np.ndarray,
) -> dict[str, np.ndarray | float]:
    """Evaluate conserved totals and their maximum absolute drift over time."""
    laws = np.asarray(law_vectors, dtype=float)
    if laws.ndim == 1:
        laws = laws[np.newaxis, :]
    if laws.ndim != 2 or laws.shape[1] != len(result.species):
        raise ValueError("law_vectors must have shape (n_laws, n_species).")
    totals = laws @ result.concentrations
    drift = np.max(np.abs(totals - totals[:, [0]]), axis=1) if totals.size else np.array([])
    return {
        "totals": totals,
        "max_absolute_drift_by_law": drift,
        "max_absolute_drift": float(np.max(drift)) if drift.size else 0.0,
    }
