"""KineticsLab: reaction-network simulation, analysis, and parameter estimation."""
from .reaction import Reaction, parse_reaction
from .network import ReactionNetwork
from .simulation import SimulationResult, simulate
from .plotting import plot_concentrations, plot_phase_portrait, plot_fluxes
from .analysis import (
    SteadyStateReport,
    StabilityReport,
    conservation_drift,
    conservation_laws,
    numerical_jacobian,
    stability_analysis,
    steady_state_report,
)
from .validation import (
    assert_elementally_balanced,
    elemental_imbalance,
    validate_closed_mass_conservation,
    validate_first_order_decay,
)
from .fitting import (
    KineticsFitResult,
    ParameterSpec,
    fit_rate_constants,
    fit_rate_constants_with_initial_state,
)

__all__ = [
    "Reaction", "parse_reaction", "ReactionNetwork", "SimulationResult", "simulate",
    "plot_concentrations", "plot_phase_portrait", "plot_fluxes", "SteadyStateReport",
    "StabilityReport", "conservation_drift", "conservation_laws", "numerical_jacobian",
    "stability_analysis", "steady_state_report", "assert_elementally_balanced",
    "elemental_imbalance", "validate_closed_mass_conservation", "validate_first_order_decay",
    "KineticsFitResult", "ParameterSpec", "fit_rate_constants",
    "fit_rate_constants_with_initial_state",
]
