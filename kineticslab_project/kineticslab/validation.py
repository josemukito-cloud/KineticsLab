"""Stoichiometric and numerical validation helpers."""
from __future__ import annotations

from collections.abc import Mapping
import numpy as np

from .network import ReactionNetwork
from .reaction import Reaction
from .simulation import SimulationResult


def elemental_imbalance(
    reaction: Reaction,
    compositions: Mapping[str, Mapping[str, float]],
) -> dict[str, float]:
    """Calculate product-minus-reactant atom counts for each element.

    ``compositions`` must explicitly provide each species' elemental makeup,
    e.g. ``{'H2O': {'H': 2, 'O': 1}}``. The function does not guess a formula
    from a symbolic species label.
    """
    species_in_reaction = set(reaction.reactant_dict) | set(reaction.product_dict)
    missing = species_in_reaction - set(compositions)
    if missing:
        raise KeyError(f"Missing elemental compositions for: {sorted(missing)}")
    imbalance: dict[str, float] = {}
    for species, coefficient in reaction.product_dict.items():
        for element, count in compositions[species].items():
            imbalance[element] = imbalance.get(element, 0.0) + coefficient * float(count)
    for species, coefficient in reaction.reactant_dict.items():
        for element, count in compositions[species].items():
            imbalance[element] = imbalance.get(element, 0.0) - coefficient * float(count)
    return {element: value for element, value in sorted(imbalance.items()) if abs(value) > 1e-12}


def assert_elementally_balanced(
    reaction: Reaction,
    compositions: Mapping[str, Mapping[str, float]],
    *,
    tolerance: float = 1e-10,
) -> None:
    imbalance = elemental_imbalance(reaction, compositions)
    significant = {element: value for element, value in imbalance.items() if abs(value) > tolerance}
    if significant:
        raise ValueError(f"Reaction is not elementally balanced: {significant}")


def validate_first_order_decay(
    result: SimulationResult,
    species: str,
    initial_concentration: float,
    rate_constant: float,
    *,
    atol: float = 1e-7,
    rtol: float = 1e-5,
) -> dict[str, float | bool]:
    """Compare simulated A(t) against A0 exp(-k t)."""
    simulated = result.concentration(species)
    analytical = float(initial_concentration) * np.exp(-float(rate_constant) * result.time)
    absolute_error = np.abs(simulated - analytical)
    max_error = float(np.max(absolute_error))
    passed = bool(np.allclose(simulated, analytical, atol=atol, rtol=rtol))
    return {
        "passed": passed,
        "max_absolute_error": max_error,
        "rmse": float(np.sqrt(np.mean((simulated - analytical) ** 2))),
    }


def validate_closed_mass_conservation(
    result: SimulationResult,
    weights: Mapping[str, float],
    *,
    atol: float = 1e-8,
    rtol: float = 1e-7,
) -> dict[str, float | bool]:
    """Check whether a weighted sum of species concentrations is conserved."""
    unknown = set(weights) - set(result.species)
    if unknown:
        raise KeyError(f"Unknown species in conservation weights: {sorted(unknown)}")
    vector = np.zeros(len(result.species), dtype=float)
    for species, value in weights.items():
        vector[result.species.index(species)] = float(value)
    totals = vector @ result.concentrations
    drift = np.abs(totals - totals[0])
    return {
        "passed": bool(np.allclose(totals, totals[0], atol=atol, rtol=rtol)),
        "initial_total": float(totals[0]),
        "final_total": float(totals[-1]),
        "max_absolute_drift": float(np.max(drift)),
    }
