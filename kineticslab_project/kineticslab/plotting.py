"""Concentration-time, phase-space, and reaction-flux visualizations."""
from __future__ import annotations

from collections.abc import Sequence
import matplotlib.pyplot as plt

from .simulation import SimulationResult


def plot_concentrations(
    result: SimulationResult,
    *,
    species: Sequence[str] | None = None,
    concentration_unit: str = "M",
    time_unit: str = "s",
    title: str = "Concentration profiles",
    ax=None,
):
    selected = list(result.species if species is None else species)
    unknown = set(selected) - set(result.species)
    if unknown:
        raise KeyError(f"Unknown species requested for plotting: {sorted(unknown)}")
    if ax is None:
        figure, ax = plt.subplots(figsize=(8.5, 5.2), constrained_layout=True)
    else:
        figure = ax.figure
    for name in selected:
        ax.plot(result.time, result.concentration(name), label=name, linewidth=2)
    ax.set_xlabel(f"Time [{time_unit}]")
    ax.set_ylabel(f"Concentration [{concentration_unit}]")
    ax.set_title(title)
    if selected:
        ax.legend(frameon=False)
    ax.grid(alpha=0.25)
    return figure, ax


def plot_phase_portrait(
    result: SimulationResult,
    x_species: str,
    y_species: str,
    *,
    concentration_unit: str = "M",
    title: str | None = None,
    ax=None,
):
    x = result.concentration(x_species)
    y = result.concentration(y_species)
    if ax is None:
        figure, ax = plt.subplots(figsize=(6.5, 5.2), constrained_layout=True)
    else:
        figure = ax.figure
    ax.plot(x, y, linewidth=1.8)
    ax.scatter([x[0]], [y[0]], marker="o", label="start", zorder=3)
    ax.scatter([x[-1]], [y[-1]], marker="x", label="end", zorder=3)
    ax.set_xlabel(f"{x_species} [{concentration_unit}]")
    ax.set_ylabel(f"{y_species} [{concentration_unit}]")
    ax.set_title(title or f"Phase portrait: {x_species} vs. {y_species}")
    ax.legend(frameon=False)
    ax.grid(alpha=0.25)
    return figure, ax


def plot_fluxes(
    result: SimulationResult,
    *,
    reaction_indices: Sequence[int] | None = None,
    direction: str = "net",
    time_unit: str = "s",
    rate_unit: str = "M/s",
    title: str | None = None,
    ax=None,
):
    """Plot forward, reverse, or net progress rates for reaction channels."""
    direction = direction.lower()
    matrices = {
        "forward": result.forward_rates,
        "reverse": result.reverse_rates,
        "net": result.net_rates,
    }
    if direction not in matrices:
        raise ValueError("direction must be 'forward', 'reverse', or 'net'.")
    matrix = matrices[direction]
    indices = list(range(matrix.shape[0])) if reaction_indices is None else list(reaction_indices)
    if any(not isinstance(index, int) or not 0 <= index < matrix.shape[0] for index in indices):
        raise IndexError("A requested reaction index is out of range.")
    if ax is None:
        figure, ax = plt.subplots(figsize=(8.5, 5.2), constrained_layout=True)
    else:
        figure = ax.figure
    for index in indices:
        ax.plot(result.time, matrix[index], label=f"Reaction {index}", linewidth=1.8)
    ax.axhline(0.0, linewidth=0.8, alpha=0.5)
    ax.set_xlabel(f"Time [{time_unit}]")
    ax.set_ylabel(f"{direction.capitalize()} progress rate [{rate_unit}]")
    ax.set_title(title or f"{direction.capitalize()} reaction fluxes")
    if indices:
        ax.legend(frameon=False)
    ax.grid(alpha=0.25)
    return figure, ax
