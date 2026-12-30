"""Mass-action reaction-network construction and ODE right-hand side."""
from __future__ import annotations

from collections.abc import Mapping, Sequence
import numpy as np

from .reaction import Reaction


class ReactionNetwork:
    """A system of coupled reactions represented by a stoichiometric matrix.

    Fixed concentrations act as chemostats: they affect rate laws but are not
    integrated. Their values are held constant by an external reservoir.
    """

    def __init__(
        self,
        reactions: Sequence[Reaction],
        *,
        fixed_concentrations: Mapping[str, float] | None = None,
    ) -> None:
        if not reactions:
            raise ValueError("At least one Reaction is required.")
        if any(not isinstance(reaction, Reaction) for reaction in reactions):
            raise TypeError("reactions must contain only Reaction objects.")
        self.reactions = tuple(reactions)
        self.fixed_concentrations = dict(fixed_concentrations or {})
        for species, value in self.fixed_concentrations.items():
            if not isinstance(species, str) or not species:
                raise ValueError("Fixed-concentration species names must be non-empty strings.")
            if not np.isfinite(value) or value < 0:
                raise ValueError(f"Fixed concentration for {species!r} must be finite and >= 0.")

        all_species = set(self.fixed_concentrations)
        for reaction in self.reactions:
            all_species.update(reaction.reactant_dict)
            all_species.update(reaction.product_dict)
            unknown_orders = (
                set(reaction.forward_orders or {}) | set(reaction.reverse_orders or {})
            ) - (set(reaction.reactant_dict) | set(reaction.product_dict))
            if unknown_orders:
                raise ValueError(
                    f"Reaction {reaction!s} has kinetic orders for species not in that reaction: "
                    f"{sorted(unknown_orders)}"
                )
        self.species = tuple(sorted(all_species))
        self.dynamic_species = tuple(
            species for species in self.species if species not in self.fixed_concentrations
        )
        self._species_index = {species: i for i, species in enumerate(self.species)}
        self._dynamic_indices = np.array(
            [self._species_index[s] for s in self.dynamic_species], dtype=int
        )

        # S[i, j] = products of species i in reaction j - reactants of species i.
        self.stoichiometric_matrix = np.zeros((len(self.species), len(self.reactions)))
        for j, reaction in enumerate(self.reactions):
            for species, coefficient in reaction.reactant_dict.items():
                self.stoichiometric_matrix[self._species_index[species], j] -= coefficient
            for species, coefficient in reaction.product_dict.items():
                self.stoichiometric_matrix[self._species_index[species], j] += coefficient

    def initial_state(self, concentrations: Mapping[str, float] | None = None) -> np.ndarray:
        supplied = dict(concentrations or {})
        unknown = set(supplied) - set(self.species)
        if unknown:
            raise ValueError(f"Initial concentrations include unknown species: {sorted(unknown)}")
        for species, fixed_value in self.fixed_concentrations.items():
            if species in supplied and not np.isclose(supplied[species], fixed_value, rtol=0, atol=1e-14):
                raise ValueError(
                    f"Initial concentration for fixed species {species!r} conflicts with its "
                    f"fixed value {fixed_value}.")
        values = []
        for species in self.dynamic_species:
            value = float(supplied.get(species, 0.0))
            if not np.isfinite(value) or value < 0:
                raise ValueError(f"Initial concentration for {species!r} must be finite and >= 0.")
            values.append(value)
        return np.asarray(values, dtype=float)

    def full_concentrations(self, dynamic_state: np.ndarray) -> np.ndarray:
        """Combine the solver state with fixed concentrations, in species order."""
        dynamic_state = np.asarray(dynamic_state, dtype=float)
        if dynamic_state.shape != (len(self.dynamic_species),):
            raise ValueError("dynamic_state has the wrong shape.")
        full = np.zeros(len(self.species), dtype=float)
        if self.dynamic_species:
            full[self._dynamic_indices] = dynamic_state
        for species, value in self.fixed_concentrations.items():
            full[self._species_index[species]] = value
        return full

    @staticmethod
    def _mass_action_rate(
        concentrations: np.ndarray,
        species_index: Mapping[str, int],
        orders: Mapping[str, float],
        rate_constant: float,
    ) -> float:
        rate = float(rate_constant)
        if rate == 0:
            return 0.0
        # solve_ivp trial stages can briefly leave the non-negative region.
        # Clipping is used only to evaluate fractional/integer powers safely;
        # the integrated state itself is not projected onto C >= 0.
        for species, order in orders.items():
            concentration = max(float(concentrations[species_index[species]]), 0.0)
            rate *= concentration ** float(order)
            if rate == 0:
                break
        return rate

    def reaction_rates(self, full_concentrations: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
        """Return forward and reverse rates for every reaction channel."""
        concentrations = np.asarray(full_concentrations, dtype=float)
        if concentrations.shape != (len(self.species),):
            raise ValueError("full_concentrations has the wrong shape.")
        forward = np.empty(len(self.reactions), dtype=float)
        reverse = np.empty(len(self.reactions), dtype=float)
        for j, reaction in enumerate(self.reactions):
            forward[j] = self._mass_action_rate(
                concentrations, self._species_index,
                reaction.forward_orders or {}, reaction.forward_rate,
            )
            reverse[j] = self._mass_action_rate(
                concentrations, self._species_index,
                reaction.reverse_orders or {}, reaction.reverse_rate,
            )
        return forward, reverse

    def rhs(self, time: float, dynamic_state: np.ndarray) -> np.ndarray:
        """Calculate dC/dt for the dynamic species at one instant."""
        del time  # Autonomous reaction networks do not explicitly depend on time.
        full = self.full_concentrations(dynamic_state)
        forward, reverse = self.reaction_rates(full)
        net_rates = forward - reverse
        derivative_full = self.stoichiometric_matrix @ net_rates
        return derivative_full[self._dynamic_indices]

    def copy_with_rates(self, rate_values: Mapping[str, float]) -> "ReactionNetwork":
        """Return a new network with selected ``r0.k_forward``/``r0.k_reverse`` values."""
        from dataclasses import replace
        updated = list(self.reactions)
        for parameter_name, value in rate_values.items():
            parts = parameter_name.split(".")
            if len(parts) != 2 or not parts[0].startswith("r"):
                raise ValueError(
                    f"Invalid parameter name {parameter_name!r}; use 'r0.k_forward' or 'r0.k_reverse'."
                )
            try:
                reaction_index = int(parts[0][1:])
            except ValueError as exc:
                raise ValueError(f"Invalid reaction index in {parameter_name!r}.") from exc
            if not 0 <= reaction_index < len(updated):
                raise IndexError(f"Reaction index in {parameter_name!r} is out of range.")
            if parts[1] not in {"k_forward", "k_reverse"}:
                raise ValueError("Rate parameter must end with '.k_forward' or '.k_reverse'.")
            if not np.isfinite(value) or value < 0:
                raise ValueError(f"Fitted rate constant {parameter_name!r} must be >= 0.")
            field = "forward_rate" if parts[1] == "k_forward" else "reverse_rate"
            updated[reaction_index] = replace(updated[reaction_index], **{field: float(value)})
        return ReactionNetwork(updated, fixed_concentrations=self.fixed_concentrations)
