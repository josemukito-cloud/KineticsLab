"""Reaction definitions and lightweight reaction-string parsing."""


from dataclasses import dataclass
import re
from typing import Mapping


_NUMBER = r"(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?"
_TERM_RE = re.compile(rf"^\s*(?:(?P<coefficient>{_NUMBER})\s*)?(?P<species>[A-Za-z][A-Za-z0-9_().\[\]-]*)\s*$")
_ARROW_RE = re.compile(r"(<->|⇌|->|→)")


@dataclass(frozen=True)
class Reaction:
    """A reaction channel with independent stoichiometry and kinetic orders.

    Parameters use the legacy names from the supplied ``kinetics_plots.py``
    file. ``forward_orders`` and ``reverse_orders`` default to the corresponding
    stoichiometric coefficients (the elementary-step mass-action assumption).
    If a measured or proposed rate law is not elementary, pass explicit orders.
    """

    reactant_dict: Mapping[str, float]
    product_dict: Mapping[str, float]
    forward_rate: float
    reverse_rate: float = 0.0
    forward_orders: Mapping[str, float] | None = None
    reverse_orders: Mapping[str, float] | None = None
    name: str | None = None

    def __post_init__(self) -> None:
        reactants = _clean_stoichiometry(self.reactant_dict, "reactant")
        products = _clean_stoichiometry(self.product_dict, "product")
        if not reactants and not products:
            raise ValueError("A reaction must contain at least one species.")
        if not _is_finite_nonnegative(self.forward_rate):
            raise ValueError("forward_rate must be a finite, non-negative number.")
        if not _is_finite_nonnegative(self.reverse_rate):
            raise ValueError("reverse_rate must be a finite, non-negative number.")
        f_orders = _clean_orders(self.forward_orders, reactants, "forward")
        r_orders = _clean_orders(self.reverse_orders, products, "reverse")
        object.__setattr__(self, "reactant_dict", reactants)
        object.__setattr__(self, "product_dict", products)
        object.__setattr__(self, "forward_rate", float(self.forward_rate))
        object.__setattr__(self, "reverse_rate", float(self.reverse_rate))
        object.__setattr__(self, "forward_orders", f_orders)
        object.__setattr__(self, "reverse_orders", r_orders)

    @property
    def reactants(self) -> Mapping[str, float]:
        return self.reactant_dict

    @property
    def products(self) -> Mapping[str, float]:
        return self.product_dict

    @property
    def k_forward(self) -> float:
        return self.forward_rate

    @property
    def k_reverse(self) -> float:
        return self.reverse_rate

    def __str__(self) -> str:
        left = _format_side(self.reactant_dict)
        right = _format_side(self.product_dict)
        arrow = "<->" if self.reverse_rate > 0 else "->"
        return f"{left} {arrow} {right}".strip()

    def __repr__(self) -> str:
        return (
            "Reaction("
            f"reactant_dict={dict(self.reactant_dict)!r}, "
            f"product_dict={dict(self.product_dict)!r}, "
            f"forward_rate={self.forward_rate!r}, "
            f"reverse_rate={self.reverse_rate!r}, "
            f"forward_orders={dict(self.forward_orders)!r}, "
            f"reverse_orders={dict(self.reverse_orders)!r}, "
            f"name={self.name!r})"
        )


def _is_finite_nonnegative(value: float) -> bool:
    try:
        import math
        numeric = float(value)
        return math.isfinite(numeric) and numeric >= 0
    except (TypeError, ValueError):
        return False


def _clean_stoichiometry(values: Mapping[str, float], label: str) -> dict[str, float]:
    if not isinstance(values, Mapping):
        raise TypeError(f"{label}_dict must be a mapping of species to coefficients.")
    cleaned: dict[str, float] = {}
    for species, coefficient in values.items():
        if not isinstance(species, str) or not species.strip():
            raise ValueError(f"Every {label} species must have a non-empty string name.")
        if not _is_finite_nonnegative(coefficient) or float(coefficient) <= 0:
            raise ValueError(f"Stoichiometric coefficient for {species!r} must be finite and > 0.")
        cleaned[species.strip()] = float(coefficient)
    return cleaned


def _clean_orders(
    supplied: Mapping[str, float] | None,
    default: Mapping[str, float],
    label: str,
) -> dict[str, float]:
    values = default if supplied is None else supplied
    if not isinstance(values, Mapping):
        raise TypeError(f"{label}_orders must be a mapping of species to orders.")
    cleaned: dict[str, float] = {}
    for species, order in values.items():
        if not isinstance(species, str) or not species.strip():
            raise ValueError(f"Every kinetic-order species must have a non-empty name.")
        if not _is_finite_nonnegative(order):
            raise ValueError(f"Kinetic order for {species!r} must be finite and >= 0.")
        if float(order) > 0:
            cleaned[species.strip()] = float(order)
    return cleaned


def _format_side(side: Mapping[str, float]) -> str:
    if not side:
        return "∅"
    terms = []
    for species, coefficient in sorted(side.items()):
        coeff = int(coefficient) if float(coefficient).is_integer() else coefficient
        terms.append(f"{coeff} {species}")
    return " + ".join(terms)


def _parse_side(side: str) -> dict[str, float]:
    side = side.strip()
    if side in {"", "∅", "0"}:
        return {}
    result: dict[str, float] = {}
    for raw_term in side.split("+"):
        match = _TERM_RE.match(raw_term)
        if not match:
            raise ValueError(
                f"Could not parse reaction term {raw_term!r}. Use terms such as '2 A + B'; "
                "species names should start with a letter and contain letters, digits, '_', '.', '[', ']', or '-'."
            )
        coefficient = float(match.group("coefficient") or 1.0)
        species = match.group("species")
        if coefficient <= 0:
            raise ValueError("Stoichiometric coefficients must be positive.")
        result[species] = result.get(species, 0.0) + coefficient
    return result


def parse_reaction(
    equation: str,
    forward_rate: float,
    reverse_rate: float = 0.0,
    *,
    name: str | None = None,
) -> Reaction:
    """Parse a simple equation such as ``'2 A + B <-> C'``.

    Parsing intentionally handles symbolic species names, not full chemical
    formula validation. Elemental balance is checked separately using an
    explicit composition dictionary.
    """
    if not isinstance(equation, str):
        raise TypeError("equation must be a string.")
    matches = list(_ARROW_RE.finditer(equation))
    if len(matches) != 1:
        raise ValueError("A reaction string must contain exactly one arrow: ->, <->, →, or ⇌.")
    arrow = matches[0]
    left = equation[: arrow.start()]
    right = equation[arrow.end() :]
    if not left.strip() and not right.strip():
        raise ValueError("Both sides of a reaction cannot be empty.")
    if arrow.group(0) in {"<->", "⇌"} and reverse_rate < 0:
        raise ValueError("reverse_rate cannot be negative.")
    return Reaction(
        reactant_dict=_parse_side(left),
        product_dict=_parse_side(right),
        forward_rate=forward_rate,
        reverse_rate=reverse_rate,
        name=name,
    )
