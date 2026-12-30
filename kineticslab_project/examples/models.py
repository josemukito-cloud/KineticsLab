"""Reusable example model constructors."""
from kineticslab import Reaction, ReactionNetwork


def first_order_decay(rate_constant: float = 0.35) -> ReactionNetwork:
    return ReactionNetwork([Reaction({"A": 1}, {"B": 1}, rate_constant)])


def reversible_isomerization(k_forward: float = 0.8, k_reverse: float = 0.25) -> ReactionNetwork:
    return ReactionNetwork([Reaction({"A": 1}, {"B": 1}, k_forward, k_reverse)])


def lotka_volterra(
    alpha: float = 1.1,
    beta: float = 0.4,
    gamma: float = 0.4,
    delta: float = 0.1,
) -> ReactionNetwork:
    """Classical predator-prey equations represented by phenomenological channels.

    X is prey and Y is predator. These channels are population-model terms,
    not a literal atom-balanced chemical mechanism.
    """
    import math
    if any(not math.isfinite(v) or v < 0 for v in (alpha, beta, gamma, delta)):
        raise ValueError("Lotka-Volterra parameters must be finite and non-negative.")
    return ReactionNetwork([
        Reaction({"X": 1}, {"X": 2}, alpha, name="prey reproduction"),
        Reaction({"X": 1, "Y": 1}, {"Y": 1}, beta, name="predation loss of prey"),
        Reaction({"Y": 1}, {}, gamma, name="predator death"),
        Reaction({"X": 1, "Y": 1}, {"X": 1, "Y": 2}, delta, name="predator reproduction"),
    ])


def oregonator(
    epsilon: float = 0.002084,
    epsilon_prime: float = 0.0001042,
    q: float = 8.375e-6,
    f: float = 1.0,
) -> ReactionNetwork:
    """Three-variable dimensionless Oregonator, represented as net channels.

    X, Y, and Z correspond to the dimensionless HBrO2, Br-, and oxidized-
    catalyst variables. Reactions are mathematical channels chosen to reproduce
    the reduced ODEs exactly; they are not a complete molecular mechanism.
    """
    import math
    if any(not math.isfinite(v) or v <= 0 for v in (epsilon, epsilon_prime, q, f)):
        raise ValueError("Oregonator parameters epsilon, epsilon_prime, q, and f must be finite and positive.")
    return ReactionNetwork([
        # epsilon * dX/dt = qY - XY + X - X^2
        Reaction({"X": 1}, {"X": 2}, 1.0 / epsilon, name="X autocatalysis"),
        Reaction({"X": 2}, {"X": 1}, 1.0 / epsilon, name="X quadratic loss"),
        Reaction({"Y": 1}, {"X": 1, "Y": 1}, q / epsilon, name="Y-driven X formation"),
        Reaction({"X": 1, "Y": 1}, {"Y": 1}, 1.0 / epsilon, name="XY-driven X loss"),
        # epsilon' * dY/dt = -qY - XY + fZ
        Reaction({"Y": 1}, {}, q / epsilon_prime, name="Y linear loss"),
        Reaction({"X": 1, "Y": 1}, {"X": 1}, 1.0 / epsilon_prime, name="XY-driven Y loss"),
        Reaction({"Z": 1}, {"Z": 1, "Y": 1}, f / epsilon_prime, name="Z-driven Y formation"),
        # dZ/dt = X - Z
        Reaction({"X": 1}, {"X": 1, "Z": 1}, 1.0, name="X-driven Z formation"),
        Reaction({"Z": 1}, {}, 1.0, name="Z loss"),
    ])
