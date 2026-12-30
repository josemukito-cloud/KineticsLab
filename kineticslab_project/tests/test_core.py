import numpy as np
import pytest

from kineticslab import (
    Reaction, ReactionNetwork, parse_reaction, simulate,
    validate_first_order_decay, validate_closed_mass_conservation,
    elemental_imbalance, assert_elementally_balanced,
    conservation_laws, conservation_drift,
)


def test_parse_reaction_and_reversible_arrow():
    reaction = parse_reaction("2 A + B <-> C", 0.4, 0.1)
    assert reaction.reactant_dict == {"A": 2.0, "B": 1.0}
    assert reaction.product_dict == {"C": 1.0}
    assert "<->" in str(reaction)


def test_first_order_matches_analytical_solution_and_mass_is_conserved():
    k, A0 = 0.35, 1.0
    network = ReactionNetwork([Reaction({"A": 1}, {"B": 1}, k)])
    result = simulate(network, {"A": A0, "B": 0.0}, (0.0, 12.0), output_points=401)
    check = validate_first_order_decay(result, "A", A0, k, atol=1e-8, rtol=1e-7)
    mass = validate_closed_mass_conservation(result, {"A": 1.0, "B": 1.0})
    assert check["passed"]
    assert mass["passed"]
    assert result.time[0] == 0.0


def test_reversible_reaction_equilibrium_matches_analytical_value():
    kf, kr = 0.8, 0.25
    network = ReactionNetwork([Reaction({"A": 1}, {"B": 1}, kf, kr)])
    result = simulate(network, {"A": 1.0, "B": 0.0}, (0, 30), output_points=600)
    expected_a = kr / (kf + kr)
    assert result.concentration("A")[-1] == pytest.approx(expected_a, abs=2e-7)
    assert result.concentration("A")[-1] + result.concentration("B")[-1] == pytest.approx(1.0, abs=1e-8)


def test_fixed_concentration_is_held_constant_and_affects_rate():
    network = ReactionNetwork(
        [Reaction({"A": 1, "B": 1}, {"C": 1}, 2.0)],
        fixed_concentrations={"B": 0.5},
    )
    result = simulate(network, {"A": 1.0, "C": 0.0}, (0, 2), output_points=21)
    assert np.all(result.concentration("B") == 0.5)
    assert result.concentration("A")[-1] < 1.0


def test_elemental_balance_utility():
    reaction = Reaction({"H2": 2, "O2": 1}, {"H2O": 2}, 1.0)
    composition = {"H2": {"H": 2}, "O2": {"O": 2}, "H2O": {"H": 2, "O": 1}}
    assert elemental_imbalance(reaction, composition) == {}
    assert_elementally_balanced(reaction, composition)


def test_conservation_law_basis_is_invariant():
    network = ReactionNetwork([Reaction({"A": 1}, {"B": 1}, 0.3)])
    result = simulate(network, {"A": 1, "B": 0}, (0, 5), output_points=100)
    laws = conservation_laws(network)
    assert laws.shape == (1, 2)
    report = conservation_drift(result, laws)
    assert report["max_absolute_drift"] < 1e-8


def test_bad_inputs_raise_clear_errors():
    with pytest.raises(ValueError):
        Reaction({"A": -1}, {"B": 1}, 1.0)
    with pytest.raises(ValueError):
        parse_reaction("A + B C", 1.0)
    network = ReactionNetwork([Reaction({"A": 1}, {"B": 1}, 1.0)])
    with pytest.raises(ValueError):
        simulate(network, {"A": 1}, (1, 0))


def test_oregonator_channels_reproduce_dimensionless_ode_rhs():
    from examples.models import oregonator
    epsilon, epsilon_prime, q, f = 0.1, 0.1, 0.01, 1.0
    network = oregonator(epsilon, epsilon_prime, q, f)
    x, y, z = 0.7, 0.9, 0.2
    numerical = network.rhs(0.0, np.array([x, y, z]))
    analytical_form = np.array([
        (q * y - x * y + x * (1 - x)) / epsilon,
        (-q * y - x * y + f * z) / epsilon_prime,
        x - z,
    ])
    assert np.allclose(numerical, analytical_form, atol=1e-12, rtol=1e-12)


def test_all_fixed_species_network_returns_constant_state_and_flux():
    network = ReactionNetwork(
        [Reaction({"A": 1}, {"B": 1}, 2.0)],
        fixed_concentrations={"A": 1.0, "B": 0.0},
    )
    result = simulate(network, {}, (0.0, 1.0), output_points=5)
    assert np.all(result.concentration("A") == 1.0)
    assert np.all(result.concentration("B") == 0.0)
    assert np.all(result.forward_rates[0] == 2.0)
    assert result.nfev == 0
