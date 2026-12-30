import numpy as np

from kineticslab import Reaction, ReactionNetwork, simulate, numerical_jacobian, stability_analysis, steady_state_report


def test_first_order_jacobian_is_minus_k():
    k = 0.7
    network = ReactionNetwork([Reaction({"A": 1}, {"B": 1}, k)])
    jac = numerical_jacobian(network, np.array([0.8, 0.2]))
    assert jac[0, 0] == pytest_approx(-k, abs=1e-7)
    assert jac[1, 0] == pytest_approx(k, abs=1e-7)


def test_reversible_system_converges_to_stationary_state():
    network = ReactionNetwork([Reaction({"A": 1}, {"B": 1}, 0.8, 0.25)])
    result = simulate(network, {"A": 1, "B": 0}, (0, 40), output_points=501)
    report = steady_state_report(network, result, derivative_tolerance=1e-7, relative_change_tolerance=1e-5)
    assert report.is_steady
    state = np.array([result.concentration(s)[-1] for s in network.dynamic_species])
    stability = stability_analysis(network, state)
    assert "stable" in stability.classification


def pytest_approx(value, abs):
    # Keep this test module independent from pytest's namespace helper import.
    import pytest
    return pytest.approx(value, abs=abs)
