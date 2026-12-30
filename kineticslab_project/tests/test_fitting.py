import numpy as np
import pytest

from kineticslab import Reaction, ReactionNetwork, ParameterSpec, fit_rate_constants


def test_fit_recovers_rate_constant_from_noisy_synthetic_data():
    rng = np.random.default_rng(12345)
    k_true, A0, sigma = 0.42, 1.0, 0.004
    times = np.linspace(0, 8, 50)
    observed = A0 * np.exp(-k_true * times) + rng.normal(0, sigma, size=times.size)
    network = ReactionNetwork([Reaction({"A": 1}, {"B": 1}, 0.2)])
    fit = fit_rate_constants(
        network,
        times,
        {"A": observed},
        {"r0.k_forward": ParameterSpec(0.2, 1e-6, 3.0)},
        initial_concentrations={"A": A0, "B": 0.0},
        sigma={"A": sigma},
        backend="scipy",
    )
    assert fit.success
    assert fit.parameters["r0.k_forward"] == pytest.approx(k_true, abs=0.015)
    assert fit.r_squared > 0.995
    assert fit.standard_errors["r0.k_forward"] is not None


def test_fit_requires_observations_and_valid_parameter():
    network = ReactionNetwork([Reaction({"A": 1}, {"B": 1}, 0.2)])
    with pytest.raises(ValueError):
        fit_rate_constants(network, np.array([0, 1]), {}, {"r0.k_forward": ParameterSpec(0.2)})
    with pytest.raises(ValueError):
        fit_rate_constants(network, np.array([0, 1]), {"A": np.array([1, 0.8])}, {"r0.invalid": ParameterSpec(0.2)})
