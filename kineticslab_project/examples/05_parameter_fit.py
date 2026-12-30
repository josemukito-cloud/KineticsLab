"""Example 5: estimate k from seeded noisy synthetic concentration data."""
from pathlib import Path
import csv
import matplotlib.pyplot as plt
import numpy as np

from kineticslab import ParameterSpec, Reaction, ReactionNetwork, fit_rate_constants, simulate

OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)
rng = np.random.default_rng(20261220)
k_true = 0.42
A0 = 1.0
times = np.linspace(0.0, 10.0, 60)
true_values = A0 * np.exp(-k_true * times)
sigma = 0.008
observed = true_values + rng.normal(0.0, sigma, size=times.size)

network = ReactionNetwork([Reaction({"A": 1}, {"B": 1}, forward_rate=0.2)])
fit = fit_rate_constants(
    network,
    times,
    {"A": observed},
    {"r0.k_forward": ParameterSpec(value=0.2, minimum=1e-6, maximum=5.0)},
    initial_concentrations={"A": A0, "B": 0.0},
    sigma={"A": sigma},
    backend="auto",
    method="RK45",
)
print("True k:", k_true)
print("Estimated k:", fit.parameters["r0.k_forward"])
print("Estimated standard error:", fit.standard_errors["r0.k_forward"])
print("Backend:", fit.backend)
print("R^2:", fit.r_squared)
print("RMSE:", fit.rmse)
print("Reduced chi-square:", fit.reduced_chi_square)
fitted_network = network.copy_with_rates(fit.parameters)
fitted_result = simulate(
    fitted_network, {"A": A0, "B": 0.0}, (float(times[0]), float(times[-1])),
    t_eval=times,
)
predicted = fitted_result.concentration("A")
fig, ax = plt.subplots(figsize=(8.5, 5.2), constrained_layout=True)
ax.scatter(times, observed, s=18, alpha=0.7, label="synthetic noisy observations")
ax.plot(times, true_values, linewidth=2, label="underlying model (true k)")
ax.plot(times, predicted, linestyle="--", linewidth=2, label="fitted model")
ax.set_xlabel("Time [s]")
ax.set_ylabel("Concentration [mol L^-1]")
ax.set_title("Recovery of a first-order rate constant")
ax.legend(frameon=False)
ax.grid(alpha=0.25)
fig.savefig(OUT / "05_parameter_fit.png", dpi=180)
with (OUT / "05_parameter_fit.csv").open("w", newline="", encoding="utf-8") as handle:
    writer = csv.writer(handle)
    writer.writerow(["time_s", "observed_A_M", "true_A_M", "fitted_A_M"])
    writer.writerows(zip(times, observed, true_values, predicted))
(OUT / "05_parameter_fit.txt").write_text(
    f"True k: {k_true}\nEstimated k: {fit.parameters['r0.k_forward']}\n"
    f"Standard error: {fit.standard_errors['r0.k_forward']}\n"
    f"Backend: {fit.backend}\nR-squared: {fit.r_squared}\nRMSE: {fit.rmse}\n",
    encoding="utf-8",
)
