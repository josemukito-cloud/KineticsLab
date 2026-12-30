"""Example 3: Lotka-Volterra predator-prey dynamics."""
from pathlib import Path

from kineticslab import plot_concentrations, plot_phase_portrait, simulate
from models import lotka_volterra

OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)
network = lotka_volterra(alpha=1.1, beta=0.4, gamma=0.4, delta=0.1)
result = simulate(network, {"X": 10.0, "Y": 5.0}, (0.0, 40.0), method="RK45", rtol=1e-8, atol=1e-10)
fig, _ = plot_concentrations(result, concentration_unit="population units", time_unit="time")
fig.savefig(OUT / "03_lotka_volterra_time.png", dpi=180)
fig, _ = plot_phase_portrait(result, "X", "Y", concentration_unit="population units")
fig.savefig(OUT / "03_lotka_volterra_phase.png", dpi=180)
result.to_csv(OUT / "03_lotka_volterra.csv")
