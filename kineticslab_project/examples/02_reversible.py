"""Example 2: reversible A <-> B and equilibrium prediction."""
from pathlib import Path
import numpy as np

from kineticslab import plot_concentrations, simulate, steady_state_report, stability_analysis
from models import reversible_isomerization

OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)
kf, kr = 0.8, 0.25
A0, B0 = 1.0, 0.0
network = reversible_isomerization(kf, kr)
result = simulate(network, {"A": A0, "B": B0}, (0.0, 30.0))
total = A0 + B0
A_equilibrium = kr / (kf + kr) * total
B_equilibrium = kf / (kf + kr) * total
print(f"Analytical equilibrium: A={A_equilibrium:.6f}, B={B_equilibrium:.6f}")
print("Numerical final state:", {s: result.concentration(s)[-1] for s in result.species})
print("Steady-state check:", steady_state_report(network, result, derivative_tolerance=2e-8))
final_state = np.array([result.concentration(s)[-1] for s in network.dynamic_species])
print("Local stability:", stability_analysis(network, final_state).classification)
figure, _ = plot_concentrations(result)
figure.savefig(OUT / "02_reversible.png", dpi=180)
result.to_csv(OUT / "02_reversible.csv")
