"""Example 4: dimensionless three-variable Oregonator oscillator."""
from pathlib import Path
import matplotlib.pyplot as plt

from kineticslab import simulate
from models import oregonator

OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)

# A well-documented illustrative parameter set for the reduced dimensionless model.
network = oregonator(epsilon=0.1, epsilon_prime=0.1, q=0.01, f=1.0)
result = simulate(
    network,
    {"X": 1.0, "Y": 1.0, "Z": 1.0},
    (0.0, 50.0),
    method="Radau",
    rtol=1e-8,
    atol=1e-11,
    output_points=2000,
)

# These variables have different amplitudes, so separate panels are clearer
# than placing all three curves on one concentration axis.
fig, axes = plt.subplots(3, 1, figsize=(9, 8), sharex=True, constrained_layout=True)
for axis, species in zip(axes, ("X", "Y", "Z")):
    axis.plot(result.time, result.concentration(species), linewidth=1.6)
    axis.set_ylabel(species)
    axis.grid(alpha=0.25)
axes[-1].set_xlabel("Dimensionless time")
fig.suptitle("Oregonator: dimensionless intermediate concentrations")
fig.savefig(OUT / "04_oregonator_time.png", dpi=180)
plt.close(fig)

fig, ax = plt.subplots(figsize=(6.5, 5.2), constrained_layout=True)
ax.plot(result.concentration("X"), result.concentration("Z"), linewidth=1.5)
ax.set_xlabel("X (dimensionless)")
ax.set_ylabel("Z (dimensionless)")
ax.set_title("Oregonator phase-space trajectory")
ax.grid(alpha=0.25)
fig.savefig(OUT / "04_oregonator_phase.png", dpi=180)
plt.close(fig)

result.to_csv(OUT / "04_oregonator.csv")
print("Method:", result.method, "function evaluations:", result.nfev)
print("Minimum computed concentration:", result.concentrations.min())
