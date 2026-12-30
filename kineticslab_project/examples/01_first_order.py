"""Example 1: first-order A -> B and comparison with its analytical solution."""
from pathlib import Path
import numpy as np

from kineticslab import (
    plot_concentrations,
    plot_fluxes,
    simulate,
    validate_first_order_decay,
    validate_closed_mass_conservation,
)
from models import first_order_decay

OUT = Path(__file__).resolve().parents[1] / "results"
OUT.mkdir(exist_ok=True)

k = 0.35  # s^-1
A0 = 1.0  # mol L^-1
network = first_order_decay(k)
result = simulate(network, {"A": A0, "B": 0.0}, (0.0, 20.0))

print("First-order analytical validation:", validate_first_order_decay(result, "A", A0, k))
print("Mass conservation:", validate_closed_mass_conservation(result, {"A": 1, "B": 1}))
figure, _ = plot_concentrations(result, concentration_unit="mol L^-1", time_unit="s")
figure.savefig(OUT / "01_first_order.png", dpi=180)
figure, _ = plot_fluxes(result, direction="forward", time_unit="s", rate_unit="mol L^-1 s^-1")
figure.savefig(OUT / "01_first_order_flux.png", dpi=180)
result.to_csv(OUT / "01_first_order.csv")