from pathlib import Path

from kineticslab import (
    Reaction,
    ReactionNetwork,
    simulate,
    plot_concentrations,
    plot_phase_portrait,
    plot_fluxes, parse_reaction,
)

r1 = Reaction(
    reactant_dict={"A": 1},
    product_dict={"B": 1},
    forward_rate=0.5,
    name="A to B"
)

r2 = parse_reaction("2B + C <-> D",forward_rate=10.0,reverse_rate=10.3)
r3 = parse_reaction("2A + D <-> C",forward_rate=10.0,reverse_rate=5.3)
r4 = parse_reaction("2B + C <-> E",forward_rate=10.0,reverse_rate=5.3)
network = ReactionNetwork([r1, r2, r3,r4])

print("Species:", network.species)

print("Stoichiometric matrix:")
print(network.stoichiometric_matrix)
initial_concentrations = {
    "A": 1.0,
    "B": 0.0,
    "C": 1.0,
    "D": 0.0,
    "E":1.0
}
result = simulate(
    network,
    initial_concentrations,
    t_span=(0, 20),
    method="RK45"
)
figure, axes = plot_concentrations(
    result,
    concentration_unit="M",
    time_unit="s"
)

figure.savefig(
    "my_concentrations.png",
    dpi=180
)
figure, axes = plot_phase_portrait(
    result,
    "A",
    "E"
)

figure.savefig(
    "my_phase_portrait.png",
    dpi=180
)