# KineticsLab

**A Python framework for reaction-network kinetics simulation, analysis, and parameter estimation**

KineticsLab extends the matrix-based reaction idea in the supplied `kinetics_plots.py` starter into a small, tested package. It is intended for educational kinetic models and research prototypes. It is not a substitute for checking a proposed mechanism, kinetic law, units, or experimental assumptions.

## What is included

- Reaction definitions with forward and reverse channels.
- A reaction-string parser for simple equations such as `2 A + B <-> C`.
- Stoichiometric-matrix construction and mass-action rate laws.
- Separate kinetic orders, so a non-elementary empirical rate law can be represented correctly.
- Adaptive ODE simulation through `scipy.integrate.solve_ivp`.
- Concentration-time, phase-portrait, and forward/reverse/net reaction-flux plots.
- Approximate steady-state checks, finite-difference Jacobians, local stability analysis, and linear conservation laws.
- Elemental-balance checks when the user supplies elemental composition data.
- Rate-constant fitting with `lmfit` when it is installed, with a tested SciPy least-squares fallback.
- Worked models: first-order decay, reversible isomerization, Lotka-Volterra population dynamics, and the dimensionless three-variable Oregonator.
- Automated tests and CSV/PNG example outputs.

## Installation

Use Python 3.10 or newer. From this folder, install the project and dependencies:

```bash
python -m pip install -r requirements.txt
python -m pip install -e .
```

The `lmfit` package is included in `requirements.txt`. If it is unavailable in a restricted environment, the fitting module automatically uses `scipy.optimize.least_squares` unless `backend="lmfit"` is explicitly requested.

## Quick start

```python
from kineticslab import Reaction, ReactionNetwork, simulate, plot_concentrations

# A -> B, first-order rate constant k = 0.35 s^-1
reaction = Reaction(
    reactant_dict={"A": 1},
    product_dict={"B": 1},
    forward_rate=0.35,
)
network = ReactionNetwork([reaction])

result = simulate(
    network,
    initial_concentrations={"A": 1.0, "B": 0.0},
    t_span=(0.0, 20.0),
    method="RK45",
)

figure, axes = plot_concentrations(result, concentration_unit="mol L^-1", time_unit="s")
figure.savefig("concentrations.png", dpi=180)
result.to_csv("concentrations.csv")
```

For an elementary first-order decay, the analytical solution is

\[
[A](t) = [A]_0 e^{-kt}.
\]

The example script `examples/01_first_order.py` compares the numerical trajectory with this expression and checks conservation of A + B.

## Run the examples

Run scripts from the project root:

```bash
python examples/01_first_order.py
python examples/02_reversible.py
python examples/03_lotka_volterra.py
python examples/04_oregonator.py
python examples/05_parameter_fit.py
```

Outputs are saved in `results/`. The Oregonator plot uses three separate panels because X, Y, and Z have different amplitudes.

## Run the tests

```bash
python -m pytest -q
```

The test suite checks reaction parsing, input validation, analytical first-order behavior, reversible equilibrium, stoichiometric invariants, elemental balance, fixed concentrations, the Oregonator differential equations, parameter recovery from noisy synthetic data, and the legacy plotting wrapper.

## Solver selection

- `RK45`: sensible first choice for many non-stiff systems.
- `DOP853`: high-precision explicit integration for non-stiff systems.
- `Radau` or `BDF`: appropriate choices for stiff systems such as some reduced oscillatory kinetics models.
- `LSODA`: switches between non-stiff and stiff methods automatically.

No solver is universally best. Compare methods and tighten `rtol` / `atol` when results are sensitive. Adaptive integration controls numerical error; it does **not** guarantee that every returned concentration is mathematically non-negative. KineticsLab warns when a trajectory contains a significantly negative value and does not silently clip the returned data.

## Project map

```text
kineticslab_project/
├── kineticslab/
│   ├── reaction.py       # Reaction object and reaction-string parser
│   ├── network.py        # Species list, stoichiometric matrix, mass-action rates
│   ├── simulation.py     # solve_ivp integration and SimulationResult
│   ├── plotting.py      # Concentration, phase-space, and flux plots
│   ├── analysis.py      # Steady-state, Jacobian, stability, conservation
│   ├── validation.py    # Analytical checks and elemental balance
│   └── fitting.py       # lmfit / SciPy parameter estimation
├── examples/             # Worked models and runnable example scripts
├── tests/                # Automated validation tests
├── docs/                 # Detailed mathematics, Python, and library guide
├── results/              # Generated plots, CSV files, and fit summary
├── kinetics_plots.py     # Compatibility facade for the starter API
├── requirements.txt
└── pyproject.toml
```

## Important modeling assumptions and limitations

1. **Concentrations and units:** KineticsLab does not perform automatic unit conversion. Keep concentration, time, and rate-constant units consistent.
2. **Mass action:** If kinetic orders are omitted, the program uses reactant/product stoichiometric coefficients as the forward/reverse orders. This is the elementary-step mass-action assumption. For an empirical or multi-step rate law, pass explicit `forward_orders` and `reverse_orders`.
3. **Reaction parsing:** The parser handles simple symbolic species labels, not full chemical formula syntax or charge parsing. It does not infer elemental composition.
4. **Element balance:** Balance checking is explicit. Supply atom counts for every species; the program will not guess a chemical formula from a symbol.
5. **Stiffness and positivity:** `solve_ivp` is adaptive but not inherently positivity-preserving. A stiff method may help with numerical behavior but is not a formal positivity guarantee.
6. **Stability:** Eigenvalue analysis is local and based on a numerical Jacobian. Zero eigenvalues can arise from conservation laws. A label of stability within a stoichiometric compatibility class is more informative than treating every conservation-related zero as instability.
7. **Parameter uncertainty:** Standard errors from a least-squares covariance matrix are local approximations. They can be unreliable when parameters are correlated, weakly identifiable, near bounds, or the model is wrong.
8. **Oregonator / Lotka-Volterra:** These are reduced dimensionless or population-dynamics models represented by mathematical reaction channels. Their channels should not be interpreted as literal, atom-balanced elementary reactions.

## Attribution

The supplied starter file identifies its original `Reaction` / plotting framework as authored by Love Sundin (2024-11-09). KineticsLab preserves the central matrix-based reaction-network idea and provides a compatibility facade for the old `Reaction` and `plot_reactions` interface. The supplied file did not include a license notice or source URL; check the original author's license terms before redistributing that original file or claiming rights over it. The new package code is separately organized and documented in this project.

## Further explanation

Read `docs/MATHEMATICS_AND_PYTHON_GUIDE.md` for a step-by-step explanation of the equations, numerical methods, Python implementation, every third-party library, validation approach, and the limitations that should be reported in a scientific project.
