# KineticsLab

**A Python framework for chemical reaction-network simulation, dynamical analysis, and kinetic-parameter estimation.**

KineticsLab converts user-defined reaction networks into systems of ordinary differential equations (ODEs), numerically simulates concentration changes over time, analyzes the resulting dynamics, and estimates selected rate constants by fitting simulations to concentration-time data.

The project began from the supplied `kinetics_plots.py` starter module by Love Sundin (2024-11-09). The starter used reaction dictionaries and a matrix-based calculation, with fixed-step Euler integration and concentration plotting. KineticsLab keeps a compatibility-facing wrapper for the original `Reaction` / `plot_reactions` style while adding a modular simulation, analysis, fitting, and validation framework.

> **Scope:** KineticsLab is an educational and research-prototype framework. It simulates a reaction network that the user has already proposed. It does not automatically discover the true chemical mechanism, infer molecular formulas, or guarantee that an assumed rate law is chemically correct.

---

## Contents

- [1. Project purpose](#1-project-purpose)
- [2. Main features](#2-main-features)
- [3. Mathematical and scientific foundation](#3-mathematical-and-scientific-foundation)
  - [3.1 Reaction representation](#31-reaction-representation)
  - [3.2 Stoichiometric matrix](#32-stoichiometric-matrix)
  - [3.3 Mass-action rate laws](#33-mass-action-rate-laws)
  - [3.4 System of ODEs](#34-system-of-odes)
  - [3.5 Numerical integration](#35-numerical-integration)
  - [3.6 Steady state and stability](#36-steady-state-and-stability)
  - [3.7 Conservation laws](#37-conservation-laws)
  - [3.8 Parameter estimation](#38-parameter-estimation)
- [4. Project architecture](#4-project-architecture)
- [5. Installation](#5-installation)
- [6. Quick start](#6-quick-start)
- [7. Defining reactions and networks](#7-defining-reactions-and-networks)
- [8. Simulating a reaction network](#8-simulating-a-reaction-network)
- [9. Visualizing results](#9-visualizing-results)
- [10. Dynamical-system analysis](#10-dynamical-system-analysis)
- [11. Fitting rate constants to experimental data](#11-fitting-rate-constants-to-experimental-data)
- [12. Validation and tests](#12-validation-and-tests)
- [13. Worked examples and generated results](#13-worked-examples-and-generated-results)
- [14. Numerical methods and solver selection](#14-numerical-methods-and-solver-selection)
- [15. Modeling assumptions and limitations](#15-modeling-assumptions-and-limitations)
- [16. References and attribution](#16-references-and-attribution)

---

## 1. Project purpose

A chemical reaction network may contain many reactions, reactants, intermediates, and products. The concentration of one species can depend on several reactions occurring at the same time. Writing and solving all concentration differential equations by hand becomes difficult as the network grows.

KineticsLab addresses this computational problem with a reusable workflow:

1. **Define** each reaction using reactants, products, stoichiometric coefficients, rate constants, and kinetic orders.
2. **Assemble** the reactions into a reaction network and construct its stoichiometric matrix.
3. **Calculate** forward and reverse reaction rates from the current concentrations.
4. **Simulate** the coupled ODE system with `scipy.integrate.solve_ivp`.
5. **Analyze** concentration profiles, reaction fluxes, steady-state behavior, local stability, and linear conservation laws.
6. **Estimate** selected forward or reverse rate constants by comparing simulated concentrations with measured data.
7. **Validate** selected calculations against analytical solutions, conservation relationships, elemental composition data, and automated tests.

The central objective is to provide one consistent reaction-network model that can be reused for simulation, plotting, analysis, parameter estimation, and validation.

## 2. Main features

| Feature | What it does | Main module |
|---|---|---|
| Reaction definition | Stores reactants, products, coefficients, rate constants, and kinetic orders | `reaction.py` |
| Reaction-string parser | Converts simple strings such as `2 A + B -> C` into a `Reaction` object | `reaction.py` |
| Reaction-network construction | Collects species and builds the stoichiometric matrix | `network.py` |
| Mass-action kinetics | Calculates forward, reverse, and net reaction rates | `network.py` |
| Fixed concentrations | Allows selected species to affect rate laws without being integrated | `network.py` |
| ODE simulation | Integrates the network using SciPy's adaptive ODE solver | `simulation.py` |
| Concentration plots | Plots concentration against time | `plotting.py` |
| Phase portraits | Plots one species concentration against another | `plotting.py` |
| Reaction-flux plots | Plots forward, reverse, or net reaction progress rates | `plotting.py` |
| Steady-state diagnostic | Checks final derivatives and concentration changes near the end of a simulation | `analysis.py` |
| Local stability analysis | Estimates a Jacobian and classifies local behavior from its eigenvalues | `analysis.py` |
| Conservation analysis | Finds linear stoichiometric invariants and measures their drift | `analysis.py` |
| Parameter estimation | Fits selected rate constants using `lmfit` or SciPy least squares | `fitting.py` |
| Model validation | Checks analytical first-order decay, user-specified conservation, and elemental balance | `validation.py` |
| Legacy compatibility | Retains the original `plot_reactions()`-style entry point | `kinetics_plots.py` |

---

## 3. Mathematical and scientific foundation

This section explains the equations used by the program and how they connect to the Python implementation.

### 3.1 Reaction representation

A reaction is represented by its reactant and product species, their stoichiometric coefficients, and the kinetic parameters. For example:

\[
2A+B\rightleftharpoons C
\]

The stoichiometric coefficients are 2 for A, 1 for B, and 1 for C. A `Reaction` object stores these values in dictionaries:

```python
reactant_dict = {"A": 2.0, "B": 1.0}
product_dict = {"C": 1.0}
```

The forward and reverse rate constants are stored separately:

```python
forward_rate = 0.5
reverse_rate = 0.1
```

KineticsLab also stores **kinetic reaction orders** separately from stoichiometric coefficients. This distinction matters because stoichiometric coefficients describe how species are consumed or produced, whereas kinetic orders describe how concentrations affect the rate law. They are equal for an elementary mass-action step, but they do not have to be equal for an empirical rate law or an overall non-elementary reaction.

### 3.2 Stoichiometric matrix

For a network with \(m\) species and \(r\) reaction channels, the stoichiometric matrix \(S\) has dimensions \(m\times r\). Its entry \(S_{ij}\) is:

\[
S_{ij}=\nu_{ij}^{\mathrm{product}}-\nu_{ij}^{\mathrm{reactant}}
\]

A negative entry means that species \(i\) is consumed in reaction \(j\); a positive entry means it is produced.

For the network

\[
A\xrightarrow{R_1}B,\qquad B\xrightarrow{R_2}C,
\]

the species order \((A,B,C)\) and reaction order \((R_1,R_2)\) give:

\[
S=\begin{bmatrix}
-1 & 0\\
1 & -1\\
0 & 1
\end{bmatrix}.
\]

`ReactionNetwork` constructs this matrix from the reactant and product dictionaries. The row and column ordering is stored by the network so that the numerical arrays remain consistent with the species and reaction definitions.

### 3.3 Mass-action rate laws

For reaction channel \(j\), KineticsLab calculates the forward rate using:

\[
v_j^+=k_j^+\prod_i C_i^{\alpha_{ij}},
\]

and the reverse rate using:

\[
v_j^-=k_j^-\prod_i C_i^{\beta_{ij}}.
\]

Here:

- \(C_i\) is the concentration of species \(i\).
- \(k_j^+\) and \(k_j^-\) are the forward and reverse rate constants.
- \(\alpha_{ij}\) and \(\beta_{ij}\) are the forward and reverse kinetic orders.

The net progress rate is:

\[
v_j=v_j^+-v_j^-.
\]

If the user does not specify kinetic orders, `Reaction` defaults the forward orders to the reactant stoichiometric coefficients and the reverse orders to the product stoichiometric coefficients. This is the elementary-step mass-action assumption. If an empirical or proposed rate law uses different orders, the user should supply `forward_orders` and/or `reverse_orders` explicitly.

For example, the stoichiometry may be \(2A+B\rightarrow C\), while an experimentally determined forward rate law is \(v=k[A][B]^2\). This can be represented with stoichiometry `{"A": 2, "B": 1}` and forward orders `{"A": 1, "B": 2}`.

In the current implementation, every species named in a reaction's kinetic-order mapping must also appear on the reactant or product side of that same reaction. A catalyst whose net amount does not change can be represented on both sides with equal stoichiometric coefficients.

### 3.4 System of ODEs

The concentration changes for the complete network are calculated using:

\[
\boxed{\frac{d\mathbf C}{dt}=S\mathbf v(\mathbf C,\mathbf k)}
\]

where:

- \(\mathbf C\) is the vector of species concentrations.
- \(S\) is the stoichiometric matrix.
- \(\mathbf v\) is the vector of net reaction progress rates.
- \(\mathbf k\) represents the rate constants used by the rate laws.

For the example \(A\xrightarrow{k_1}B\xrightarrow{k_2}C\), the differential equations are:

\[
\frac{d[A]}{dt}=-k_1[A],
\]

\[
\frac{d[B]}{dt}=k_1[A]-k_2[B],
\]

\[
\frac{d[C]}{dt}=k_2[B].
\]

The `ReactionNetwork.rhs()` method evaluates the right-hand side of this ODE system at a particular time and concentration state. This method is the link between the chemical model and the numerical solver.

**Fixed concentrations:** A species listed in `fixed_concentrations` is treated as externally maintained (a chemostat). Its concentration is inserted when reaction rates are calculated, but it is not included among the state variables integrated by the ODE solver. The external reservoir can supply or remove material, so conservation within the dynamic subset is not necessarily expected.

### 3.5 Numerical integration

Most coupled reaction-network ODE systems do not have a convenient analytical solution. KineticsLab therefore uses:

```python
from scipy.integrate import solve_ivp
```

`solve_ivp` is an initial-value ODE solver. It receives:

- the derivative function (`network.rhs`),
- the time interval,
- the initial concentration vector,
- a numerical integration method,
- output times and error tolerances.

The solver estimates the concentration trajectory by numerical integration. With adaptive methods, it adjusts its internal step size according to estimated local numerical error. `t_eval` specifies the times at which values are returned; it does not force the solver to take those exact internal steps.

The main numerical controls exposed by `simulate()` are:

| Argument | Meaning |
|---|---|
| `method` | ODE integration method, such as `RK45`, `DOP853`, `Radau`, or `BDF` |
| `t_span` | Start and end times of the simulation |
| `t_eval` | Optional requested output times |
| `output_points` | Number of evenly spaced output points when `t_eval` is not supplied |
| `rtol` | Relative error tolerance used by the solver |
| `atol` | Absolute error tolerance used by the solver |
| `max_step` | Maximum allowed internal step size |

Adaptive integration does **not** guarantee non-negative concentrations. KineticsLab warns if the returned trajectory contains a significantly negative concentration; it does not silently clip the returned state. During rate evaluation, negative trial concentrations are limited to zero before concentration powers are evaluated, which helps avoid invalid fractional powers. This rate-evaluation safeguard is not a positivity constraint on the integrated solution.

### 3.6 Steady state and stability

A steady state is a concentration state \(\mathbf C^*\) at which:

\[
\frac{d\mathbf C}{dt}=\mathbf 0.
\]

KineticsLab's `steady_state_report()` performs a numerical diagnostic. It checks both the magnitude of the final derivative and the relative concentration variation over a final time window. Both checks must satisfy their selected tolerances. This is a numerical stationarity check, not proof of thermodynamic equilibrium.

To analyze local behavior near a candidate steady state, the program estimates the Jacobian matrix:

\[
J_{ij}=\frac{\partial f_i}{\partial C_j},
\qquad \mathbf f(\mathbf C)=\frac{d\mathbf C}{dt}.
\]

The current implementation estimates derivatives using a centered finite-difference approximation. It then calculates the eigenvalues of \(J\). For a steady state, negative real parts of all eigenvalues indicate local asymptotic stability in the linearized model. A positive real part indicates instability. Eigenvalues close to zero can make the linear test inconclusive; zero modes may also arise from conserved quantities. Stability analysis should therefore be applied at a state that has first been checked as a steady state, and its classification should be interpreted with the model's conservation structure in mind.

### 3.7 Conservation laws

A linear conserved quantity can be represented by a vector \(\mathbf w\) satisfying:

\[
\mathbf w^T S=\mathbf 0.
\]

Because \(d\mathbf C/dt=S\mathbf v\), this gives:

\[
\frac{d}{dt}(\mathbf w^T\mathbf C)
=\mathbf w^T S\mathbf v=0.
\]

Therefore:

\[
\mathbf w^T\mathbf C=\text{constant}.
\]

`conservation_laws()` uses a numerical null-space calculation on \(S^T\) to find a basis of such vectors. `conservation_drift()` evaluates the corresponding totals along a simulated trajectory and reports their maximum absolute change. For networks with fixed-concentration species, those species act as external reservoirs; a conserved quantity for the complete stoichiometric network need not be conserved by the dynamically integrated subsystem alone.

### 3.8 Parameter estimation

When experimental concentration-time data are available but some rate constants are unknown, KineticsLab can estimate selected rate constants by repeatedly simulating the proposed network and comparing predictions with measurements.

For an observed concentration \(C_i^{\mathrm{obs}}\) and a predicted concentration \(C_i^{\mathrm{pred}}\), the residual is:

\[
r_i=C_i^{\mathrm{pred}}-C_i^{\mathrm{obs}}.
\]

Without supplied measurement uncertainties, the fitting routine minimizes the ordinary least-squares objective:

\[
\min_{\mathbf k}\sum_i r_i^2.
\]

If standard deviations \(\sigma_i\) are supplied, it minimizes a weighted least-squares objective:

\[
\min_{\mathbf k}\sum_i\left(\frac{r_i}{\sigma_i}\right)^2.
\]

For each trial parameter set, `fitting.py` creates a network with the trial rate constants, runs `simulate()`, extracts the predicted concentrations at the observation times, and returns the residuals to the optimizer. `lmfit` is the preferred backend when installed. The implementation also provides a `scipy.optimize.least_squares` backend. With `backend="auto"`, the code tries `lmfit` and falls back to SciPy if importing `lmfit` fails.

The parameter names currently supported by the fitting function are indexed by reaction, for example:

- `r0.k_forward`: forward rate constant of the first reaction.
- `r0.k_reverse`: reverse rate constant of the first reaction.
- `r1.k_forward`: forward rate constant of the second reaction.

A `ParameterSpec` supplies an initial guess and lower and upper bounds for each fitted parameter. Fitting can return parameter estimates, available standard-error estimates, covariance information, and diagnostics such as RMSE, R-squared, chi-square, reduced chi-square, AIC, and BIC. These are diagnostics, not proof that a proposed mechanism is uniquely correct. Parameter uncertainty estimates are local approximations and can be unreliable when parameters are strongly correlated, poorly identifiable, or near their bounds.

---

## 4. Project architecture

The project separates chemical definitions, mathematical modeling, numerical integration, visualization, analysis, fitting, and validation. This makes each part easier to understand and test.

```text
kineticslab_project/
├── kineticslab/
│   ├── __init__.py       # Public package interface
│   ├── reaction.py       # Reaction data class and reaction-string parser
│   ├── network.py        # Species, stoichiometric matrix, rate laws, ODE right-hand side
│   ├── simulation.py     # solve_ivp integration and SimulationResult
│   ├── plotting.py       # Concentration, phase-portrait, and flux plots
│   ├── analysis.py       # Steady state, Jacobian, stability, conservation laws
│   ├── fitting.py        # Rate-constant fitting with lmfit / SciPy
│   └── validation.py     # Analytical, conservation, and elemental-balance checks
├── examples/
│   ├── models.py         # Reusable constructors for the worked example networks
│   ├── 01_first_order.py
│   ├── 02_reversible.py
│   ├── 03_lotka_volterra.py
│   ├── 04_oregonator.py
│   └── 05_parameter_fit.py
├── tests/                # Automated tests for core, analysis, fitting, and legacy API
├── results/              # Generated PNG plots, CSV data, fit summary, validation record
├── docs/
│   ├── MATHEMATICS_AND_PYTHON_GUIDE.md
│   ├── KineticsLab_Final_Project_Report.pdf
│   └── KineticsLab_Final_Project_Report.docx
├── kinetics_plots.py     # Compatibility wrapper for the supplied starter API
├── requirements.txt      # Python dependencies used by this project
├── pyproject.toml        # Package metadata and installation configuration
├── DEVELOPMENT.md        # Development history and implementation decisions
├── AI_USAGE.md           # Record of AI-assisted development and learning
└── THIRD_PARTY_NOTICES.md
```

### Main module responsibilities

| Module | Main classes / functions | Responsibility |
|---|---|---|
| `reaction.py` | `Reaction`, `parse_reaction()` | Define one reaction and parse simple symbolic reaction strings. |
| `network.py` | `ReactionNetwork` | Combine reactions, index species, build \(S\), calculate reaction rates, and evaluate \(d\mathbf C/dt\). |
| `simulation.py` | `simulate()`, `SimulationResult` | Run `solve_ivp`, store concentrations and reaction rates, and export concentration data to CSV. |
| `plotting.py` | `plot_concentrations()`, `plot_phase_portrait()`, `plot_fluxes()` | Create plots from a `SimulationResult`. |
| `analysis.py` | `steady_state_report()`, `numerical_jacobian()`, `stability_analysis()`, `conservation_laws()`, `conservation_drift()` | Analyze stationary behavior, local stability, and linear invariants. |
| `fitting.py` | `ParameterSpec`, `KineticsFitResult`, `fit_rate_constants()` | Fit selected forward/reverse rate constants to concentration-time observations. |
| `validation.py` | `validate_first_order_decay()`, `validate_closed_mass_conservation()`, `elemental_imbalance()`, `assert_elementally_balanced()` | Check selected analytical and conservation properties. |
| `kinetics_plots.py` | `plot_reactions()` | Preserve a compatibility-facing interface for the supplied starter code while using the new simulation engine. |

The example scripts are demonstrations rather than separate core modules. The `tests/` directory checks that important functions behave as expected for the selected test cases.

---

## 5. Installation

### Requirements

- Python **3.10 or newer**.
- NumPy.
- SciPy.
- Matplotlib.
- lmfit.
- pytest (for running the automated tests).

### Recommended installation in a virtual environment

Run these commands from the project root directory (the directory containing `pyproject.toml`):

```bash
# Create a virtual environment
python -m venv .venv

# Activate it on macOS / Linux
source .venv/bin/activate

# On Windows PowerShell, use this activation command instead:
# .venv\Scripts\Activate.ps1

# Upgrade pip and install the project with its test extra
python -m pip install --upgrade pip
python -m pip install -e ".[test]"
```

The editable installation (`-e`) makes the local `kineticslab` package importable while you work on the source files. The `[test]` extra installs pytest. The project dependencies, including `lmfit`, are declared in `pyproject.toml`.

You can also install from the supplied requirements file:

```bash
python -m pip install -r requirements.txt
python -m pip install -e .
```

Check the Python version and imports:

```bash
python --version
python -c "import numpy, scipy, matplotlib; import kineticslab; print('KineticsLab import successful')"
```

**Fitting backend note:** The fitting module imports `lmfit` when the fitting function is called. If `lmfit` is absent and `backend="auto"` is used, the code warns and falls back to `scipy.optimize.least_squares`. If `backend="lmfit"` is explicitly requested while lmfit is missing, an `ImportError` is raised. The recorded test environment used the SciPy fallback; the lmfit backend should also be exercised in the final submission environment if it is available there.

---

## 6. Quick start

The following example defines a first-order reaction \(A\rightarrow B\), simulates it, plots the concentrations, and saves the concentration data.

```python
from kineticslab import (
    Reaction,
    ReactionNetwork,
    simulate,
    plot_concentrations,
)

# 1. Define A -> B, with k = 0.35 s^-1.
reaction = Reaction(
    reactant_dict={"A": 1},
    product_dict={"B": 1},
    forward_rate=0.35,
)

# 2. Combine the reaction into a network.
network = ReactionNetwork([reaction])

# 3. Simulate from t = 0 to t = 20 s.
result = simulate(
    network,
    initial_concentrations={"A": 1.0, "B": 0.0},
    t_span=(0.0, 20.0),
    method="RK45",
)

# 4. Plot the concentration profiles.
figure, axes = plot_concentrations(
    result,
    concentration_unit="mol L^-1",
    time_unit="s",
)
figure.savefig("concentrations.png", dpi=180)

# 5. Export the concentration table.
result.to_csv("concentrations.csv")

print("Solver successful:", result.success)
print("Final [A]:", result.concentration("A")[-1])
print("Final [B]:", result.concentration("B")[-1])
```

For this first-order reaction, the analytical result is:

\[
[A](t)=[A]_0e^{-kt}.
\]

The product concentration for a closed 1:1 conversion with no initial B is:

\[
[B](t)=[A]_0-[A](t).
\]

The numerical output can be compared with these expressions to check the implementation. The runnable version is in `examples/01_first_order.py`.

---

## 7. Defining reactions and networks

### 7.1 Define a reaction directly

```python
from kineticslab import Reaction

reaction = Reaction(
    reactant_dict={"A": 2, "B": 1},
    product_dict={"C": 1},
    forward_rate=0.5,
    reverse_rate=0.1,
    forward_orders={"A": 1, "B": 2},
    reverse_orders={"C": 1},
    name="Example reaction",
)
```

The stoichiometry is \(2A+B\rightleftharpoons C\), while the explicitly supplied forward rate law is \(v_f=0.5[A][B]^2\). If the orders are omitted (`None`), the class defaults them to the appropriate stoichiometric coefficients. An explicitly supplied empty order mapping `{}` represents a rate law with no concentration-dependent factors for that direction.

### 7.2 Parse a simple reaction string

```python
from kineticslab import parse_reaction

reaction = parse_reaction(
    "2 A + B <-> C",
    forward_rate=0.5,
    reverse_rate=0.1,
    name="Parsed example",
)
```

The parser accepts one arrow (`->`, `→`, `<->`, or `⇌`) and simple symbolic species names. It supports optional numeric coefficients, including decimal and scientific notation, and combines repeated species on the same side.

**Important:** the arrow is used to separate the left and right sides. The reversible arrow does not automatically assign a nonzero reverse rate constant. Supply `reverse_rate` explicitly when reverse kinetics are required. The `Reaction` object displays a reversible arrow when its reverse rate constant is greater than zero; it does not preserve the exact arrow glyph originally typed.

### 7.3 Build a network

```python
from kineticslab import Reaction, ReactionNetwork

r1 = Reaction({"A": 1}, {"B": 1}, forward_rate=0.5)
r2 = Reaction({"B": 1}, {"C": 1}, forward_rate=0.2)
network = ReactionNetwork([r1, r2])

print(network.species)
print(network.stoichiometric_matrix)
```

Species are collected and sorted by name. The `stoichiometric_matrix` has one row per species and one column per reaction in the supplied reaction sequence.

### 7.4 Use a fixed concentration

A species can be maintained at a fixed value by an external reservoir:

```python
network = ReactionNetwork(
    [reaction],
    fixed_concentrations={"X": 1.0},
)
```

The fixed species must appear in the reaction network or in the supplied fixed-concentration mapping. Its concentration is used in the rate laws but is not integrated as a dynamic state variable. This is a chemostat-style approximation; the external reservoir can exchange material with the modeled system.

---

## 8. Simulating a reaction network

The main simulation function is:

```python
result = simulate(
    network,
    initial_concentrations,
    t_span,
    t_eval=None,
    output_points=1001,
    method="RK45",
    rtol=1e-7,
    atol=1e-10,
    max_step=float("inf"),
)
```

The required inputs are:

- `network`: a `ReactionNetwork` object.
- `initial_concentrations`: a mapping from species names to initial values. Dynamic species not listed default to zero.
- `t_span`: a pair `(start_time, end_time)` with the end greater than the start.

The optional `t_eval` array selects the times at which results are returned. If it is omitted, `output_points` evenly spaced output times are generated between the endpoints.

### Understanding the result object

`simulate()` returns a `SimulationResult` containing:

| Attribute / method | Description |
|---|---|
| `result.time` | Reported time points |
| `result.species` | Species names in concentration-array order |
| `result.concentrations` | Concentrations with shape `(number of species, number of time points)` |
| `result.forward_rates` | Forward progress rates for each reaction at each output time |
| `result.reverse_rates` | Reverse progress rates |
| `result.net_rates` | Forward minus reverse progress rates |
| `result.success` | Solver success flag |
| `result.message` | Solver termination message |
| `result.nfev` | Number of derivative-function evaluations reported by SciPy |
| `result.concentration("A")` | Returns a copy of the concentration-time profile for species A |
| `result.to_csv(path)` | Writes time and species concentrations to a CSV file |

The concentration matrix is arranged by species first and time second. For example, `result.concentrations[0, :]` is the full time profile of the first species in `result.species`.

---

## 9. Visualizing results

The plotting functions accept a `SimulationResult` and return a Matplotlib `(figure, axes)` pair.

### Concentration-time plot

```python
figure, axes = plot_concentrations(
    result,
    species=["A", "B"],
    concentration_unit="M",
    time_unit="s",
)
```

This shows how selected species concentrations evolve over time.

### Phase portrait

```python
figure, axes = plot_phase_portrait(result, "A", "B")
```

This plots the concentration of B against the concentration of A. It shows the trajectory in a two-dimensional concentration plane rather than using time as the horizontal axis.

### Reaction-flux plot

```python
figure, axes = plot_fluxes(result, direction="net")
```

The `direction` option can be `"forward"`, `"reverse"`, or `"net"`. Flux plots display reaction progress rates, not species concentrations. Reaction indices in the legend are zero-based and follow the order in which reactions were passed to `ReactionNetwork`.

---

## 10. Dynamical-system analysis

The `analysis.py` module operates on a `ReactionNetwork` and/or its `SimulationResult`.

### Steady-state diagnostic

```python
from kineticslab import steady_state_report

report = steady_state_report(network, result)
print(report.is_steady)
print(report.final_derivative_inf_norm)
print(report.final_window_relative_change)
```

A state is marked approximately steady only when both the final derivative norm and the relative concentration variation over the final output window satisfy the specified tolerances. A stationary state is not automatically a thermodynamic equilibrium.

### Numerical Jacobian and local stability

```python
import numpy as np
from kineticslab import numerical_jacobian, stability_analysis

final_dynamic_state = np.array([
    result.concentration(species)[-1]
    for species in network.dynamic_species
])

jacobian = numerical_jacobian(network, final_dynamic_state)
stability = stability_analysis(network, final_dynamic_state)

print(jacobian)
print(stability.eigenvalues)
print(stability.classification)
```

The state passed to these functions must contain one value for each **dynamic** species, in `network.dynamic_species` order. Stability is a local property and should be evaluated at a candidate steady state, not at an arbitrary transient point.

### Linear conservation laws

```python
from kineticslab import conservation_laws, conservation_drift

laws = conservation_laws(network)
drift = conservation_drift(result, laws)

print("Conserved-law basis:", laws)
print("Maximum absolute drift:", drift["max_absolute_drift"])
```

Each row of `laws` is a vector \(\mathbf w^T\) satisfying \(\mathbf w^T S=0\). The associated weighted concentration total should remain constant for the complete closed stoichiometric system, subject to numerical error. Fixed-concentration reservoirs can exchange material with the dynamic subsystem, so interpret conservation checks accordingly.

---

## 11. Fitting rate constants to experimental data

The fitting module estimates selected rate constants by repeatedly simulating a candidate network and comparing its predicted concentrations with measured data.

### Example: fit the forward rate constant for A → B

```python
import numpy as np
from kineticslab import (
    Reaction,
    ReactionNetwork,
    ParameterSpec,
    fit_rate_constants,
)

# Proposed reaction model. The starting rate constant is only an initial guess.
network = ReactionNetwork([
    Reaction({"A": 1}, {"B": 1}, forward_rate=0.2)
])

# Experimental observation times and measured A concentrations.
times = np.array([0.0, 1.0, 2.0, 3.0, 4.0])
observed_A = np.array([1.00, 0.63, 0.37, 0.22, 0.14])

fit = fit_rate_constants(
    network,
    times,
    observations={"A": observed_A},
    parameter_specs={
        "r0.k_forward": ParameterSpec(
            value=0.2,       # initial guess
            minimum=1e-6,    # lower bound
            maximum=5.0,     # upper bound
        )
    },
    initial_concentrations={"A": 1.0, "B": 0.0},
    backend="auto",
)

print("Fitting successful:", fit.success)
print("Estimated k:", fit.parameters["r0.k_forward"])
print("Backend used:", fit.backend)
print("RMSE:", fit.rmse)
```

If measurement standard deviations are known, pass them using `sigma`, for example `sigma={"A": 0.01}`. The fit then divides residuals by the corresponding uncertainty values. If `sigma` is omitted, all observations have equal weight.

The fitting function can infer initial concentrations from the first observation of each measured species. However, unmeasured species are then initialized to zero. For a multi-species experiment, it is usually better to pass a complete `initial_concentrations` mapping explicitly. `fit_rate_constants_with_initial_state()` is a convenience wrapper that requires the initial-state mapping as a positional argument.

### Parameters currently supported

The fitting function currently estimates selected forward and reverse **rate constants**. The parameter names use zero-based reaction indices, such as `r0.k_forward` and `r1.k_reverse`. The kinetic orders and reaction network structure are treated as fixed during a fit.

### Fitting backends

- `backend="lmfit"`: explicitly use the `lmfit` backend; raises an import error if lmfit is not installed.
- `backend="scipy"`: use `scipy.optimize.least_squares` directly.
- `backend="auto"`: try lmfit first and use SciPy least squares if lmfit cannot be imported.

The returned `KineticsFitResult` contains estimates, available standard errors, covariance information where available, success information, and fit diagnostics. A low residual or high R-squared does not prove that the proposed mechanism is unique or correct. Different parameter combinations or reaction networks can sometimes produce similar concentration profiles.

---

## 12. Validation and tests

KineticsLab includes both validation helpers and automated software tests.

### Validation helpers

| Function | Purpose |
|---|---|
| `validate_first_order_decay()` | Compares a simulated first-order reactant profile with \([A](t)=[A]_0e^{-kt}\). |
| `validate_closed_mass_conservation()` | Checks whether a user-specified weighted sum of species concentrations remains constant. |
| `elemental_imbalance()` | Calculates product-minus-reactant atom counts from user-supplied species compositions. |
| `assert_elementally_balanced()` | Raises an error if the supplied elemental imbalance exceeds a tolerance. |

The parser does not infer formulas from species labels. For elemental balance checking, users must explicitly provide the composition of every species in the reaction. For example:

```python
composition = {
    "H2": {"H": 2},
    "O2": {"O": 2},
    "H2O": {"H": 2, "O": 1},
}
```

### Run the automated tests

From the project root:

```bash
python -m pytest -q
```

The test suite covers:

- Reaction parsing and invalid-input handling.
- First-order numerical simulation against its analytical solution.
- Conservation of a closed 1:1 reaction system.
- Reversible reaction equilibrium.
- Fixed-concentration species.
- Elemental-balance utilities.
- Stoichiometric conservation laws.
- The Oregonator network derivative against its defining dimensionless ODEs.
- Steady-state and Jacobian behavior.
- Rate-constant recovery from noisy synthetic observations.
- The compatibility plotting wrapper.

### Recorded validation results

The saved validation record in `results/VALIDATION_SUMMARY.md` reports the following results for the documented test run:

| Check | Recorded result |
|---|---:|
| Automated tests | **15 passed** |
| First-order maximum absolute concentration error | \(8.89\times10^{-9}\) M |
| Maximum drift in \([A]+[B]\) for a closed 1:1 conversion | \(4.44\times10^{-16}\) M |
| Reversible-equilibrium numerical endpoint difference | Approximately \(1.2\times10^{-8}\) M |
| Synthetic fit: known rate constant | \(0.42000\ \mathrm{s}^{-1}\) |
| Synthetic fit: estimated rate constant | \(0.421559293\ \mathrm{s}^{-1}\) |
| Synthetic fit: \(R^2\) | 0.9992868 |

**Fitting-backend qualification:** In the recorded validation environment, `lmfit` was not installed and the package index was unavailable. The synthetic parameter-recovery example was therefore tested with `scipy.optimize.least_squares`. The `lmfit` backend is implemented but should be run separately in an environment where lmfit is installed before claiming that backend was tested.

These results verify the specific test models, parameter values, and numerical settings recorded in `results/VALIDATION_SUMMARY.md`. They do not prove that all possible reaction mechanisms, parameter sets, units, or experimental data will be modeled correctly.

---

## 13. Worked examples and generated results

Run the example scripts from the project root after installation:

```bash
python examples/01_first_order.py
python examples/02_reversible.py
python examples/03_lotka_volterra.py
python examples/04_oregonator.py
python examples/05_parameter_fit.py
```

The scripts write their generated plots and CSV files into `results/`.

### Example 1 — First-order decay

\[
A\xrightarrow{k}B
\]

Demonstrates reaction definition, simulation, concentration plotting, reaction-flux plotting, analytical first-order validation, and conservation checking.

![First-order concentration profiles](results/01_first_order.png)

[Concentration CSV](results/01_first_order.csv) · [Forward-flux plot](results/01_first_order_flux.png)

### Example 2 — Reversible reaction

\[
A\rightleftharpoons B
\]

Demonstrates forward and reverse rates, approach to the analytical equilibrium composition, steady-state diagnostics, and local stability analysis.

![Reversible reaction concentration profiles](results/02_reversible.png)

[Concentration CSV](results/02_reversible.csv)

### Example 3 — Lotka–Volterra population model

The classical predator-prey equations are represented using mathematical reaction channels. Here, X is the prey population and Y is the predator population. This is a population-dynamics example, not a literal atom-balanced chemical mechanism.

![Lotka-Volterra time profiles](results/03_lotka_volterra_time.png)

[Phase portrait](results/03_lotka_volterra_phase.png) · [CSV data](results/03_lotka_volterra.csv)

### Example 4 — Dimensionless Oregonator

The three-variable Oregonator is a reduced dimensionless model associated with the Belousov–Zhabotinsky oscillating reaction. The reaction channels are mathematical terms chosen to reproduce the reduced ODEs; they should not be interpreted as a complete molecular mechanism.

![Oregonator time profiles](results/04_oregonator_time.png)

[Phase portrait](results/04_oregonator_phase.png) · [CSV data](results/04_oregonator.csv)

### Example 5 — Rate-constant recovery

This example generates synthetic first-order decay data with a known rate constant, adds seeded random noise, and estimates the rate constant from the noisy observations. It demonstrates the fitting workflow; the data are synthetic rather than measurements from a laboratory experiment.

![Parameter fitting result](results/05_parameter_fit.png)

[Fit data CSV](results/05_parameter_fit.csv) · [Fit summary](results/05_parameter_fit.txt)

---

## 14. Numerical methods and solver selection

The `simulate()` function passes the selected method to SciPy's `solve_ivp`. The following guidance is a starting point, not a guarantee that a particular method is best for every model.

| Method | General guidance |
|---|---|
| `RK45` | General-purpose first choice for many non-stiff systems. |
| `RK23` | Lower-order explicit method for non-stiff systems. |
| `DOP853` | High-accuracy explicit method for non-stiff systems. |
| `Radau` | Implicit method often suitable for stiff systems. |
| `BDF` | Implicit method often suitable for stiff systems. |
| `LSODA` | Automatically switches between non-stiff and stiff methods. |

A system may be stiff when its variables evolve on very different time scales. In such cases, an explicit method may require very small steps. An implicit solver such as `Radau` or `BDF` may be more efficient. Compare solver success, output profiles, tolerances, and function-evaluation counts rather than assuming one method is universally superior.

The solver's `rtol` and `atol` control its local error estimates. Tightening them can improve numerical accuracy but may increase computation time. Numerical results should be checked for sensitivity to solver settings when precision matters.

---

## 15. Modeling assumptions and limitations

1. **A proposed network is supplied by the user.** KineticsLab simulates the defined reaction channels; it does not enumerate all possible mechanisms or prove which mechanism occurs experimentally.
2. **Kinetic orders are model inputs.** When orders are omitted, the elementary-step mass-action assumption is used. For empirical or non-elementary rate laws, explicit orders should be provided.
3. **Species names are symbolic labels.** The lightweight parser is not a complete chemical-formula parser. It does not interpret subscripts, ionic charges, phases, or full chemical notation.
4. **Elemental balance requires composition data.** The user must supply the atom counts for each species. The program does not infer elemental composition from a species name.
5. **Units are not automatically converted.** Users must keep concentration, time, rate constants, and fitted parameter units consistent. The rate-constant units depend on the kinetic orders.
6. **Numerical integration is approximate.** `solve_ivp` controls estimated numerical error but does not impose a hard non-negativity constraint on the integrated concentrations.
7. **Fixed concentrations represent external reservoirs.** Conservation of the dynamic subsystem may not hold when fixed species supply or remove material.
8. **Steady-state and stability results are numerical diagnostics.** A small final derivative is not proof of thermodynamic equilibrium. Eigenvalue-based stability is local and should be evaluated at a candidate steady state.
9. **Parameter estimates depend on model and data quality.** Strong parameter correlations, limited observations, measurement noise, poor initial guesses, or an incorrect mechanism can make parameters difficult to identify. Reported standard errors are local approximations.
10. **Lotka–Volterra and Oregonator examples are mathematical models.** Their reaction channels are a computational representation of the corresponding ODE terms, not literal atom-balanced elementary reaction mechanisms.
11. **The reversible arrow is not itself a reverse-rate setting.** When parsing a reversible equation, provide a positive `reverse_rate` to enable reverse kinetics.

---

## 16. References and attribution

### Starter code

The supplied starter file `kinetics_plots.py` identifies Love Sundin as its author and gives the date 2024-11-09. KineticsLab acknowledges this starting point and retains a compatibility-facing `Reaction` / `plot_reactions` interface. The supplied file header did not include a source URL or license notice. Check the original license terms before publicly redistributing the starter file or derivative portions of its source. Additional notes are in `THIRD_PARTY_NOTICES.md`.

### Python libraries and technical documentation

- NumPy documentation: <https://numpy.org/doc/stable/>
- SciPy `solve_ivp` documentation: <https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html>
- SciPy `least_squares` documentation: <https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html>
- SciPy linear algebra documentation: <https://docs.scipy.org/doc/scipy/reference/linalg.html>
- lmfit documentation: <https://lmfit.github.io/lmfit-py/>
- Matplotlib documentation: <https://matplotlib.org/stable/>
- pytest documentation: <https://docs.pytest.org/>

### Project documentation

- `docs/MATHEMATICS_AND_PYTHON_GUIDE.md` — expanded explanations of the equations, numerical methods, Python implementation, libraries, and limitations.
- `docs/KineticsLab_Final_Project_Report.pdf` — final project report.
- `docs/KineticsLab_Final_Project_Report.docx` — editable report.
- `DEVELOPMENT.md` — development stages, implementation challenges, design decisions, and verification record.
- `AI_USAGE.md` — disclosure of AI-assisted learning and development support.
- `THIRD_PARTY_NOTICES.md` — third-party attribution and license notes.

---

## Summary

KineticsLab connects a chemical reaction description to a numerical and analytical workflow. `reaction.py` stores individual reaction definitions; `network.py` converts a set of reactions into a stoichiometric matrix and an ODE right-hand side; `simulation.py` integrates that system with `solve_ivp`; `plotting.py` visualizes the results; `analysis.py` examines stationarity, local stability, and conservation; `fitting.py` estimates selected rate constants from concentration-time observations; and `validation.py` checks selected analytical and chemical constraints.

The main contribution is not merely drawing concentration curves. It is organizing these capabilities around one reusable reaction-network model so that the same mathematical system can be simulated, analyzed, fitted, and tested.
