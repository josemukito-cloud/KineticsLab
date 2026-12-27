# KineticsLab — Development History and Original Contributions

**Project:** KineticsLab — A Python Framework for Chemical Reaction Kinetics Simulation and Analysis  
**Purpose of this document:** To record how the project was planned and developed, the technical problems addressed, the decisions made to solve them, and the features added beyond the supplied starter program.

> **How to read this record:** The stages below describe the development sequence reconstructed from the original proposal, the supplied starter file, the completed source code, the tests, the generated outputs, and the project-guidance conversations. They are a technical development history, not a day-by-day diary. No unrecorded crash, traceback, or experimental result is claimed. The `AI_USAGE.md` file separately records the actual topics discussed with ChatGPT and how AI assistance was checked.

---

## 1. Project conception and initial goals

The project began with a practical problem in chemical kinetics: once a reaction system contains several reactions and intermediate species, manually writing and solving every concentration differential equation becomes repetitive and error-prone. A useful program should let a user define a proposed reaction network once, then reuse that network for numerical simulation, visualization, analysis, and parameter estimation.

The initial proposal identified three limitations in the supplied `kinetics_plots.py` starter program:

1. **Numerical limitations:** the starter used a fixed-step forward Euler update. The proposal identified accumulated numerical error and possible negative concentrations as concerns for longer or more demanding simulations.
2. **Limited analysis:** the starter mainly plotted concentration against time. It did not provide the planned steady-state, stability, phase-space, or systematic validation tools.
3. **No experimental fitting workflow:** the starter simulated a model but did not estimate unknown rate constants by comparing simulated concentrations with measured data.

The proposal therefore set five main development targets:

- Improve reaction definition and add simple reaction-string parsing.
- Replace the fixed-step Euler calculation with SciPy's ODE integration interface.
- Add concentration, phase-portrait, and reaction-flux visualization together with dynamical analysis.
- Fit selected rate constants to noisy synthetic or experimental concentration-time data.
- Validate numerical results against analytical solutions and conservation relationships.

The central design decision was to make one reaction-network model the shared foundation for the entire application. The simulation, plotting, analysis, and fitting modules should all use the same network representation rather than each implementing a separate version of the chemistry.

## 2. Reference program and initial code review

The starting reference was the user-supplied file `kinetics_plots.py`. Its source header identifies **Love Sundin** as the author and gives the date **2024-11-09**. The file contains:

- A `Reaction` class whose constructor accepts reactant and product dictionaries, a forward rate constant, and an optional reverse rate constant.
- A `plot_reactions()` function that collects the species in a reaction list.
- Matrix-based calculations for reaction concentration dependencies and the effect of reaction channels on species.
- A fixed-step Euler integration loop.
- A Matplotlib concentration-versus-time plot.

This was a useful starting point because it already represented reactions as structured data and used matrices to connect reaction rates with concentration changes. The intention was not to discard that idea, but to develop it into a more reusable and testable framework.

### What was retained as a design reference

- The basic reaction representation using reactant and product dictionaries.
- The forward/reverse rate-constant concept.
- The matrix-based relationship between reaction progress and changes in species concentrations.
- Familiar argument names such as `reactant_dict`, `product_dict`, `forward_rate`, and `reverse_rate`.
- A compatibility-facing `plot_reactions()` function so that users familiar with the original interface still have a similar entry point.

### What was redesigned

The new package does not use the original fixed-step Euler loop as its simulation engine. It reorganizes the calculation around a stoichiometric matrix and a reaction-rate vector, then passes the resulting derivative function to `scipy.integrate.solve_ivp`. The implementation is divided into separate modules so the reaction model can be tested and reused without coupling every operation to plotting.

The supplied starter file did not include a repository URL or a license notice in its header. Its author and date are therefore acknowledged here, but the original source's license and redistribution terms should be checked before publicly redistributing the starter file or any source-derived material. See `THIRD_PARTY_NOTICES.md`.

## 3. Development stages

### Stage 1 — Define the program structure

The first architectural decision was to separate the project into modules with specific responsibilities:

| Module | Planned responsibility |
|---|---|
| `reaction.py` | Store one reaction and parse simple reaction strings. |
| `network.py` | Combine reactions, index species, construct the stoichiometric matrix, and calculate the ODE right-hand side. |
| `simulation.py` | Integrate the ODE system and store the numerical results. |
| `plotting.py` | Visualize concentrations, phase portraits, and reaction fluxes. |
| `analysis.py` | Evaluate approximate steady state, local stability, Jacobians, and conservation laws. |
| `fitting.py` | Estimate selected reaction rate constants from concentration-time data. |
| `validation.py` | Check analytical solutions, conservation, and elemental balance. |
| `kinetics_plots.py` | Preserve a familiar interface for users of the supplied starter program. |

This division avoids mixing different jobs. For example, changing a plot style should not change the differential equations, and fitting a rate constant should call the same simulation model used by a normal forward simulation.

### Stage 2 — Create reaction data and input validation

The `reaction.py` module introduced a frozen `Reaction` dataclass and the `parse_reaction()` helper.

A reaction stores reactant and product stoichiometric coefficients separately from forward and reverse kinetic orders. This separation is important: stoichiometric coefficients describe how species are consumed or produced, whereas kinetic orders describe how concentrations affect the rate law. The two are equal for an elementary mass-action step, but they need not be equal for an empirical rate law or an overall non-elementary reaction.

When explicit kinetic orders are not provided, the code uses the corresponding stoichiometric coefficients as a default mass-action assumption. The user can provide explicit orders when a measured or proposed rate law differs from that assumption.

The parser accepts simple symbolic strings such as:

```text
2 A + B <-> C
```

It separates the left and right sides at one recognized arrow, splits each side into terms, extracts an optional numerical coefficient and a species label, and combines repeated labels. A missing coefficient is interpreted as 1. The parser is intentionally lightweight: it recognizes symbolic species names, not every valid chemical formula, charge, phase label, or bracket convention.

Validation was added before reaction data is used by the network. The implementation checks mapping inputs, non-empty species labels, positive finite stoichiometric coefficients, finite non-negative rate constants, and finite non-negative kinetic orders. Invalid input raises an informative exception instead of silently entering the numerical calculation.

**Development decision:** keeping parsing separate from chemical validation prevents a simple text parser from pretending to understand molecular composition. Elemental balance is checked in `validation.py` only when the user supplies the elemental composition of each species.

### Stage 3 — Build a reaction network and translate chemistry into an ODE model

The `network.py` module introduced `ReactionNetwork`. It combines several `Reaction` objects into one coupled system.

The network first collects all species and sorts them into a consistent order. It then builds a mapping from each species name to its numerical index. This is necessary because the ODE solver works with numerical arrays, while users naturally define reactions with names such as `A`, `B`, and `C`.

For species *i* and reaction *j*, the stoichiometric matrix is defined by:

$$
S_{ij}=\nu_{ij}^{\mathrm{product}}-\nu_{ij}^{\mathrm{reactant}}.
$$

For a network such as:

$$
A\xrightarrow{R_1}B,\qquad B\xrightarrow{R_2}C,
$$

using species order `(A, B, C)` and reaction order `(R1, R2)`, the matrix is:

$$
S=\begin{bmatrix}
-1 & 0\\
1 & -1\\
0 & 1
\end{bmatrix}.
$$

The network calculates forward and reverse mass-action rates for each reaction. For a general reaction channel, the forward rate has the form:

$$
v_{j,f}=k_{j,f}\prod_i C_i^{\alpha_{ij,f}},
$$

with an analogous expression for the reverse rate. The net rate of a reversible channel is the forward rate minus the reverse rate. The species derivatives are then calculated using:

$$
\frac{d\mathbf C}{dt}=S\mathbf v(\mathbf C).
$$

The `rhs()` method implements this final expression. It is the connection between the chemical model and the numerical ODE solver.

### Stage 4 — Connect `ReactionNetwork` to `solve_ivp`

The `simulation.py` module uses `scipy.integrate.solve_ivp` instead of the starter program's fixed-step Euler loop. `simulate()` validates the time interval and solver settings, creates the initial numerical state, passes `network.rhs` to `solve_ivp`, and collects the resulting concentrations and reaction rates in a `SimulationResult` object.

#### Main implementation challenge: the solver state and the full reaction-network state are not always the same

A significant design challenge was deciding what the ODE solver should integrate when a network contains fixed-concentration species.

`solve_ivp` integrates a one-dimensional state vector. Its derivative function must return one derivative for each variable in that vector. However, a reaction-rate expression may depend on a species whose concentration is held constant externally. Such a species must affect the rate law, but it should not be treated as a changing variable by the integrator.

For example, consider a reaction whose rate depends on both A and B, while B is maintained at a fixed concentration by an external reservoir. The solver should integrate A (and any other dynamic species), but the rate calculation still needs the current value of B.

The implemented solution separates the two representations:

1. `initial_state()` creates an array containing only dynamic species.
2. `full_concentrations()` reconstructs the complete species-concentration array by inserting the fixed values alongside the current dynamic state.
3. `reaction_rates()` uses the complete concentration array to calculate forward and reverse rates.
4. `rhs()` multiplies the net reaction rates by the full stoichiometric matrix, then returns only the derivatives corresponding to dynamic species.

This makes the dimension of the returned derivative match the dimension of the state integrated by `solve_ivp`, while fixed species still influence the kinetics. The tests include a fixed species that affects a reaction rate and a network in which all species are fixed. In the all-fixed case, there is no dynamic ODE state to integrate, so `simulate()` preserves the fixed concentrations and calculates the reaction fluxes without calling the ODE solver.

A second solver-related design point was the difference between requested output times and internal integration steps. The `t_eval` argument controls the times at which results are reported; it does not force the adaptive solver to use those same internal step sizes. The solver's error control is influenced by `rtol`, `atol`, the chosen method, and optional limits such as `max_step`.

A further numerical limitation is that `solve_ivp` does not impose a hard non-negativity constraint. The mass-action rate evaluator uses non-negative trial concentrations when evaluating concentration powers, preventing invalid powers during internal solver stages. However, the returned integrated state is not silently clipped. If a reported concentration is significantly negative, the simulation function issues a warning and suggests tighter tolerances, a smaller maximum step, or a stiff solver where appropriate.

**How the design was checked:** tests verify the derivative and integration path for ordinary dynamic species, fixed-concentration species, and the all-fixed edge case. This records a real interface/design problem visible in the implementation; it does not claim that a particular unrecorded runtime traceback occurred.

### Stage 5 — Store results independently from plots

The `SimulationResult` dataclass in `simulation.py` stores:

- The output time points and ordered species names.
- A concentration matrix with shape `(number of species, number of time points)`.
- Forward, reverse, and net reaction-rate histories.
- The solver method, success status, termination message, and solver evaluation counters where available.

The `concentration(species)` method retrieves one species profile by name. The `to_csv()` method exports time and concentration columns to a CSV file.

This result object separates computation from presentation. A result can be plotted, analyzed, fitted against, or exported without rerunning the chemistry simply to change a graph.

### Stage 6 — Add visualization tools

The `plotting.py` module uses Matplotlib and accepts a `SimulationResult` rather than independently simulating reactions.

Three plotting functions were added:

- `plot_concentrations()` displays concentration against time for selected species.
- `plot_phase_portrait()` displays one species concentration against another, showing the trajectory in concentration space.
- `plot_fluxes()` displays forward, reverse, or net progress rates for selected reaction channels.

Keeping the plotting functions separate from `simulate()` means that the same numerical result can be used for several visualizations and the plotting code does not determine the numerical method.

### Stage 7 — Add dynamical-system analysis

The `analysis.py` module adds tools for examining the behavior of a simulated or proposed reaction network.

**Approximate steady-state diagnosis.** `steady_state_report()` checks two conditions near the end of a trajectory: the infinity norm of the final concentration-derivative vector must be sufficiently small, and the relative concentration variation over a final output window must be sufficiently small. Both conditions are required. This is a numerical stationarity test; it is not, by itself, proof of thermodynamic equilibrium.

**Numerical Jacobian.** `numerical_jacobian()` estimates how each concentration derivative responds to a small change in each dynamic concentration. It uses a centered finite-difference approximation rather than requiring symbolic differentiation:

$$
J_{ij}\approx\frac{f_i(\mathbf C+h\mathbf e_j)-f_i(\mathbf C-h\mathbf e_j)}{2h}.
$$

**Local stability.** `stability_analysis()` calculates the eigenvalues of this Jacobian. Negative real parts indicate decaying linearized modes; a positive real part indicates at least one growing mode. Eigenvalues near zero can make the linear test inconclusive. The implementation also checks for neutral directions associated with conserved quantities and can identify stability within a stoichiometric compatibility class when the relevant conditions are met. This analysis should be applied at a state that has first been shown to be approximately steady.

**Conservation laws.** `conservation_laws()` uses the null space of the transposed stoichiometric matrix to find vectors `w` satisfying:

$$
\mathbf w^T S=0.
$$

Each such vector defines a linear invariant `w.T @ C`. `conservation_drift()` then evaluates how much the corresponding quantity changes over the simulated trajectory. The analysis applies to the complete stoichiometric scheme; fixed-concentration species act as external reservoirs, so the same total need not be conserved within the integrated dynamic subsystem alone.

### Stage 8 — Add rate-constant fitting

The `fitting.py` module connects parameter estimation with the same simulation engine used for forward prediction.

`ParameterSpec` stores an initial parameter guess and lower/upper bounds. Parameters are addressed by reaction index and rate direction, for example:

```text
r0.k_forward
r1.k_reverse
```

`fit_rate_constants()` accepts a reaction network, measurement times, observed concentration arrays, and the parameter specifications. For each trial set of rate constants, it creates a candidate network with `copy_with_rates()`, runs `simulate()`, and extracts predictions for the observed species.

The residual for an observation is the difference between predicted and measured concentration. If measurement standard deviations are supplied through `sigma`, residuals are divided by those uncertainties, giving a weighted least-squares objective. If no uncertainties are supplied, ordinary unweighted least squares is used.

Two optimization backends are supported:

- **lmfit:** uses named parameters and their bounds through `lmfit.Minimizer` with its least-squares method.
- **SciPy fallback:** uses `scipy.optimize.least_squares` with parameter bounds.

With `backend="auto"`, the code tries to import lmfit and uses SciPy's least-squares implementation if lmfit is unavailable. This fallback makes the fitting workflow usable in environments where the optional fitting package cannot be installed, while keeping the fitting objective the same.

The fitting result stores estimated parameters, available standard errors and covariance information, optimizer status, backend information, and diagnostic quantities such as RMSE, R-squared, chi-square, reduced chi-square, AIC, and BIC.

**Scope limitation:** the current fitting implementation estimates selected forward and reverse rate constants. It does not automatically optimize reaction orders, invent missing reaction channels, or discover a mechanism. A good fit is evidence that a proposed model can describe the supplied observations under the selected assumptions; it is not proof that the mechanism is unique or chemically correct.

### Stage 9 — Add validation functions and worked examples

The `validation.py` module provides several checks that do not depend on visual inspection alone:

- `validate_first_order_decay()` compares a numerical trajectory with the analytical solution `A(t) = A0 exp(-k t)`.
- `validate_closed_mass_conservation()` checks a user-specified weighted sum of concentrations over time.
- `elemental_imbalance()` calculates product-minus-reactant element counts when the user provides each species' composition.
- `assert_elementally_balanced()` raises an error when an elemental imbalance exceeds the selected tolerance.

Five example scripts were added to demonstrate different capabilities:

| Example | Main purpose | Main features demonstrated |
|---|---|---|
| `01_first_order.py` | First-order decay, `A -> B` | Numerical/analytical comparison, conservation, concentration and flux plots |
| `02_reversible.py` | Reversible `A <-> B` | Forward/reverse kinetics, analytical equilibrium, steady-state and stability tools |
| `03_lotka_volterra.py` | Predator-prey system | Coupled nonlinear ODEs, time-series plots, phase portrait |
| `04_oregonator.py` | Reduced dimensionless Oregonator | Three-variable dynamics and a stiff solver (`Radau`) |
| `05_parameter_fit.py` | Recover a rate constant from noisy synthetic data | Bounded nonlinear fitting, uncertainty and fit diagnostics |

The Lotka–Volterra and Oregonator examples are mathematical demonstrations of coupled dynamical systems. Their reaction channels are phenomenological representations of the equations, not claims that the channels are literal atom-balanced chemical mechanisms.

### Stage 10 — Automated testing, documentation, and project packaging

The `tests/` directory checks the main behaviors in the code:

- `test_core.py` checks reaction parsing, first-order analytical agreement, reversible equilibrium, fixed-concentration behavior, elemental balance, conservation laws, invalid inputs, and the Oregonator derivative representation.
- `test_analysis.py` checks a known Jacobian result and steady-state/stability behavior for a reversible system.
- `test_fitting.py` checks recovery of a rate constant from noisy synthetic data and checks invalid fitting inputs.
- `test_legacy.py` checks that the compatibility wrapper preserves the expected initial output point and matrix return behavior, and that the flux plotting function returns a figure and axes.

Documentation was added to explain the scientific model, the mathematical equations, the package architecture, installation, examples, limitations, and third-party references. `AI_USAGE.md` records the actual project-guidance conversations and describes how AI-assisted explanations were reviewed. `THIRD_PARTY_NOTICES.md` records the available attribution information for the starter file and the external libraries.

## 4. Technical challenges and how they were addressed

The following table summarizes the main implementation and modeling issues addressed during development. These are design and numerical challenges reflected in the implementation and tests, not invented runtime errors.

| Challenge | Why it matters | Method used in KineticsLab | How it is checked / remaining caveat |
|---|---|---|---|
| Converting named species into numerical arrays | ODE solvers require vectors and matrices, while reactions are easier to define with names | Build a sorted species list and a stable name-to-index mapping in `ReactionNetwork` | Tests exercise network calculations and named concentration retrieval |
| Keeping stoichiometry separate from kinetic order | Reaction coefficients do not universally determine an experimental rate law | Store `reactant_dict` / `product_dict` separately from `forward_orders` / `reverse_orders` | Explicit orders can be supplied; default orders are an elementary-step mass-action assumption |
| Matching the `solve_ivp` state dimension | The solver expects one derivative for every integrated state variable | Integrate only dynamic species; reconstruct the full concentration vector for rate evaluation; return only dynamic derivatives | Fixed-species and all-fixed network tests; external reservoirs mean dynamic-subsystem totals may not be conserved |
| Choosing numerical output points | Reported data points are not the same as solver-internal steps | Use `t_eval` for output sampling and solver tolerances / `max_step` for integration control | Documented in `simulate()`; users still need suitable tolerances and methods |
| Handling possible negative numerical values | Adaptive integration does not impose exact positivity constraints | Use non-negative trial concentrations when evaluating kinetic powers and warn for significantly negative returned states without silently clipping them | Negative values remain a possible numerical/model issue and require user inspection |
| Estimating parameters from concentration data | Every parameter trial requires a new model prediction | Build a candidate network, run `simulate()`, compute residuals, and optimize bounded rate constants | Synthetic-data recovery test; estimates can still be non-identifiable or model-dependent |
| Distinguishing chemical balance from numerical conservation | A solver can conserve a mathematical invariant even if the reaction formula is not elementally balanced | Provide separate stoichiometric-conservation and elemental-composition checks | Elemental composition must be supplied explicitly by the user |
| Interpreting zero eigenvalues | Conserved quantities can create neutral directions in the full state space | Compare near-zero eigenvalues with the number of expected conservation modes | Local linear stability can remain inconclusive for non-hyperbolic states |

## 5. Original contributions and feature enhancements

The project is an extension of the supplied starter program, not a claim that every idea or line of code originated independently. The reference material and the implemented changes are distinguished below.

### 5.1 Reference material and parts used

| Reference | Parts used as a starting point | How they were treated |
|---|---|---|
| User-supplied `kinetics_plots.py`, source header naming Love Sundin and dated 2024-11-09 | Reaction objects with reactant/product dictionaries; forward/reverse rate-constant concept; matrix-based reaction calculations; concentration plotting interface | Used as the conceptual and compatibility reference. The numerical engine was redesigned around `ReactionNetwork`, a stoichiometric matrix, a rate vector, and `solve_ivp`; the original Euler integration loop was not retained as the new engine. |
| Project proposal | Goals of replacing Euler integration, adding analysis and fitting, and validating against analytical/conservation checks | Used to set the project's scope and decide which features to implement. |
| NumPy and SciPy documentation | Array and matrix operations, ODE integration, null-space calculation, least-squares optimization | Used as technical documentation for external library interfaces, not as a source of chemical mechanisms. |
| Matplotlib, lmfit, and pytest documentation | Plotting, parameter-management/fitting interfaces, and automated testing | Used to guide use of the respective libraries. |

### 5.2 Features added or substantially extended in KineticsLab

The following table states the concrete contributions beyond the starter program.

| Added or improved feature | Implementation | Why it is a substantive contribution |
|---|---|---|
| Modular package architecture | `kineticslab/reaction.py`, `network.py`, `simulation.py`, `plotting.py`, `analysis.py`, `fitting.py`, `validation.py` | Separates the data model, mathematical model, numerical solver, analysis, optimization, and checks into reusable components. |
| Validated reaction data model | `Reaction` dataclass and helper validation functions | Adds type-oriented structure, coefficient/rate/order validation, and clear invalid-input errors. |
| Reaction-string parsing | `parse_reaction()` and regular expressions | Lets users define simple symbolic reactions without manually writing dictionaries. |
| Independent stoichiometric coefficients and kinetic orders | `forward_orders` and `reverse_orders` | Supports empirical or proposed rate laws that differ from the overall reaction coefficients. |
| General reaction-network construction | `ReactionNetwork` and `stoichiometric_matrix` | Combines multiple reaction channels into a consistent coupled ODE model. |
| Fixed-concentration species | `fixed_concentrations`, `initial_state()`, `full_concentrations()`, and `rhs()` | Lets fixed species affect rate laws without being integrated as dynamic variables. |
| Adaptive ODE simulation | `simulate()` using `solve_ivp` | Replaces the starter's fixed-step Euler loop with configurable numerical integration and tolerance control. |
| Reusable simulation results | `SimulationResult` and `to_csv()` | Stores concentrations and reaction-rate histories and makes them available to other modules. |
| Additional visualization | `plot_phase_portrait()` and `plot_fluxes()` alongside concentration plots | Shows dynamical trajectories and reaction progress rates, not only concentration-time curves. |
| Dynamical-system analysis | Steady-state diagnostic, numerical Jacobian, eigenvalue classification, conservation-law basis and drift | Adds mathematical analysis of a proposed network beyond plotting. |
| Bounded rate-constant fitting | `ParameterSpec`, `fit_rate_constants()`, lmfit / SciPy backends | Connects experimental measurements to repeated numerical simulations and estimates selected kinetic parameters. |
| Scientific validation helpers | Analytical first-order check, weighted conservation check, elemental imbalance and balance assertion | Tests the numerical model against known solutions and explicit conservation information. |
| Worked demonstration suite | Five scripts in `examples/` | Demonstrates simple decay, reversibility, nonlinear coupled systems, stiff integration, and parameter recovery. |
| Legacy compatibility wrapper | Root-level `kinetics_plots.py` | Keeps the familiar `Reaction` and `plot_reactions()` entry point while routing the calculation through the new adaptive simulation engine. |
| Automated regression tests | Four test modules in `tests/` | Provides repeatable checks for core behavior, analysis, fitting, and compatibility. |

The compatibility wrapper preserves the main legacy function argument names and the optional `return_matrices` behavior. It maps the old fixed-concentration selection to the new network representation. It also includes the requested start-time point in the returned data and avoids performing an extra Euler update beyond the requested final time. The wrapper does not reintroduce the old Euler algorithm; it calls the new `simulate()` function.

### 5.3 What is not claimed as an original contribution

- The project does not claim to have invented the stoichiometric-matrix method, mass-action kinetics, Runge–Kutta methods, numerical Jacobians, null-space conservation analysis, or nonlinear least squares.
- NumPy, SciPy, Matplotlib, lmfit, and pytest are third-party libraries and are credited as such.
- The starter program's author is acknowledged. The original starter's license was not included in the supplied file, so public redistribution should follow a license check.
- The Lotka–Volterra and Oregonator examples demonstrate known mathematical models; the contribution is their implementation as worked demonstrations in this framework, not the invention of those models.

## 6. Verification and observed results

The project was checked with automated tests, analytical comparisons, conservation checks, and example execution. The following commands were used from the project root:

```bash
MPLBACKEND=Agg PYTHONPATH=. python -m pytest -q
python -m compileall -q kineticslab kinetics_plots.py examples tests
python examples/01_first_order.py
python examples/02_reversible.py
python examples/03_lotka_volterra.py
python examples/04_oregonator.py
python examples/05_parameter_fit.py
```

The recorded validation run reports:

| Check | Observed result | Interpretation |
|---|---:|---|
| Automated test suite | 15 passed | The implemented test cases passed in the recorded environment. |
| First-order analytical comparison | Maximum absolute error: `8.886312130584884e-09 M` | Numerical decay agreed closely with `A(t) = A0 exp(-k t)` for the tested parameters. |
| Closed 1:1 `A -> B` conservation | Maximum drift in `A + B`: `4.440892098500626e-16 M` | The tested numerical trajectory preserved the specified total to floating-point precision. |
| Reversible `A <-> B` equilibrium | Numerical endpoint agreed with analytical prediction to approximately `1.2e-08 M` | The tested reversible system approached its expected stationary composition. |
| Synthetic parameter recovery | True `k = 0.42000 s^-1`; fitted `k = 0.421559293 s^-1` | The optimizer recovered a value close to the known parameter for the seeded synthetic dataset. |
| Oregonator derivative comparison | Agreement to floating-point tolerance at the tested state | The reaction-channel construction reproduced the specified dimensionless ODE right-hand side for that test. |
| Python bytecode compilation | Completed successfully in the recorded run | The checked Python files compiled. |

### Important fitting-backend qualification

In the recorded execution environment, `lmfit` was not installed and the package index could not be reached. Therefore, the synthetic parameter-recovery result and fitting tests were run with `scipy.optimize.least_squares`. The `lmfit` backend is implemented and declared as a dependency, but its execution must still be tested in an environment where `lmfit` is installed. The SciPy fallback is tested; the report does not claim otherwise.

These results validate the selected test cases and parameter sets only. They do not prove that every possible reaction network, experimental dataset, unit convention, or proposed chemical mechanism will be modeled correctly.

## 7. Remaining limitations and possible future improvements

The completed project is an educational and research-prototype framework. The following improvements would be reasonable future work:

1. **Stronger reaction-string grammar:** support a wider range of chemical notation, charges, phase labels, and unambiguous species tokens. The current parser splits terms at plus signs and is designed for simple symbolic names.
2. **Arrow semantics:** the parser recognizes reversible arrow symbols, but the current `Reaction` object determines its displayed arrow from whether `reverse_rate` is positive. The arrow entered by the user is not separately stored. A future version should either preserve the entered arrow or validate that reversible notation is accompanied by an explicitly positive reverse rate.
3. **Deeper immutability:** `Reaction` is a frozen dataclass, but its cleaned dictionaries remain mutable objects internally. Immutable mappings could prevent accidental in-place changes after construction.
4. **More rigorous positivity handling:** the current solver warns about significant negative reported concentrations but does not impose a hard positivity constraint. More advanced positivity-preserving methods or event/step strategies could be investigated for demanding systems.
5. **Broader parameter estimation:** support fitting kinetic orders, initial concentrations, temperature-dependent parameters, or additional model parameters, while accounting for identifiability.
6. **Model comparison and uncertainty:** add profile likelihood, bootstrap, or other uncertainty methods when parameter correlations or non-identifiability make local covariance estimates insufficient.
7. **Additional experimental data formats:** support structured import of measured concentration data and clearer handling of missing observations and units.
8. **Independent lmfit-backend verification:** install lmfit in the target environment and run the same fitting tests against both backends.
9. **License/source verification:** identify the original repository and license for the supplied starter file before public redistribution of any original or derivative source expression.

## 8. References and development resources

1. **Starter program supplied for this project:** `kinetics_plots.py`, source header identifies Love Sundin, dated 2024-11-09. No repository URL or license notice was present in the supplied file header.
2. **Project proposal:** *KineticsLab: Extending and Validating a Python Framework for Chemical Reaction Kinetics Simulation and Analysis*, supplied as the project proposal.
3. **SciPy `solve_ivp` documentation:** https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html
4. **SciPy `least_squares` documentation:** https://docs.scipy.org/doc/scipy/reference/generated/scipy.optimize.least_squares.html
5. **SciPy linear algebra documentation:** https://docs.scipy.org/doc/scipy/reference/linalg.html
6. **lmfit documentation:** https://lmfit.github.io/lmfit-py/
7. **NumPy documentation:** https://numpy.org/doc/stable/
8. **Matplotlib documentation:** https://matplotlib.org/stable/
9. **pytest documentation:** https://docs.pytest.org/
10. **Project's AI-use record:** `AI_USAGE.md`, which summarizes the actual ChatGPT discussions used for conceptual learning and documentation assistance.

## 9. Final development reflection

The most important development decision was to build one consistent reaction-network model and make every later feature reuse it. The `Reaction` class stores the chemical definitions; `ReactionNetwork` translates them into a stoichiometric matrix and concentration derivatives; `solve_ivp` integrates those derivatives; and the analysis and fitting modules reuse the same model to answer different questions.

The main technical challenge was not simply calling an ODE solver. It was providing the solver with a state vector whose dimensions and meaning were consistent with the full reaction network, especially when some concentrations were held fixed. Once that interface was clearly defined, the same network could support simulation, phase-space and flux plots, steady-state and stability analysis, conservation checks, and parameter estimation.

The completed result is therefore more than a replacement plotting function. It is a modular framework for simulating and evaluating a user-proposed reaction network, with explicit validation and documented scientific limitations. The project also preserves a compatibility-facing interface to acknowledge and build on the supplied starter program while clearly identifying the new implementation work.
