# KineticsLab: Mathematics, Numerical Methods, Python, and Libraries

This guide explains the model from the chemical reaction to the final plotted curve. The goal is not simply to use the software, but to understand what each equation means, what each program component calculates, and what the output can and cannot prove.

---

## 1. What is a chemical-kinetics model?

Chemical kinetics studies how quickly reactants disappear and products appear. A reaction mechanism contains one or more reaction steps. Each step contributes to the rate of change of one or more species.

For example:

\[
A \xrightarrow{k} B
\]

means A is converted into B. If it is an elementary first-order step, its reaction progress rate is

\[
v = k[A].
\]

The concentration equations are

\[
\frac{d[A]}{dt}=-k[A], \qquad \frac{d[B]}{dt}=+k[A].
\]

The minus sign means that A is consumed. The plus sign means B is produced. A differential equation describes an instantaneous rate of change, not the concentration itself.

### Concentration and rate units

A concentration might be measured in mol L\(^{-1}\) (M), while time might be measured in seconds. Then a concentration derivative has units M s\(^{-1}\).

For a first-order law, \(v=k[A]\), so \(k\) has units s\(^{-1}\). For a second-order law, \(v=k[A][B]\), so \(k\) has units M\(^{-1}\) s\(^{-1}\). In general, if the total kinetic order is \(n\) and concentration is measured in M, the rate constant has units

\[
[k] = \mathrm{M}^{1-n}\,\mathrm{s}^{-1}.
\]

These units change if the user selects different base units. KineticsLab does not convert units automatically, so all input values must use a consistent system.

---

## 2. Stoichiometry is not always the rate law

A balanced reaction equation tells us how many particles are consumed and produced. These are the **stoichiometric coefficients**.

For

\[
2A+B\rightarrow C,
\]

the stoichiometric coefficients are 2 for A, 1 for B, and 1 for C. They imply

\[
\frac{d[A]}{dt}=-2v,\quad \frac{d[B]}{dt}=-v,\quad \frac{d[C]}{dt}=v.
\]

They do not, by themselves, prove that \(v=k[A]^2[B]\). That rate law follows from the law of mass action when the written step is treated as an elementary step. For an overall reaction that combines several elementary steps, the experimentally observed kinetic orders may differ from the overall stoichiometric coefficients.

KineticsLab therefore stores two separate pieces of information:

- `reactant_dict` and `product_dict`: stoichiometric coefficients; these determine what is consumed or produced.
- `forward_orders` and `reverse_orders`: exponents in the forward and reverse rate laws.

If explicit orders are omitted, the software defaults them to the relevant stoichiometric coefficients. That default is convenient for elementary-step models, but a user should provide measured or derived orders for a non-elementary empirical rate law.

Example with an empirical rate law:

```python
reaction = Reaction(
    reactant_dict={"A": 1, "B": 1},
    product_dict={"C": 1},
    forward_rate=2.5,
    forward_orders={"A": 1, "B": 0.5},
)
```

This represents the net stoichiometry A + B -> C but the rate law \(v_f=2.5[A][B]^{1/2}\). The unusual order is allowed mathematically; it still needs chemical justification and consistent units.

---

## 3. The stoichiometric matrix

Suppose a model has \(m\) species and \(r\) reaction channels. The **stoichiometric matrix** \(S\) has one row per species and one column per reaction channel.

For the simple reaction A -> B:

\[
S=\begin{bmatrix}-1\\+1\end{bmatrix}.
\]

The column has -1 for A because A is consumed and +1 for B because B is produced.

For two reactions,

\[
A\xrightarrow{k_1}B,\qquad B\xrightarrow{k_2}C,
\]

the species order (A, B, C) gives

\[
S=\begin{bmatrix}
-1 & 0\\
+1 & -1\\
0 & +1
\end{bmatrix}.
\]

The rate vector contains one progress rate for each reaction:

\[
\mathbf v=\begin{bmatrix}v_1\\v_2\end{bmatrix}.
\]

The net differential equation is

\[
\boxed{\frac{d\mathbf C}{dt}=S\mathbf v(\mathbf C)}.
\]

Here:

- \(\mathbf C\) is the vector of all species concentrations.
- \(S\) tells us how each reaction changes every species.
- \(\mathbf v(\mathbf C)\) tells us how fast each reaction proceeds at the current concentrations.
- Multiplication by \(S\) converts reaction progress rates into concentration derivatives.

This matrix expression is the mathematical core of KineticsLab.

### Why use matrices?

A matrix avoids writing a separate hand-coded differential equation for every compound. Once the species and reactions have been listed, the program builds \(S\) automatically. It is then possible to add, remove, or reorder reaction channels without rewriting the ODE equations manually.

### Forward and reverse reactions

For a reversible channel

\[
A\underset{k_r}{\stackrel{k_f}{\rightleftharpoons}}B,
\]

the forward and reverse rates are

\[
v_f=k_f[A],\qquad v_r=k_r[B].
\]

KineticsLab records both rates and forms the net progress rate

\[
v_{net}=v_f-v_r.
\]

It then uses \(S v_{net}\). The stoichiometric column always points in the forward direction; subtracting the reverse progress rate automatically reverses its contribution.

For multiple reactants, the default elementary-step rate law is a product of powers. For example, A + B -> C gives \(v_f=k_f[A][B]\). The reverse rate uses product species, so it would be \(v_r=k_r[C]\) for an elementary reverse step.

---

## 4. From chemical equations to an initial-value problem

A reaction network becomes a system of ordinary differential equations (ODEs):

\[
\frac{d\mathbf C}{dt}=\mathbf f(t,\mathbf C),\qquad \mathbf C(t_0)=\mathbf C_0.
\]

The initial-value problem has two parts:

1. A derivative function \(\mathbf f\), which tells the solver the rate of change at any state.
2. An initial concentration vector \(\mathbf C_0\), which gives the concentration of every modeled species at the initial time.

KineticsLab's `ReactionNetwork.rhs(time, state)` supplies the derivative function, and `simulate(...)` supplies it to SciPy's ODE solver.

### What is numerical integration?

Usually the coupled ODE system does not have a convenient closed-form solution. A numerical integrator estimates the solution at selected time points.

The original starter used the **forward Euler method**:

\[
\mathbf C_{n+1}=\mathbf C_n+\Delta t\,\mathbf f(t_n,\mathbf C_n).
\]

This means: evaluate the slope now, multiply it by the time step, and move along that straight-line approximation. Euler is easy to understand, but it can accumulate error. If the time step is too large, it may produce inaccurate oscillations or negative concentrations.

KineticsLab replaces that fixed-step update with `scipy.integrate.solve_ivp`. The integrator estimates its local error and adjusts the internal time step to meet the requested tolerances. The points in `t_eval` specify where the user wants the solution stored; they do not force the solver to use that spacing internally.

### Absolute and relative tolerances

`rtol` is the relative error tolerance. It scales with the size of the estimated state. `atol` is the absolute error tolerance and is especially important when a concentration is near zero.

A smaller tolerance generally requests greater numerical accuracy and more computation. Tolerances are not a substitute for checking convergence: repeat an important calculation with tighter tolerances and, where suitable, a different solver.

### Choosing an ODE method

- `RK45` is an explicit Runge-Kutta method and is a reasonable first choice for many non-stiff systems.
- `DOP853` is a high-order explicit method that is useful for high-precision non-stiff calculations.
- `Radau` and `BDF` are implicit methods often useful for stiff systems.
- `LSODA` switches between Adams and BDF methods using stiffness detection.

A **stiff ODE** contains different time scales in the same system. One intermediate may change very rapidly while another changes slowly. An explicit solver can then be forced to take extremely small steps to remain stable. An implicit method can be more efficient for such a problem, although it is not automatically more accurate for every model.

### Important correction about non-negative concentrations

`solve_ivp` is an adaptive ODE integrator, not a general constrained optimizer. It does not mathematically guarantee \(C_i(t)\geq 0\) at every returned point. KineticsLab clips trial concentrations to zero only while evaluating rate-law powers, so negative trial values do not create invalid fractional powers. It does not silently clip the integrated output, because output clipping can conceal solver errors and alter conservation totals. A warning is raised when the output becomes more negative than the configured threshold.

If a trajectory has a negative concentration, first check the mechanism and units, then try a stiff solver where appropriate, tighter tolerances, or a smaller maximum step. For demanding applications, consider a positivity-preserving integration method and validate it independently.

---

## 5. Species held at constant concentration

Some laboratory setups maintain a reactant in large excess, so its concentration is approximated as constant. KineticsLab represents this with `fixed_concentrations`.

A fixed species still appears in the rate law. It is simply excluded from the differential state vector. For example, for A + B -> C with [B] fixed at 0.5 M:

\[
v=k[A][B]=0.5k[A].
\]

The program integrates A and C while using 0.5 for B at every derivative evaluation.

This is a **chemostat** or fixed-reservoir approximation. Since the reservoir supplies or removes material externally, a conservation law for only the simulated species may no longer hold. Do not interpret this approximation as a closed batch reactor.

---

## 6. Concentration plots, phase portraits, and fluxes

### Concentration-time plots

A concentration-time graph plots each selected \(C_i(t)\). It is useful for identifying depletion, product buildup, induction periods, and oscillations.

### Phase portraits

A phase portrait plots one concentration against another, such as [A] on the horizontal axis and [B] on the vertical axis. It removes explicit time from the axes and shows the trajectory through state space.

A trajectory that approaches a point may indicate an attracting steady state. A closed loop can indicate periodic behavior, such as a limit cycle. A phase portrait alone is not proof of a physical mechanism; the underlying model and numerical solution must also be checked.

### Reaction flux plots

A reaction flux is the progress rate of one reaction channel. KineticsLab can plot:

- Forward rate \(v_f(t)\).
- Reverse rate \(v_r(t)\).
- Net rate \(v_f(t)-v_r(t)\).

Concentrations show how much of a species is present. Fluxes show how quickly the modeled reaction channels are proceeding. A concentration can remain almost constant even when forward and reverse fluxes are both large and nearly cancel.

---

## 7. Steady states and local stability

### Steady-state definition

A steady state \(\mathbf C^*\) satisfies

\[
\boxed{\mathbf f(\mathbf C^*)=\mathbf 0}.
\]

Every modeled concentration has zero instantaneous rate of change at that state. A steady state can be an equilibrium, but a driven open system can also have a non-equilibrium steady state with continuing fluxes.

KineticsLab's `steady_state_report` does not solve an exact algebraic equation for \(\mathbf C^*\). It checks the end of a simulated trajectory using two numerical criteria:

1. The infinity norm of the final derivative is small:

\[
\|\mathbf f(\mathbf C_{final})\|_\infty=\max_i |f_i|.
\]

2. The relative range of concentrations in a final time window is small.

The derivative tolerance has concentration-per-time units. The relative-change tolerance is dimensionless. These thresholds must be selected with the experiment's units and scale in mind. The report is an approximate numerical diagnostic, not proof of thermodynamic equilibrium.

### Jacobian matrix

The **Jacobian** describes how each component of the derivative changes when each concentration changes:

\[
J_{ij}=\frac{\partial f_i}{\partial C_j}.
\]

For two species, the Jacobian is a 2 by 2 matrix. The first row describes how the rate of change of the first species responds to both concentrations; the second row does the same for the second species.

KineticsLab estimates the partial derivatives using centered finite differences:

\[
\frac{\partial f_i}{\partial C_j}\approx
\frac{f_i(\mathbf C+h\mathbf e_j)-f_i(\mathbf C-h\mathbf e_j)}{2h}.
\]

Here \(\mathbf e_j\) is a vector that is zero except for a one in position j, and h is a small perturbation. A finite-difference Jacobian is an approximation, so its eigenvalues should be interpreted with the chosen perturbation size and numerical tolerances in mind.

### Eigenvalues and stability

The eigenvalues of the Jacobian describe the local behavior of small disturbances around a steady state.

- If all eigenvalues have negative real parts, nearby perturbations decay in the linearized model: local asymptotic stability.
- If at least one eigenvalue has a positive real part, a perturbation grows: instability.
- If eigenvalues lie on or very close to the imaginary axis, the linear test may be inconclusive.

A chemical network often has **conservation laws**. These can produce zero eigenvalues in the full state-space Jacobian. For a reversible A <-> B system, A + B is conserved. The system cannot move between different total-concentration levels, so one direction in the full state space is neutral even though disturbances within a fixed-total-concentration line decay toward equilibrium.

KineticsLab therefore identifies the number of independent stoichiometric conservation directions and can report stability within a stoichiometric compatibility class when all non-conserved modes decay. This is a local linear result; it does not prove global stability.

---

## 8. Conservation laws and stoichiometric invariants

A vector \(\boldsymbol\ell\) defines a linear conserved total if

\[
\boldsymbol\ell^T S=\mathbf 0^T.
\]

Then

\[
\frac{d}{dt}(\boldsymbol\ell^T\mathbf C)
=\boldsymbol\ell^T\frac{d\mathbf C}{dt}
=\boldsymbol\ell^T S\mathbf v
=0.
\]

Therefore, \(\boldsymbol\ell^T\mathbf C\) remains constant in a closed system. For A -> B, one possible vector is \(\boldsymbol\ell=[1,1]^T\), giving [A] + [B] = constant.

KineticsLab calculates a basis for the left null space of S using a numerical linear-algebra routine. It then evaluates each conserved total along the trajectory. Small drift can occur because numerical integration is approximate. Large drift can indicate a wrong model, solver settings that are too loose, or an implementation error.

For a fixed-concentration species, an external reservoir supplies or removes that species. A full-system conservation vector may therefore fail to be conserved by the state variables that are actually integrated. That is a limitation of the open-system approximation, not automatically a numerical bug.

---

## 9. Elemental balance checks

Stoichiometric conservation is a statement about reaction channels. Elemental balance is a chemical validation step: for each element, the total atom count on the left must equal the count on the right.

For 2 H2 + O2 -> 2 H2O:

- Left: 4 H atoms and 2 O atoms.
- Right: 4 H atoms and 2 O atoms.

KineticsLab requires an explicit dictionary such as:

```python
composition = {
    "H2": {"H": 2},
    "O2": {"O": 2},
    "H2O": {"H": 2, "O": 1},
}
```

The program computes product atom counts minus reactant atom counts. A zero result for every element means that the reaction is elementally balanced under the supplied formula data.

This check does not validate charge balance, electron balance, phase, mechanism plausibility, or the experimental conditions. Those require additional chemistry-specific checks.

---

## 10. Estimating rate constants from measurements

A forward simulation predicts concentrations for a chosen set of rate constants. A fitting algorithm reverses the task: it changes selected rate constants until the predicted data resemble the measured data.

Suppose measurements \(C_i^{obs}(t_j)\) are available. For a parameter vector \(\boldsymbol\theta\), the model predicts \(C_i^{model}(t_j;\boldsymbol\theta)\). The residual is

\[
r_{ij}(\boldsymbol\theta)=C_i^{model}(t_j;\boldsymbol\theta)-C_i^{obs}(t_j).
\]

Least squares seeks parameters that minimize the sum of squared residuals:

\[
\boxed{RSS(\boldsymbol\theta)=\sum_{i,j}r_{ij}(\boldsymbol\theta)^2.}
\]

When each measurement has a known standard deviation \(\sigma_{ij}\), a weighted residual is used:

\[
r_{ij}^{weighted}=\frac{C_i^{model}-C_i^{obs}}{\sigma_{ij}},
\qquad \chi^2=\sum_{i,j}(r_{ij}^{weighted})^2.
\]

Measurements with smaller uncertainty then carry greater weight, as is appropriate when the uncertainty estimates are valid.

### How the fitting loop works

1. Start with initial guesses and bounds for the selected rate constants.
2. Build a candidate reaction network using those values.
3. Run the ODE simulation at the exact observation times.
4. Subtract measured values from predicted values.
5. Return the residual vector to the optimizer.
6. The optimizer proposes new parameter values and repeats the calculation until it converges or reaches a stopping limit.

Parameters are named with a reaction index, such as `r0.k_forward` or `r1.k_reverse`. `ParameterSpec` stores the initial guess and lower/upper bounds.

### Fit diagnostics

- **RMSE** (root mean squared error):

\[
RMSE=\sqrt{\frac{1}{N}\sum_{j=1}^{N}r_j^2}.
\]

It has the same units as the measured concentration.

- **R-squared** compares the residual sum of squares against the total variation in the observed values:

\[
R^2=1-\frac{\sum_j(C_j^{model}-C_j^{obs})^2}
{\sum_j(C_j^{obs}-\overline{C^{obs}})^2}.
\]

An R-squared near one indicates that the model follows the observed variation closely, but it does not prove the mechanism is correct.

- **Chi-square** is the sum of squared weighted residuals.
- **Reduced chi-square** divides chi-square by the residual degrees of freedom (number of scalar observations minus number of fitted parameters).
- **AIC** and **BIC** are information criteria used to compare candidate fits to the same data under compatible assumptions. Lower values are preferred in a comparison, but the values do not have a standalone physical interpretation.
- **Standard error** approximates uncertainty in a fitted parameter from the local curvature/covariance of the least-squares objective. It may be unreliable near parameter bounds or when several parameters produce similar curves.

### Why use lmfit?

`lmfit` wraps numerical optimization in named `Parameter` objects. A parameter can have a value, be fixed or varied, and have lower and upper bounds. Fit results can contain estimated standard errors and other diagnostics. This is convenient for chemical models because rate constants have meaningful names and usually need non-negative bounds.

The project uses `lmfit` as its preferred fitting backend when installed. In the creation environment it was not installed and package installation could not reach the package index, so the same noisy synthetic-data example was executed and tested using `scipy.optimize.least_squares`. This fallback is part of the delivered module. Installing `requirements.txt` enables the lmfit backend.

### Parameter identifiability

A parameter is identifiable if the available data contain enough information to estimate it uniquely (at least locally). If two parameters have very similar effects on the predicted curves, they may be strongly correlated and the fit can become uncertain. Fitting several rate constants from one measured species is not always possible. Measure multiple species, use a range of initial conditions, design experiments that separate pathways, and inspect uncertainty/correlation before making mechanistic claims.

---

## 11. The four worked models

### 11.1 First-order decay

\[
A\xrightarrow{k}B,
\quad \frac{d[A]}{dt}=-k[A],
\quad [A](t)=[A]_0e^{-kt}.
\]

This is the primary analytical test. B forms as A disappears, so A + B remains constant in the closed system.

### 11.2 Reversible isomerization

\[
A\underset{k_r}{\stackrel{k_f}{\rightleftharpoons}}B.
\]

For total concentration \(C_T=[A]+[B]\), the equilibrium condition is

\[
k_f[A]_{eq}=k_r[B]_{eq}.
\]

Therefore,

\[
[A]_{eq}=\frac{k_r}{k_f+k_r}C_T,
\qquad
[B]_{eq}=\frac{k_f}{k_f+k_r}C_T.
\]

This example checks reversible-rate handling and the approach to equilibrium.

### 11.3 Lotka-Volterra population model

The classical equations are

\[
\frac{dX}{dt}=\alpha X-\beta XY,
\qquad
\frac{dY}{dt}=\delta XY-\gamma Y.
\]

X represents prey and Y represents predators. The four terms describe prey reproduction, prey loss by predation, predator reproduction, and predator loss. KineticsLab represents these terms using four mathematical reaction channels. These channels are a bookkeeping device for a population model; they are not a literal atom-balanced chemical mechanism.

### 11.4 Dimensionless Oregonator

The reduced three-variable Oregonator is a model for oscillatory behavior in the Belousov-Zhabotinsky reaction. In dimensionless variables it is

\[
\epsilon\frac{dx}{dt}=qy-xy+x(1-x),
\]

\[
\epsilon'\frac{dy}{dt}=-qy-xy+fz,
\]

\[
\frac{dz}{dt}=x-z.
\]

The state variables are dimensionless and correspond to scaled intermediate concentrations. The positive parameters \(\epsilon\), \(\epsilon'\), q, and f control the relative time scales and feedback. The model is nonlinear because it contains products such as xy and x squared. Under suitable parameters it exhibits oscillatory trajectories. The example uses an educational parameter set \(\epsilon=0.1\), \(\epsilon'=0.1\), q = 0.01, f = 1, with initial state (1, 1, 1). The output uses separate panels because X, Y, and Z have substantially different amplitudes.

The Oregonator's reduced equations can be represented by formal reaction channels to reuse the same matrix engine. Some of those channels are mathematical bookkeeping terms and do not describe literal elementary steps. This is stated explicitly in the example code to avoid a false chemical interpretation.

---

## 12. Python language concepts used in the project

### Classes and objects

`Reaction` and `ReactionNetwork` are classes. A class defines the data and behavior of an object. For example, a `Reaction` object stores reactant coefficients, product coefficients, rate constants, and kinetic orders. A network object stores the list of reactions and calculates the species and matrix information.

### Dictionaries

A dictionary stores key-value pairs. In a reaction, `{"A": 2, "B": 1}` means that A has coefficient 2 and B has coefficient 1. Species names are the keys; numerical coefficients are the values.

### Tuples and lists

A list is an ordered, mutable collection. A tuple is ordered but cannot be changed after creation. KineticsLab stores the reaction list as a tuple after validating it so that the network's reaction order remains stable during a simulation.

### NumPy arrays

NumPy arrays store numerical vectors and matrices. They allow the program to compute a matrix product such as `S @ rates` without manually writing a loop over every species and reaction. `@` is matrix multiplication; `*` between arrays is element-by-element multiplication.

### Functions and methods

A function is a reusable block of code. A method is a function attached to an object, such as `network.rhs(...)` or `result.to_csv(...)`.

### Type hints and docstrings

Type hints communicate expected data types to readers and editors. They do not automatically validate all values at runtime. Docstrings explain the purpose of a function, its inputs, and its output.

### Exceptions

The project raises `ValueError`, `TypeError`, `KeyError`, or `IndexError` when an input is invalid. A clear exception is safer than silently computing with a misspelled species or an impossible negative initial concentration.

### Dataclasses

`@dataclass` generates standard object methods for data-focused classes such as `SimulationResult`, `ParameterSpec`, and reports. A frozen dataclass is used for small result/parameter specification records whose fields should not be reassigned after creation.

### Context managers

`with open(...)` (used by CSV writing) safely closes a file whether writing finishes normally or raises an error.

### Modules and packages

A Python module is a `.py` file. A package is a folder of related modules with an `__init__.py`. The package structure separates chemistry, integration, plotting, analysis, fitting, and validation so each module has a clear responsibility.

### Unit tests

A unit test checks one small behavior with a known expected result. `pytest` runs the test functions and reports failures. Analytical solutions are particularly useful because they provide an independent benchmark for the numerical output.

---

## 13. Every third-party library and its role

| Library | Role in KineticsLab | Why it is used |
|---|---|---|
| **NumPy** | Arrays, matrix operations, powers, norms, finite-difference calculations, and numerical checks. | Reaction networks are naturally vectors and matrices; NumPy makes these calculations concise and efficient. |
| **SciPy** | `scipy.integrate.solve_ivp`, `scipy.linalg.null_space`, `numpy`-compatible numerical linear algebra, and `scipy.optimize.least_squares`. | Provides adaptive ODE solvers, numerical linear algebra, and an independent fallback optimizer. |
| **Matplotlib** | Concentration-time curves, phase portraits, and flux plots. | Creates publication-style static figures and saves them to PNG files. |
| **lmfit** | Preferred named-parameter least-squares fitting, parameter bounds, and fit uncertainty estimates. | Rate constants can be handled as named, bounded parameters, which is clearer than managing a raw parameter vector. |
| **pytest** | Automated tests in the `tests/` directory. | Makes the validation steps repeatable and catches regressions when the code changes. |

The project intentionally does not require pandas. CSV export uses Python's built-in `csv` module. It also does not require a separate symbolic-algebra library: the main simulations and Jacobian calculations are numerical.

---

## 14. How to read the code in order

1. `kineticslab/reaction.py`: understand one reaction, parsing, and the separation of stoichiometry from orders.
2. `kineticslab/network.py`: see how all species are collected and how S and the forward/reverse rates are calculated.
3. `kineticslab/simulation.py`: follow the hand-off from the network derivative to `solve_ivp`, then examine the result object.
4. `kineticslab/plotting.py`: see how arrays from the result become figures.
5. `kineticslab/analysis.py`: study the steady-state check, finite-difference Jacobian, eigenvalues, and conservation laws.
6. `kineticslab/validation.py`: review independent chemical and numerical checks.
7. `kineticslab/fitting.py`: follow the optimization loop and learn how rate constants are recovered from data.
8. `examples/`: run the complete examples and compare source code with saved figures and CSVs.
9. `tests/`: see the expected behavior written as executable checks.

---

## 15. What would be required for a research-grade extension?

For a more advanced version, add an explicit unit system, a formula/charge parser, automatic elemental and charge balance checks, a sparse analytic Jacobian for large mechanisms, sensitivity analysis, profile-likelihood confidence intervals, multiple initial-condition fitting, parameter-correlation plots, import of experimental CSV files with replicate handling, model-selection workflows, and additional stiff/positivity-preserving solvers. Any experimental application should document reactor assumptions, temperature, solvent, pH, ionic strength, units, measurement uncertainty, and the provenance of each fitted parameter.

---

## References

1. SciPy Community. *scipy.integrate.solve_ivp*. SciPy documentation. https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html
2. lmfit Development Team. *Non-Linear Least-Squares Minimization and Curve-Fitting for Python*. https://lmfit.github.io/lmfit-py/
3. Field, R. J.; Körös, E.; Noyes, R. M. “Oscillations in Chemical Systems. II. Thorough Analysis of Temporal Oscillation in the Bromate-Cerium-Malonic Acid System.” *Journal of the American Chemical Society* 1972, 94(25), 8649-8664. DOI: 10.1021/ja00780a001.
4. Field, R. J.; Noyes, R. M. “Oscillations in Chemical Systems. IV. Limit Cycle Behavior in a Model of a Real Chemical Reaction.” *The Journal of Chemical Physics* 1974, 60(5), 1877-1884. DOI: 10.1063/1.1681288.
5. LeVeque, R. J. *AMath 586 course notebook: Oregonator*. University of Washington teaching material. https://rjleveque.github.io/amath586s2019/notebooks/html/Oregonator.html
6. Love Sundin. `kinetics_plots.py`, source header dated 2024-11-09; supplied as the starter file for this project. No license or repository URL was present in the supplied file.
