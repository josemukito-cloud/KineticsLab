# KineticsLab — AI Tool Usage Record

**Project:** KineticsLab — Chemical Reaction Kinetics Simulation and Analysis  
**AI tool used:** ChatGPT (OpenAI)  
**Main purposes:** Project planning, Python/code assistance, mathematical and scientific explanations, code walkthroughs, design review, validation discussion, and preparation of project documentation.  
**Record type:** Curated record of important exchanges from the actual KineticsLab conversation. Student prompts shown in quotation marks are short excerpts from the conversation where practical. The descriptions of ChatGPT's replies are summaries, not claimed verbatim transcripts.

---

## 1. Disclosure and purpose of AI assistance

ChatGPT was used during the development and documentation of KineticsLab. The assistance was not limited to proofreading. It included helping plan and assemble parts of the Python implementation, explaining mathematical and computational concepts, reviewing design choices, and preparing explanatory documents.

The student supplied the original project proposal and the starter `kinetics_plots.py` file, specified the intended project direction, asked follow-up questions, and requested explanations of the implementation. The project was then discussed module by module so that the student could understand how the chemical model, numerical solver, analysis routines, and parameter-fitting procedure work together.

The main goal of using ChatGPT was to support both implementation and understanding. AI-generated explanations or code were treated as material to inspect and verify, not as proof that a calculation or scientific interpretation was correct.

### AI tool and other software used

| Tool / software | Role in this project | Was it a generative AI tool? |
|---|---|---|
| ChatGPT (OpenAI) | Planning and implementation assistance, conceptual tutoring, code walkthroughs, design discussion, and documentation drafting | Yes |
| Python runtime / terminal | Executing project examples, compiling Python files, and running automated tests | No; used to execute and check code |
| pytest | Running the automated test suite | No; testing framework |
| NumPy, SciPy, Matplotlib, lmfit | Numerical arrays, ODE integration, optimization, and plots in the project | No; Python libraries, not AI assistants |

No use of another LLM such as Claude, Gemini, or a separate coding assistant is recorded in this project conversation.

## 2. Important conversation records

The entries below preserve the main student requests and summarize the corresponding guidance. They are ordered by the learning and development topics discussed. They are representative records, not a complete export of every message.

### Record 1 — Completing the proposed project and understanding the tools

**Student prompt (excerpt):**

> “finish the project of the proposal, add more if you feel neccesarry, explain every math concept, python and the library used very clearly”

**ChatGPT assistance:**

The proposal and supplied starter code were used as the basis for developing the KineticsLab package. The proposed extensions included replacing the fixed-step Euler simulation with `scipy.integrate.solve_ivp`, adding analysis and visualization functions, fitting rate constants to concentration-time data, and validating calculations against known cases. The assistance also included preparing a project report and supporting documentation.

**How the assistance relates to the project:**

This established the project's implementation direction and the connection between its main components: reaction definitions, reaction networks, numerical simulation, analysis, plotting, fitting, and validation.

**Review / verification:**

The implementation was not accepted solely because it was generated. Its behavior was checked with the project's automated tests and worked examples. The starter-code attribution and remaining license uncertainty are documented in `THIRD_PARTY_NOTICES.md`.

### Record 2 — Understanding Python imports and language features

**Student prompt (excerpt):**

> “explain what each does”

The code under discussion included `from __future__ import annotations`, `dataclass`, `re`, and `Mapping`.

**ChatGPT assistance:**

The explanation covered postponed type-annotation evaluation, dataclasses, regular expressions, and mapping type hints. It connected these Python features to storing reaction data and recognizing reaction terms in strings.

**How the assistance relates to the project:**

It helped explain why `reaction.py` uses a dataclass for reaction records, regular expressions for reaction-string parsing, and mapping annotations for species-to-coefficient and species-to-order data.

**Review / verification:**

The explanation was compared with the actual `Reaction` definition and parser implementation. The discussion also clarified that type hints describe expected types but do not, by themselves, perform runtime validation.

### Record 3 — Walking through the `Reaction` class and parser

**Student prompt (excerpt):**

> “break down for me what is happening here”

The student supplied the `Reaction` class, regular-expression patterns, validation helpers, `_parse_side()`, and `parse_reaction()`.

**ChatGPT assistance:**

The walkthrough followed an input such as `2 A + B <-> C` through the parser. It explained how the arrow separates the two sides, how each side is split into terms, how coefficients and species names are extracted, how repeated species are combined, and how `__post_init__()` cleans and validates the resulting object. It also explained the difference between stoichiometric coefficients and kinetic orders.

**How the assistance relates to the project:**

This supports understanding of `kineticslab/reaction.py`, including `_NUMBER`, `_TERM_RE`, `_ARROW_RE`, `_clean_stoichiometry()`, `_clean_orders()`, `_format_side()`, `_parse_side()`, and `parse_reaction()`.

**Review / verification:**

The parser is tested with reaction-string and reversible-arrow cases in `tests/test_core.py`. The walkthrough also identified limitations visible in the implementation: it is a symbolic-name parser rather than a complete chemical-formula parser, and the arrow symbol itself does not set a nonzero reverse rate constant. The `Reaction` display method infers the displayed arrow from whether the reverse rate is positive, rather than preserving the exact arrow originally typed.

### Record 4 — Understanding the project's overall purpose

**Student prompt (excerpt):**

> “actually just help my understand the gist of this project okay, walk me through”

**ChatGPT assistance:**

KineticsLab was explained as a program that accepts a user-defined reaction network, converts it into a system of differential equations, simulates concentration changes, analyzes system behavior, and estimates parameters from experimental measurements. The explanation distinguished simulation of a proposed reaction model from automatic discovery or proof of a reaction mechanism.

**How the assistance relates to the project:**

It provided the overall workflow connecting `reaction.py`, `network.py`, `simulation.py`, `analysis.py`, `plotting.py`, `fitting.py`, and `validation.py`.

**Review / verification:**

The described workflow was checked against the package's actual public functions and module responsibilities, as summarized in `README.md`.

### Record 5 — Understanding `solve_ivp` and `lmfit`

**Student prompt (excerpt):**

> “ok let me understand the solve_ivp and lmfit, i already get enough chemistry knowledge”

**ChatGPT assistance:**

The explanation focused on the computational concepts rather than repeating chemistry fundamentals. It covered initial-value problems, derivative functions, initial conditions, numerical integration, adaptive step sizes, solver tolerances, `t_eval`, residuals, and least-squares optimization. A small first-order decay example showed how a function returns concentration derivatives to `solve_ivp`.

**How the assistance relates to the project:**

This explains the implementation in `simulation.py`: `simulate()` passes `ReactionNetwork.rhs` to `solve_ivp`, supplies the initial dynamic state and time span, and stores the returned numerical trajectory in a `SimulationResult` object.

**Review / verification:**

The explanation was compared with the actual `simulate()` call and the SciPy solver interface. The documentation explicitly distinguishes requested output times (`t_eval`) from the solver's internally selected adaptive integration steps. The numerical examples were checked through analytical first-order comparison and automated tests.

### Record 6 — Comparing `lmfit` with ordinary regression

**Student prompt (excerpt):**

> “does lmfit just some normal regression?”

**ChatGPT assistance:**

The response clarified that the fitting task is nonlinear least-squares parameter estimation, not necessarily straight-line regression. In KineticsLab, the optimizer proposes rate constants; the reaction network is simulated with those values; predicted concentrations are compared with measured concentrations; and the optimizer adjusts the parameters to reduce the residuals.

**How the assistance relates to the project:**

This explains the interaction between `fit_rate_constants()` in `fitting.py`, `ReactionNetwork.copy_with_rates()`, and `simulate()` in `simulation.py`.

**Review / verification:**

The residual calculation and optimizer calls were inspected in `fitting.py`. The synthetic-data recovery test in `tests/test_fitting.py` checks whether the fitting procedure can recover a known rate constant within a specified tolerance.

### Record 7 — Understanding the complete project architecture

**Student prompt (excerpt):**

> “explane the whole of kinetic lab, analysis.py,fitting... etc.”

**ChatGPT assistance:**

The module-by-module explanation covered reaction definitions, network construction, numerical simulation, result storage, plotting, steady-state analysis, numerical Jacobians, stability analysis, conservation laws, fitting, validation, examples, and the compatibility wrapper for the original starter interface.

**How the assistance relates to the project:**

This helped connect the mathematical responsibilities of the modules:

- `network.py` constructs the stoichiometric matrix and evaluates the reaction-network right-hand side.
- `simulation.py` numerically integrates that right-hand side.
- `analysis.py` examines steady-state behavior, Jacobians, eigenvalues, and stoichiometric conservation laws.
- `fitting.py` repeatedly simulates trial parameter sets and minimizes residuals.
- `plotting.py` visualizes the simulation results.
- `validation.py` checks selected numerical and chemical properties.

**Review / verification:**

The descriptions were checked against the function definitions and test files. The explanation also distinguished what the code actually tests from broader claims that would require more experimental evidence.

### Record 8 — Improving the README's mathematical rendering

**Student prompt (excerpt):**

> “not that, i mean it is unreadable in the readme file”

This followed a discussion about the stoichiometric-matrix equation. The issue was how the mathematics rendered in the Markdown README, not the scientific wording of the paragraph.

**ChatGPT assistance:**

The Markdown equation delimiters were revised to GitHub-compatible math formatting: `$...$` for inline mathematics and `$$...$$` for display equations. The change was applied throughout the README, not only to the stoichiometric-matrix example.

**How the assistance relates to the project:**

This improved the readability of the theory sections and their equations in the GitHub-facing `README.md`.

**Review / verification:**

The Markdown source was checked for the revised delimiters. Final visual rendering should still be checked on the actual GitHub repository after upload, because rendering depends on the hosting platform and viewer.

### Record 9 — Preparing development and AI-use documentation

**Student prompt (excerpt):**

> “make [the] DEVELOPMENT.md”

and later the student supplied the AI-usage rubric and requested the corresponding record.

**ChatGPT assistance:**

ChatGPT helped organize the development history, explain the reference starter program and project additions, and prepare this AI-use disclosure. This document records the main dialogue topics, the kinds of assistance provided, and how the resulting work was checked.

**How the assistance relates to the project:**

The assistance produced supporting project documentation, including `DEVELOPMENT.md` and `AI_USAGE.md`.

**Review / verification:**

The documentation was compared with the source tree, starter-file header, recorded validation summary, and actual test suite. The AI-use record deliberately labels assistant-response descriptions as summaries rather than verbatim transcripts.

## 3. Where AI assistance was applied

The following table distinguishes the project areas that received AI assistance from the checks used to review them.

| Project area | AI assistance provided | How the result was reviewed |
|---|---|---|
| Project planning | Helped turn the proposal's goals into a package structure and development sequence | Compared the plan with the proposal and the implemented files |
| `reaction.py` | Helped explain and develop the reaction data model, parser, and input validation concepts | Inspected parser behavior; ran parser and invalid-input tests |
| `network.py` | Explained how reaction dictionaries become a species list, stoichiometric matrix, mass-action rates, and the ODE right-hand side | Inspected the matrix construction and `rhs()` implementation; tested the Oregonator equations and fixed-species cases |
| `simulation.py` | Explained the `solve_ivp` interface, initial state, tolerances, time span, output times, and result object | Compared numerical output with analytical solutions and ran simulation tests |
| `plotting.py` | Explained how concentration, phase-space, and reaction-flux data are visualized | Executed worked examples and inspected generated result files |
| `analysis.py` | Explained steady-state checks, finite-difference Jacobians, eigenvalues, null spaces, and conservation drift | Ran the analysis tests and checked known first-order/reversible cases |
| `fitting.py` | Explained residual construction, parameter bounds, least-squares fitting, and the repeated simulation/optimization loop | Ran the synthetic parameter-recovery test with the available SciPy backend; see the backend limitation below |
| `validation.py` and tests | Helped explain the purpose of analytical comparisons, conservation checks, elemental-balance checks, and automated tests | Ran the automated test suite and reviewed the validation summary |
| Documentation | Helped draft and revise explanatory material and GitHub-compatible mathematical notation | Checked the Markdown source, module names, equations, results, and stated limitations |

## 4. Technical design issue discussed: `ReactionNetwork` and `solve_ivp`

One important design point discussed during the walkthrough was the difference between the full reaction-network concentration vector and the state vector integrated by `solve_ivp`.

`solve_ivp` integrates a numerical state vector and expects the derivative function to return a vector of the same dimension. KineticsLab can also contain fixed-concentration species. These species must be present when evaluating rate laws, but they must not be treated as dynamic variables whose concentrations are integrated.

The implementation addresses this by:

1. Storing the dynamic species separately from fixed-concentration species.
2. Building the solver's initial state from dynamic species only.
3. Reconstructing the full concentration vector in `ReactionNetwork.full_concentrations()` by combining the dynamic state with the fixed values.
4. Calculating forward and reverse rates using the full concentration vector.
5. Multiplying the stoichiometric matrix by the net reaction-rate vector.
6. Returning only the derivatives corresponding to dynamic species from `ReactionNetwork.rhs()`.

This is a design explanation based on the implemented code and tests. It is not a claim that a particular unrecorded exception or traceback occurred.

A related numerical point discussed was that `t_eval` specifies the times at which the solution is reported; it does not force the adaptive solver to take its internal steps at those same intervals. Error control is instead affected by solver settings such as `rtol` and `atol`, and the internal step size can also be limited with `max_step`.

## 5. How AI-assisted work was checked

AI explanations and implementation assistance were reviewed using the code, known mathematical results, examples, and automated tests. The latest recorded test run from the project root used:

```bash
python -m pytest -q
```

Observed result:

```text
15 passed
```

The project validation record also reports the following checks for the tested examples:

| Check | Recorded result | What it verifies |
|---|---:|---|
| First-order analytical comparison | Maximum absolute concentration error: `8.886312130584884e-09 M` | The numerical solution agrees closely with the known exponential-decay solution for this test case |
| Closed 1:1 `A -> B` conservation | Maximum drift in `[A] + [B]`: `4.440892098500626e-16 M` | The tested trajectory preserves the expected total concentration to floating-point precision |
| Reversible `A <-> B` | Numerical endpoint agrees with analytical equilibrium to approximately `1.2e-08 M` | The reversible simulation approaches the expected equilibrium for the tested parameters |
| Synthetic parameter recovery | True `k = 0.42000 s^-1`; fitted `k = 0.421559293 s^-1` | The tested fitting procedure recovers a known rate constant from noisy synthetic data |
| Oregonator equation comparison | Network derivative agrees with the defining dimensionless ODE right-hand sides to floating-point tolerance at the tested state | The encoded reaction channels reproduce the specified ODE model at that test state |
| Python compilation | Completed successfully | The checked Python files compile |

These are results for the test cases and parameter sets listed in `results/VALIDATION_SUMMARY.md`. They do not establish that every possible reaction network, parameter set, unit system, or experimental dataset will behave correctly.

### Important fitting-backend limitation

The fitting implementation supports `lmfit` and a fallback using `scipy.optimize.least_squares`. In the recorded execution environment, `lmfit` was not installed and the package index was unavailable. Therefore, the parameter-recovery test was verified using the SciPy least-squares fallback. The `lmfit` code path is included in the implementation and `lmfit` is listed in `requirements.txt`, but that backend must still be run in an environment where `lmfit` is installed before claiming that it has been independently tested.

## 6. What AI assistance does not establish

Using ChatGPT does not establish that a scientific model is correct. In particular:

- A successful simulation only shows that the supplied equations were numerically integrated; it does not prove that the proposed reaction mechanism is chemically correct.
- A good parameter fit does not prove that the parameters are unique or that the mechanism is identifiable from the available measurements.
- A numerical steady-state indicator is not automatically proof of thermodynamic equilibrium.
- A passing test suite covers the test cases that were written; it is not proof that all possible inputs have been tested.
- The parser accepts a defined symbolic syntax; it is not a complete chemical-formula parser and does not independently establish elemental balance.
- Numerical integration does not impose an absolute non-negativity constraint on every returned concentration.

These limitations are retained in the README and project documentation so the program's capabilities are not overstated.

## 7. Student review and responsibility

ChatGPT was used as a development and learning assistant. The student is responsible for reviewing the submitted implementation, understanding the functions, and being able to explain the mathematical and computational methods used.

In particular, the student should be prepared to explain:

1. How `Reaction` stores stoichiometric coefficients and kinetic orders separately.
2. How `ReactionNetwork` builds the stoichiometric matrix and calculates reaction rates.
3. Why `ReactionNetwork.rhs()` returns concentration derivatives rather than concentrations.
4. How `solve_ivp` integrates the ODE system and what its tolerances and output times mean.
5. How `analysis.py` uses derivatives, Jacobians, eigenvalues, and null spaces.
6. How `fitting.py` uses repeated simulations and residuals to estimate rate constants.
7. What the validation tests establish, and what they do not establish.

This record is provided to disclose AI assistance accurately and to show how AI-assisted explanations and implementation decisions were reviewed. It should be updated if additional AI tools or materially different AI assistance are used after this record is prepared.

## 8. References relevant to AI-assisted work

- OpenAI, ChatGPT — used for the conversations summarized in this document.
- Love Sundin, `kinetics_plots.py` (source file supplied for this project; source header dated 2024-11-09). The supplied file identifies its author and date but does not itself provide a license or repository URL. See `THIRD_PARTY_NOTICES.md` for the attribution and licensing note.
- SciPy documentation: <https://docs.scipy.org/doc/scipy/>
- lmfit documentation: <https://lmfit.github.io/lmfit-py/>
- NumPy documentation: <https://numpy.org/doc/>
- Matplotlib documentation: <https://matplotlib.org/stable/>
- pytest documentation: <https://docs.pytest.org/>
