# Validation record

Environment used for the local run: Python 3.11 with NumPy, SciPy, Matplotlib, and pytest installed. `lmfit` was not installed and the package index was unreachable during this run, so the tested fitting backend was `scipy.optimize.least_squares`. The optional `lmfit` backend is included in the implementation and in `requirements.txt`, but must be exercised after installation on the target computer.

Commands run from the project root:

```bash
MPLBACKEND=Agg PYTHONPATH=. pytest -q
python -m compileall -q kineticslab kinetics_plots.py examples tests
python examples/01_first_order.py
python examples/02_reversible.py
python examples/03_lotka_volterra.py
python examples/04_oregonator.py
python examples/05_parameter_fit.py
```

Observed checks:

- Automated test suite: **15 passed**.
- First-order analytical comparison: maximum absolute concentration error `8.886312130584884e-09 M`.
- Closed 1:1 A -> B conservation: maximum drift in A + B `4.440892098500626e-16 M`.
- Reversible A <-> B equilibrium: numerical endpoint agrees with the analytical equilibrium to approximately `1.2e-08 M`.
- Noisy synthetic parameter recovery: true `k = 0.42000 s^-1`; fitted `k = 0.421559293 s^-1`; local estimated standard error `0.00159003 s^-1`; `R^2 = 0.9992868`.
- Oregonator reaction-channel construction: the network derivative matches the three defining dimensionless ODE right-hand sides at the tested state to floating-point tolerance.
- Python bytecode compilation: completed successfully.

The numerical tolerances, test outcomes, and generated results are evidence for the specific models and parameter sets tested. They do not prove that every possible mechanism, parameter set, unit convention, or experimental dataset will be modeled correctly. See the report and `docs/MATHEMATICS_AND_PYTHON_GUIDE.md` for scientific limitations.
