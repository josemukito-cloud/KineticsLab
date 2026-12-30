"""Demonstrate fitting reaction rate constants to experimental data with KineticsLab.

Place this file and ``researcher_example_data.csv`` in the project's ``examples/``
folder, then run from the KineticsLab project root:

    python examples/06_fit_research_data.py

The bundled CSV is synthetic teaching data, not real laboratory data. It was
created for the proposed sequential mechanism A --k1--> B --k2--> C.
"""
from __future__ import annotations

import csv
from pathlib import Path
import sys

import matplotlib.pyplot as plt
import numpy as np

from kineticslab import (
    ParameterSpec,
    Reaction,
    ReactionNetwork,
    fit_rate_constants,
    simulate,
)


# -----------------------------------------------------------------------------
# File locations
# -----------------------------------------------------------------------------
SCRIPT_DIR = Path(__file__).resolve().parent
DATA_FILE = SCRIPT_DIR / "researcher_example_data.csv"

# Find the KineticsLab project root by locating pyproject.toml above this file.
PROJECT_ROOT = next(
    (parent for parent in SCRIPT_DIR.parents if (parent / "pyproject.toml").is_file()),
    None,
)
if PROJECT_ROOT is None and (SCRIPT_DIR / "pyproject.toml").is_file():
    PROJECT_ROOT = SCRIPT_DIR
if PROJECT_ROOT is None:
    raise FileNotFoundError(
        "Could not find the KineticsLab project root (pyproject.toml). "
        "Place this script and its CSV file in the project's examples/ folder."
    )

RESULTS_DIR = PROJECT_ROOT / "results"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)


# -----------------------------------------------------------------------------
# 1. Read the experimental measurements from CSV
# -----------------------------------------------------------------------------
def read_measurements(path: Path):
    """Read time, observed concentrations, and 1-sigma uncertainties."""
    required_columns = {
        "time_s", "A_obs_M", "B_obs_M", "sigma_A_M", "sigma_B_M"
    }

    if not path.is_file():
        raise FileNotFoundError(
            f"Cannot find {path.name}. Put it in the same folder as this script."
        )

    with path.open("r", newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        missing = required_columns - set(reader.fieldnames or [])
        if missing:
            raise ValueError(
                "CSV is missing required columns: " + ", ".join(sorted(missing))
            )
        rows = list(reader)

    if len(rows) < 3:
        raise ValueError("Please provide at least three measurement time points.")

    def read_column(column_name: str) -> np.ndarray:
        try:
            values = np.asarray([float(row[column_name]) for row in rows], dtype=float)
        except (TypeError, ValueError) as exc:
            raise ValueError(f"Column {column_name!r} contains a non-numeric value.") from exc
        if not np.all(np.isfinite(values)):
            raise ValueError(f"Column {column_name!r} contains NaN or infinity.")
        return values

    times = read_column("time_s")
    if np.any(np.diff(times) <= 0):
        raise ValueError("time_s must be strictly increasing with no duplicate times.")

    observations = {
        "A": read_column("A_obs_M"),
        "B": read_column("B_obs_M"),
    }
    sigma = {
        "A": read_column("sigma_A_M"),
        "B": read_column("sigma_B_M"),
    }

    for species, uncertainty in sigma.items():
        if np.any(uncertainty <= 0):
            raise ValueError(f"All sigma values for {species} must be positive.")

    for species, values in observations.items():
        if np.any(values < 0):
            raise ValueError(f"Measured concentrations for {species} cannot be negative.")

    return times, observations, sigma


# -----------------------------------------------------------------------------
# 2. Build the proposed reaction model and fit the unknown rate constants
# -----------------------------------------------------------------------------
def main() -> None:
    times, observations, sigma = read_measurements(DATA_FILE)

    # Proposed sequential mechanism: A --k1--> B --k2--> C.
    # The rate constants below are starting guesses, NOT known answers.
    network = ReactionNetwork([
        Reaction(
            reactant_dict={"A": 1},
            product_dict={"B": 1},
            forward_rate=0.25,
            name="A to B",
        ),
        Reaction(
            reactant_dict={"B": 1},
            product_dict={"C": 1},
            forward_rate=0.10,
            name="B to C",
        ),
    ])

    # These are concentrations at the first measurement time (here t = 0 s).
    initial_concentrations = {
        "A": 1.20,
        "B": 0.0,
        "C": 0.0,
    }

    # Estimate the two forward rate constants. Reaction indices start at zero:
    # r0 is A -> B; r1 is B -> C.
    parameter_specs = {
        "r0.k_forward": ParameterSpec(
            value=0.25, minimum=1e-6, maximum=2.0
        ),
        "r1.k_forward": ParameterSpec(
            value=0.10, minimum=1e-6, maximum=2.0
        ),
    }

    fit = fit_rate_constants(
        network=network,
        times=times,
        observations=observations,
        parameter_specs=parameter_specs,
        initial_concentrations=initial_concentrations,
        sigma=sigma,
        backend="auto",  # Prefer lmfit; use SciPy least_squares if lmfit is absent.
        method="RK45",
        rtol=1e-7,
        atol=1e-10,
        max_nfev=2000,
    )

    if not fit.success:
        raise RuntimeError(f"Fitting did not converge: {fit.message}")

    # -------------------------------------------------------------------------
    # 3. Simulate again using the fitted rate constants
    # -------------------------------------------------------------------------
    fitted_network = network.copy_with_rates(fit.parameters)
    fitted_simulation = simulate(
        fitted_network,
        initial_concentrations,
        (float(times[0]), float(times[-1])),
        t_eval=times,
        method="RK45",
        rtol=1e-7,
        atol=1e-10,
    )

    predictions = {
        "A": fitted_simulation.concentration("A"),
        "B": fitted_simulation.concentration("B"),
    }

    # -------------------------------------------------------------------------
    # 4. Print the fitted parameters and diagnostics
    # -------------------------------------------------------------------------
    print("\n=== KineticsLab: experimental-data fitting demo ===")
    print(f"CSV file: {DATA_FILE}")
    print("Proposed mechanism: A --k1--> B --k2--> C")
    print(f"Measurement time points: {len(times)}")
    print(f"Number of concentration observations: {fit.n_observations}")
    print(f"Optimizer backend: {fit.backend}")
    print(f"Fit successful: {fit.success}")

    print("\nEstimated rate constants:")
    for parameter_name in parameter_specs:
        estimate = fit.parameters[parameter_name]
        uncertainty = fit.standard_errors[parameter_name]
        uncertainty_text = "not available" if uncertainty is None else f"{uncertainty:.6g}"
        print(f"  {parameter_name} = {estimate:.6f} +/- {uncertainty_text} s^-1")

    print("\nFit diagnostics:")
    print(f"  Pooled R-squared:      {fit.r_squared:.6f}")
    print(f"  RMSE:                  {fit.rmse:.6g} M")
    print(f"  Weighted chi-square:  {fit.chi_square:.6g}")
    print(f"  Reduced chi-square:   {fit.reduced_chi_square:.6g}")
    print(f"  AIC:                   {fit.aic:.6g}")
    print(f"  BIC:                   {fit.bic:.6g}")
    print(f"  Optimizer message:     {fit.message}")

    # -------------------------------------------------------------------------
    # 5. Save observed values, fitted values, and residuals to a CSV file
    # -------------------------------------------------------------------------
    predictions_file = RESULTS_DIR / "06_research_fit_predictions.csv"
    with predictions_file.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle)
        writer.writerow([
            "time_s",
            "A_observed_M", "A_fitted_M", "A_residual_M",
            "B_observed_M", "B_fitted_M", "B_residual_M",
        ])
        for index, time in enumerate(times):
            writer.writerow([
                time,
                observations["A"][index], predictions["A"][index],
                observations["A"][index] - predictions["A"][index],
                observations["B"][index], predictions["B"][index],
                observations["B"][index] - predictions["B"][index],
            ])

    # -------------------------------------------------------------------------
    # 6. Plot measured data, fitted curves, and residuals
    # -------------------------------------------------------------------------
    fig, axes = plt.subplots(
        2, 1, figsize=(8.5, 7.0), sharex=True, constrained_layout=True
    )

    for species, color in [("A", "tab:blue"), ("B", "tab:orange")]:
        axes[0].errorbar(
            times,
            observations[species],
            yerr=sigma[species],
            fmt="o",
            markersize=4,
            capsize=2,
            alpha=0.8,
            color=color,
            label=f"Measured {species} (±1σ)",
        )
        axes[0].plot(
            times,
            predictions[species],
            color=color,
            linewidth=2,
            label=f"Fitted model {species}",
        )

        residuals = observations[species] - predictions[species]
        axes[1].scatter(
            times, residuals, color=color, s=24, label=f"{species} residuals"
        )

    axes[0].set_ylabel("Concentration (mol L$^{-1}$)")
    axes[0].set_title("Sequential reaction A → B → C: experimental data and fitted model")
    axes[0].legend(frameon=False, ncol=2)
    axes[0].grid(alpha=0.25)

    axes[1].axhline(0.0, color="black", linewidth=1, alpha=0.65)
    axes[1].set_xlabel("Time (s)")
    axes[1].set_ylabel("Observed − fitted (M)")
    axes[1].legend(frameon=False)
    axes[1].grid(alpha=0.25)

    plot_file = RESULTS_DIR / "06_research_fit_diagnostics.png"
    fig.savefig(plot_file, dpi=180)
    plt.close(fig)

    # -------------------------------------------------------------------------
    # 7. Save a plain-text fitting report
    # -------------------------------------------------------------------------
    report_file = RESULTS_DIR / "06_research_fit_report.txt"
    report_file.write_text(
        "KineticsLab experimental-data fitting report\n"
        "=============================================\n"
        f"Input CSV: {DATA_FILE.name}\n"
        "Proposed mechanism: A --k1--> B --k2--> C\n"
        f"Optimizer backend: {fit.backend}\n"
        f"Fit successful: {fit.success}\n"
        f"Optimizer message: {fit.message}\n\n"
        f"k1 (r0.k_forward): {fit.parameters['r0.k_forward']:.10g} s^-1\n"
        f"k2 (r1.k_forward): {fit.parameters['r1.k_forward']:.10g} s^-1\n"
        f"SE(k1): {fit.standard_errors['r0.k_forward']}\n"
        f"SE(k2): {fit.standard_errors['r1.k_forward']}\n"
        f"Pooled R-squared: {fit.r_squared:.10g}\n"
        f"RMSE: {fit.rmse:.10g} M\n"
        f"Weighted chi-square: {fit.chi_square:.10g}\n"
        f"Reduced chi-square: {fit.reduced_chi_square:.10g}\n"
        f"AIC: {fit.aic:.10g}\n"
        f"BIC: {fit.bic:.10g}\n"
        f"Scalar observations: {fit.n_observations}\n"
        f"Fitted parameters: {fit.n_parameters}\n\n"
        "IMPORTANT: The bundled CSV is synthetic teaching data, not real laboratory data.\n",
        encoding="utf-8",
    )

    print("\nFiles saved:")
    print(f"  Plot:        {plot_file}")
    print(f"  Predictions: {predictions_file}")
    print(f"  Fit report:  {report_file}")
    print("\nNote: The bundled CSV is synthetic demonstration data, not real laboratory data.")
    print("Check the proposed mechanism, units, initial concentrations, and uncertainties before fitting real experiments.")


if __name__ == "__main__":
    try:
        main()
    except (FileNotFoundError, ValueError, KeyError, RuntimeError) as error:
        print(f"\nERROR: {error}", file=sys.stderr)
        raise SystemExit(1) from error