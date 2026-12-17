# State Heterogeneity

This repository contains code for studying state-specific treatment effects and bounds using difference-in-differences (DiD) methods. It is organized into two main folders: **00-simulations** and **01-analysis**.

---

## 00-simulations

The **00-simulations** folder holds simulation studies for individual treatment effect (ITE) bounds.

- **R/sim-funs.R** — Core functions: data simulation, ITE estimation (DiD and DiD-X), and bound calculations.
- **01-run-simulations.R** — Runs Monte Carlo simulations across parameter settings (e.g., number of units, `sdcoef`, bound criteria).
- **02-process-results.R** — Processes and aggregates simulation output.
- **03-process-plots.R** — Generates figures (e.g., estimands, simulation results by specification).
- **_output/** — Saved simulation results (e.g. `simulation-results-all.rds`).
- **_plots/** — Output figures.
- **tests/test-sim-funs.R** — Unit tests for the simulation functions.

---

## 01-analysis

The **01-analysis** folder contains the empirical analysis pipeline: data preparation, state-level DiD estimation, and bounds for state-specific effects.

- **R/data-proc-funs.R** — Data loading, state-year aggregation, and construction of analysis variables (treatment indicators, outcomes, lags).
- **R/bound-funs.R** — Helpers built on the `itebounds` package: descriptive and ATE tables, a wrapper running all bound specifications, plotting, and aggregation.
- **00-process-data.R** — Builds analysis datasets from raw inputs and writes processed (and optionally synthetic) data to `_data/`.
- **01-analyze-data.R** — Runs the main analysis: state tables, ATE-style estimates, ITE bounds, bound plots, and summary statistics.
- **_data/** — Processed and synthetic datasets (see note below).
- **tests/** — Unit tests for data processing and bound functions.

### Important: Simulated outcome data in 01-analysis

**The data in the 01-analysis folder include simulated (synthetic) outcomes.**  
In particular:

- **`_data/analysis-data-fake.RDS`** is built from the same structure as the real analysis data but with **synthetic outcome variables** (e.g. `hv_num_p100k` replaced with simulated values). It is intended for testing and reproducibility without using confidential or real outcome data.
- Scripts such as **01-analyze-data.R** can be run using this fake data for demonstration and code validation.
- Any results or figures produced using `analysis-data-fake.RDS` (or similar synthetic files in `_data/`) are **not** based on real outcomes and should not be interpreted as empirical findings.

Real outcome data, if used, would be produced by **00-process-data.R** from the original raw files and saved separately (e.g. `analysis-data.RDS`); such files are not included in this repository.

---

## Usage

- **Simulations:** From the repo root, run the scripts in `00-simulations/` in order (01 → 02 → 03), or source them from your working directory as in the scripts.
- **Analysis:** Ensure data are available in `01-analysis/_data/` (e.g. `analysis-data-fake.RDS` for the synthetic pipeline). Run `00-process-data.R` if (re)building data, then `01-analyze-data.R` for the main analysis.

Tests can be run from the respective `tests/` directories (e.g. with `testthat`).
