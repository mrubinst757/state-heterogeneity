# 01-analysis

Empirical analysis pipeline for the application in *Beyond the CATE: Bounding State-Specific Effects for State Policy Analyses*: effect of the ACA Medicaid expansion on high-volume buprenorphine prescribing, with bounds on state-specific effects.

Bounds are computed with the [`itebounds`](https://github.com/mrubinst757/itebounds) package (version with the `weights` argument, >= 0.2.0). Other requirements: `dplyr`, `tidyr`, `purrr`, `ggplot2`, `ggnewscale`, `fixest`, `kableExtra`, `testthat`.

## Contents

- **00-process-data.R** — Builds the analysis datasets from raw inputs and writes them to `_data/`.
- **01-analyze-data.R** — Main analysis: state/treatment table, conventional ATE/CATE estimates, state-specific bounds for all specifications (first differences or TWFE; max or max-change error summary; four PDMP subsets; unweighted or population-weighted comparison averages), figures, tipping points, and the cross-specification summary table.
- **R/data-proc-funs.R** — Data loading, state-year aggregation, and construction of analysis variables.
- **R/bound-funs.R** — Helpers built on `itebounds`: descriptive table, TWFE ATE/CATE table, `run_all_bounds()` wrapper, bound plots, and `aggregate_statistics()`.
- **tests/** — Unit tests (`testthat`) for the data-processing and helper functions.
- **_data/** — Processed data (not version controlled except as noted below).
- **_plots/** — Output figures.

## Important: simulated outcome data

The data in this folder use **synthetic outcomes**. `_data/analysis-data-fake.RDS` has the structure of the real analysis data, but the outcome (`hv_num_p100k`) is simulated. Results from it are for testing and reproducibility only and are **not** empirical findings. The real IQVIA data are confidential and are not included; `00-process-data.R` would build them from the raw files.

## Usage

Run scripts from the **repository root**:

```r
source("01-analysis/01-analyze-data.R")
```

Figures are written to `01-analysis/_plots/`. To run the tests:

```r
testthat::with_reporter("summary", source("01-analysis/tests/test-bound-funs.R"))
testthat::with_reporter("summary", source("01-analysis/tests/test-data-proc-funs.R"))
```
