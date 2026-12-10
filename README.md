# Codes_DCCA_ARFIMA

Reproducible R code, datasets, simulation outputs, summary tables, and figures for the paper:

> Prass, T. S., & Pumi, G. (2026). *DFA and DCCA beyond short memory: asymptotics and bootstrap inference for bivariate trend-stationary processes*.

> **Status:** All simulation scripts, pre-computed Monte Carlo outputs, summary tables, and figures for Studies 1 and 2 and the financial empirical application have been reviewed and organized. All scripts are compatible with `DCCA >= 1.0.0`.

Run the scripts from the repository root.

---

## Scripts

Scripts used to validate the asymptotic theory for bivariate $`\text{ARFIMA}(p_k, d_k, q_k)`$ processes with mixed memory parameters, evaluate the finite-sample performance of the log-log regression point estimators $`(\hat{d}_1, \hat{d}_2, \hat{S}^\epsilon_{11}, \hat{S}^\epsilon_{22}, \hat{S}^\epsilon_{12})`$ and parametric bootstrap inference, and run the financial empirical application.

| File | Description |
|---|---|
| `00 - config_simulation.R` | Shared simulation configuration for Studies 1 and 2 (`sim_ms`, DGP parameters, `sim1_grid_dir`, `sim2_grid_dir`, and `sim_paths()`). Not meant to be run on its own. |
| `00 - utils_parallel.R` | Cross-platform parallel map helper (`parallel_map()`), using `mclapply` on Unix/macOS and PSOCK clusters (`parLapply`) on Windows. Not meant to be run on its own. |
| `01a - Study 1 - Simulation.R` | **Study 1 simulation and re-estimation stage.** Part 1 simulates $`1{,}000`$ replications ($`n = 2{,}000`$, truncation $`T = 50{,}000`$, $`m \in \{10, 30, \dots, 290\}`$) for Scenario SC1 ($`\text{ARFIMA}(\mathbf{0}, \mathbf{d}, \mathbf{0})`$ across all pairs $`d_1 \le d_2 \in \{-0.45, -0.25, 0, 0.25, 0.45\}`$ and $`\rho \in \{-0.5, 0, 0.8\}`$) and Scenario SC2 ($`\text{ARFIMA}(1, d_k, 1)`$ with $`d = (0.45, -0.25)`$, $`\phi_k(z) = 1 + 0.4z`$, $`\theta_k(z) = 1 + 0.2z`$, $`\rho = 0.8`$), saving `results/result0d0.csv`, `results/result1d1.csv`, and `results/timing_theory.csv`. Part 2 re-estimates $`(\hat{d}_1, \hat{d}_2, \hat{S}^\epsilon_{11}, \hat{S}^\epsilon_{22}, \hat{S}^\epsilon_{12})`$ from the saved curves and writes `results/study1_full_estimates.csv`. |
| `01b - Study 1 - Tables.R` | Reads `results/study1_full_estimates.csv` and produces: (1) `tables/table_bias_dS_summary.csv` (Table 1 in the paper: pooled mean bias and SD of $`\hat{d}`$ and $`\hat{S}^\epsilon`$ by true $`d`$ and scenario); and (2) `tables/table_percentile_coverage_cells.{csv,tex}` (disaggregated cell-by-cell $`95\%`$ percentile coverage reference table). |
| `01c - Study 1 - Theoretical fixed-grid bias.R` | Computes the exact theoretical fixed-grid bias of $`\hat{d}`$ and $`\hat{S}^\epsilon`$ via `DCCA::F2dfaE()` (no simulation run) for Scenarios SC1 and SC2, writing `tables/table_bias_dS_theoretical.csv`. |
| `01d - Study 1 - Figures.R` | Reads `results/result0d0.csv`, `results/result1d1.csv`, and `results/study1_full_estimates.csv` and produces: `figures/dfa1.pdf` (Figure 1), `figures/rho08DCCA.pdf` (Figure 2), `figures/SC2.pdf` (Figure 3), `figures/study1_bias_d.pdf` and `figures/study1_bias_S.pdf` (Figure 4), `figures/study1_bias_S12.pdf` (Figure 5), `figures/study1_coverage_heatmap.pdf` (Figure 6), and `figures/rho-05DCCA.pdf` & `figures/rho0DCCA.pdf` (Appendix Figure B.8). |
| `02a - Study 2 - Bootstrap simulation.R` | **Study 2 parametric bootstrap simulation stage.** Runs $`R = 200`$ Monte Carlo replications with $`B = 200`$ bootstrap draws ($`T = 50{,}000`$, $`m \in \{10, 30, \dots, 290\}`$) across $`n \in \{500, 1000, 2000, 5000\}`$ for Scenario SC2 ($`d = (0.45, -0.25)`$, $`\rho = 0.8`$) and the null Scenario $`\text{SC2}_0`$ ($`d = (0.45, 0)`$, $`\rho = 0`$). Supports block-level checkpointing/resuming. Saves per-block `.rds` files, `_config.rds`, and `_timing_runs.csv` in `results/boot_SC2/`. |
| `02b - Study 2 - Bootstrap tables.R` | Reads `results/boot_SC2/*.rds` and generates all Study 2 summary tables in `tables/`: `table_boot_params.{csv,tex}` (Table 2: parameter bias, RMSE, coverage, and width), `table_boot_rho.tex` and `table_boot_Fdcca.tex` (Table 3: curve-level coverage by $`m`$ and $`n`$), `table_boot_tests.{csv,tex}` (Table 4: empirical size and power of $`H_0: d_k = 0`$ and $`H_0: S^\epsilon_{12} = 0`$), `table_boot_time.{csv,tex}` (Table 5: computational cost), `table_boot_curves.csv`, and `table_coverage_params_SC2.{csv,tex}`. |
| `02c - Study 2 - Bootstrap figures.R` | Reads `tables/table_boot_curves.csv` and `tables/table_boot_params.csv` and produces `figures/boot_coverage_SC2.pdf` (Figure 7 in the paper: empirical coverage of the $`95\%`$ bootstrap intervals for $`F^2_{1,\text{DFA}}(m)`$, $`F^2_{2,\text{DFA}}(m)`$, $`F_{\text{DCCA}}(m)`$, and $`\rho_{\text{DCCA}}(m)`$) and `figures/boot_coverage_params_SC2.pdf`. |
| `03a - Application - Functions.R` | Shared application configuration (`app_files`, `app_ms`, `app_grid_dir`, `app_paths()`, `load_app_results()`) and helper functions (`load_data()`, `curve_plot()`, `plot_marginal_panel()`, `plot_pair_matrix()`). Not meant to be run on its own. |
| `03b - Application - Exploratory Analysis.R` | Exploratory analysis for Section 6.1 and justification of $`\nu = 0`$ (Section 6.2): writes `results/application_data_facts.txt`, descriptive statistics and Phillips–Perron unit-root test tables (`tables/application_descriptive*.{csv,tex}`, `tables/application_pp_test.{csv,tex}`), and produces `figures/application_series.pdf` and `figures/application_scatter.pdf`. |
| `03c - Application - Analysis.R` | Joint estimation and two-stage parametric bootstrap inference (`DCCA::estimate()`, `DCCA::bootstrap()`, `update()`) for the 5 financial series (`BTC`, `BVSP`, `DJI`, `GSPC`, `IXIC`, 10 pairs) on log-returns and absolute log-returns. Saves fitted objects to `results/application_result.rds` and `results/application_result_abs.rds`, and summary tables to `tables/application_{parameters,pairs}*.{csv,tex}`. |
| `03d - Application - Figures.R` | Generates all empirical application figures from the saved outputs of `03c - Application - Analysis.R`: separate panels (`figures/application_dfa_panel*.pdf`, `figures/application_pair_matrix*.pdf`), overlaid comparisons (`figures/application_dfa_overlay.pdf`, `figures/application_rho_overlay.pdf`), and stacked $`F_{\text{DCCA}}(m)`$ (`figures/application_fdcca_stacked.pdf`). |
| `03e - Application - Tables and numbers.R` | Generates paper-ready tables (`tables/application_marginal_paper.tex`, `tables/application_pairs_paper.tex`) and writes all quantitative metrics quoted in Sections 6.2–6.5 to `results/application_numbers.txt`. |
| `Study 2 - Parallel timing test.R` | *(Diagnostic, not in paper)* Benchmark timing a single replication of `boot.dS12()` with inner parallelization (`boot.control(parallel = TRUE)`) versus serial execution. |
| `Study 2 - Bias correction test.R` | *(Diagnostic, not in paper)* Exploratory script evaluating whether bootstrap bias correction ($`\hat{\theta}_{\text{BC}} = 2\hat{\theta} - \bar{\theta}^*`$) reduces the fixed-grid bias of the point estimators in `results/boot_SC2/`. |

### Helper Functions (`00 - utils_parallel.R` and `03a - Application - Functions.R`)

| Function | File | Description |
|---|---|---|
| `parallel_map()` | `00 - utils_parallel.R` | Runs a function over a vector/list in parallel using `mclapply` on Unix/macOS or a PSOCK cluster (`parLapply`, exporting required objects and loading `DCCA`) on Windows, with automatic `tryCatch` wrapping per worker. |
| `load_data()` | `03a - Application - Functions.R` | Reads each raw CSV file, drops missing adjusted close observations, and inner-joins all series by `Date`. |
| `curve_plot()` | `03a - Application - Functions.R` | Plots the bootstrap confidence band (`boot_ci_lower` to `boot_ci_upper`), bootstrap mean (`boot_mean`), and empirical point estimate (`point_estimate`) against window size $`m`$. |
| `plot_marginal_panel()` | `03a - Application - Functions.R` | Arranges the marginal $`F^2_{k,\text{DFA}}(m)`$ bootstrap plots across all series into a single horizontal panel. |
| `plot_pair_matrix()` | `03a - Application - Functions.R` | Builds the $`p \times p`$ pairwise matrix of plots with series names on the diagonal, $`F_{\text{DCCA}}(m)`$ on the upper triangle, and $`\rho_{\text{DCCA}}(m)`$ on the lower triangle (marking any pair excluded for Cauchy–Schwarz violation). |

---

## Data and Results

| Path | Description |
|---|---|
| `data/` | Raw daily price series (`BTC-USD.csv`, `BVSP.csv`, `DJI.csv`, `GSPC.csv`, `IXIC.csv`) and `Description.txt`. |
| `results/result0d0.csv`, `result1d1.csv` | Raw simulated DFA, DCCA, and $`\rho_{\text{DCCA}}`$ curves for Study 1 (SC1 and SC2, $`1{,}000`$ replications, $`n = 2{,}000`$). |
| `results/study1_full_estimates.csv` | Re-estimated parameters $`(\hat{d}_1, \hat{d}_2, \hat{S}^\epsilon_{11}, \hat{S}^\epsilon_{22}, \hat{S}^\epsilon_{12})`$ for all $`46{,}000`$ series pairs in Study 1. |
| `results/timing_theory.csv` | Wall-clock execution times for Study 1. |
| `results/boot_SC2/` | Checkpointed `.rds` outputs for all 8 blocks of Study 2 (`SC2` and `SC2_null`, $`n \in \{500, 1000, 2000, 5000\}`$), reference configuration `_config.rds`, and `_timing_runs.csv`. |
| `results/application_*.{rds,txt}` | Saved bootstrap inference objects (`application_result.rds`, `application_result_abs.rds`) and summary metrics (`application_data_facts.txt`, `application_numbers.txt`). |
| `tables/` | CSV and LaTeX tables produced by `01b - Study 1 - Tables.R`, `01c - Study 1 - Theoretical fixed-grid bias.R`, `02b - Study 2 - Bootstrap tables.R`, `03b - Application - Exploratory Analysis.R`, `03c - Application - Analysis.R`, and `03e - Application - Tables and numbers.R`. |
| `figures/` | PDF figures produced by `01d - Study 1 - Figures.R`, `02c - Study 2 - Bootstrap figures.R`, `03b - Application - Exploratory Analysis.R`, `03c - Application - Analysis.R`, and `03d - Application - Figures.R`. |

---

## Requirements

- **R** ($`\ge 4.2`$)
- **DCCA** ($`\ge 1.0.0`$) — [CRAN](https://CRAN.R-project.org/package=DCCA)
- **CRAN packages:** `ggplot2`, `ggpubr`, `ggforce`, `gridExtra`, `patchwork`, `dplyr`, `tidyr`, `purrr`, `reshape2`, `lattice`, `MASS`, `xtable`, `tseries`
