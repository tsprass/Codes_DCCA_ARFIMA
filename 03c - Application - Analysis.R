############################################
#
#   Application: BTC + 4 stock indices
#   ------------------------------------
#   Rewritten to use the package's estimate()/bootstrap()/update() API
#   (this code predates that API; the previous version hand-rolled its
#   own bootstrap loops, referenced helper functions that were never
#   defined -- .C_func, estimate_parameters -- and its plotting code
#   referenced a field, m_grid, that the bootstrap never returned).
#
#   Shared settings (`app_files`, `app_series_names`, `app_ms`, `app_nu`,
#   `app_overlap`, and `app_grid_dir`) live in `03a - Application - Functions.R`
#   so scripts 03b-03e always stay synchronized.
#
#   With 5 series (10 pairs), estimate(..., type = "joint") gives d_k,
#   S_k^eps for every series and S_{ij}^eps for every pair; bootstrap()
#   dispatches to the two-stage procedure (MB1: marginal bootstrap of
#   each series once; MB2: pairwise bootstrap of S_{ij}^eps with the
#   marginals held fixed), automatically excluding any pair that
#   violates the Cauchy-Schwarz inequality (with a warning) instead of
#   the manual check the old code did by hand; update() applies the
#   zero-in-CI restriction from Prass and Pumi (2026) automatically.
#
#   Output (under paths$results_dir, paths$tables_dir, paths$figures_dir;
#           suffix = "" for log-returns, "_abs" for absolute log-returns):
#     application_result<suffix>.rds -- the full estimate()/bootstrap()/
#       update() result, so the (expensive) bootstrap does not need to
#       be rerun just to change a plot or a table.
#     application_parameters<suffix>.csv/.tex -- d_k, S_k^eps per series.
#     application_pairs<suffix>.csv/.tex -- S_{ij}^eps per pair.
#     application_dfa_panel<suffix>.pdf -- marginal DFA plots.
#     application_pair_matrix<suffix>.pdf -- F_DCCA(m)/rho_DCCA(m) matrix.
#
############################################

library(DCCA)
source("03a - Application - Functions.R")

ptm <- proc.time()

# ----- User settings -----
test_mode <- FALSE          # TRUE: small n_boot for quick script validation
run_types <- c("ret", "abs") # "ret" = log-returns, "abs" = absolute log-returns; run both together so both .rds files share the exact same m grid
n_cores   <- 7L             # Number of CPU cores for parallel execution (or max(1L, parallel::detectCores() - 1L))
# Optional CLI overrides: Rscript "03c - Application - Analysis.R" [grid_dir] [n_cores]
args <- commandArgs(trailingOnly = TRUE)
grid_dir <- if (length(args) >= 1L) app_grid_from_arg(args[1L]) else app_grid_dir
if (length(args) >= 2L && nzchar(args[2L])) {
  n_cores <- max(1L, min(as.integer(args[2L]), parallel::detectCores()))
}

paths  <- app_paths(grid_dir)
ms     <- app_ms_for_grid(grid_dir)
n_boot <- if (test_mode) 20 else 1000
if (test_mode) cat("*** test_mode = TRUE: running a reduced bootstrap just to validate the script ***\n")

# ----- Load and merge the data, compute base log-returns once -----
data      <- load_data(app_files)
base_rets <- data.frame(apply(data[, -1], 2, function(x) diff(log(x)) * 100))
cat(sprintf("\nSample size (n) after merging and differencing: %d\n", nrow(base_rets)))
cat(sprintf("Window grid M = {%s} (%d points) -> %s\n",
            paste(ms, collapse = ","), length(ms), paths$results_dir))

for (tp in run_types) {
  use_abs <- identical(tp, "abs")
  suffix  <- if (use_abs) "_abs" else ""
  rets    <- if (use_abs) abs(base_rets) else base_rets
  cat(sprintf("\n=== Running analysis for: %s ===\n",
              if (use_abs) "absolute log-returns" else "log-returns"))

  # ----- 1. Point estimates: d_k, S_k^eps (every series) and S_{ij}^eps (every pair) -----
  est <- DCCA::estimate(as.matrix(rets), type = "joint", m = ms, nu = app_nu, overlap = app_overlap)
  print(est)

  # ----- 2. Bootstrap (MB1 marginal + MB2 pairs; boot_control's m/nu/overlap -----
  # are always aligned to the estimates by bootstrap(), so they never need
  # to be set here -- see .boot.control.estimates() in the package)
  boot_control <- DCCA::boot.control(
    n_boot = n_boot, parallel = TRUE,
    n_cores = n_cores
  )
  result <- DCCA::bootstrap(est, boot_control = boot_control)
  print(result)

  # ----- 3. Apply the zero-in-CI restriction (Prass and Pumi, 2026), if any -----
  # (update() is stats::update's generic; DCCA only registers methods for
  # it, so it is never called as DCCA::update())
  result <- update(result, rerun_boot = TRUE)
  str(result$zero_in_ci)

  saveRDS(result, file.path(paths$results_dir, paste0("application_result", suffix, ".rds")))

  # ----- 4. Summaries -----
  smry <- summary(result)

  write.table(smry$marginal$parameters,
              file.path(paths$tables_dir, paste0("application_parameters", suffix, ".csv")),
              sep = ";", row.names = FALSE)
  print(
    xtable::xtable(smry$marginal$parameters, digits = 4),
    file = file.path(paths$tables_dir, paste0("application_parameters", suffix, ".tex")),
    include.rownames = FALSE
  )

  pairs_table <- do.call(rbind, lapply(names(smry$pairs), function(pair) {
    cbind(pair = pair, smry$pairs[[pair]]$S12eps)
  }))
  write.table(pairs_table,
              file.path(paths$tables_dir, paste0("application_pairs", suffix, ".csv")),
              sep = ";", row.names = FALSE)
  print(
    xtable::xtable(pairs_table, digits = 4),
    file = file.path(paths$tables_dir, paste0("application_pairs", suffix, ".tex")),
    include.rownames = FALSE
  )

  excluded_pairs <- attr(result$bootstrap$pairs, "excluded_pairs")
  if (length(excluded_pairs)) {
    cat("\nPairs excluded (Cauchy-Schwarz violated):", paste(excluded_pairs, collapse = ", "), "\n")
  }

  # ----- 5. Figures -----
  pdf(file.path(paths$figures_dir, paste0("application_dfa_panel", suffix, ".pdf")), width = 20, height = 5)
  grid.draw(plot_marginal_panel(smry$marginal$dfa, app_series_names))
  dev.off()

  pdf(file.path(paths$figures_dir, paste0("application_pair_matrix", suffix, ".pdf")), width = 20, height = 20)
  grid.draw(plot_pair_matrix(smry$pairs, app_series_names))
  dev.off()
}

if (test_mode) {
  cat("\n*** test_mode = TRUE: set test_mode <- FALSE for the full bootstrap (n_boot = 1000). ***\n")
}

cat(sprintf("\nTotal script time: %.1f min\n", (proc.time() - ptm)["elapsed"] / 60))
