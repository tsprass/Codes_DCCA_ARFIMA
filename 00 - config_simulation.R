# =============================================================================
# Shared simulation configuration for Studies 1 and 2 (scripts 01a-01d, 02a-02c)
#
# Centralizes the window grid `sim_ms`, DGP parameters, truncation length,
# significance level, and optional grid subfolders (`sim1_grid_dir`,
# `sim2_grid_dir`) so changing a setting updates every downstream simulation,
# table, and figure script consistently.
#
# This file loads no packages so plot/table-only scripts can source it even
# without `DCCA` installed.
# =============================================================================

# --- Shared DFA/DCCA and Monte Carlo settings ---
sim_ms      <- seq(10, 300, by = 20) # M = {10, 30, ..., 290}
sim_nu      <- 0
sim_overlap <- TRUE
sim_mtrunc  <- 50000
sim_alpha   <- 0.05

# --- Study 1 settings (01a-01d) ---
sim1_n        <- 2000
sim1_nrep     <- 1000
sim1_ds       <- c(-0.45, -0.25, 0, 0.25, 0.45)
sim1_rhos     <- c(-0.5, 0, 0.8)
# SC2: ar = -0.4 means phi(z) = 1 + 0.4z, ma = 0.2 means theta(z) = 1 + 0.2z
sim1_sc2      <- list(d = c(0.45, -0.25), ar = -0.4, ma = 0.2, rho = 0.8)
sim1_seed0    <- 1234
# Optional subfolder under results/, tables/, figures/ when testing an
# alternative grid; leave "" to read/write in the root output folders.
sim1_grid_dir <- ""

# --- Study 2 settings (02a-02c and Study 2 diagnostics) ---
sim2_ns       <- c(500, 1000, 2000, 5000)
sim2_nrep     <- 200
sim2_B        <- 200
sim2_seed0    <- 20260926
sim2_scen     <- list(
  SC2      = sim1_sc2,
  SC2_null = list(d = c(0.45, 0), ar = sim1_sc2$ar, ma = sim1_sc2$ma, rho = 0)
)
sim2_grid_dir <- ""

# Resolve and create output directories (root or grid-specific subfolder)
sim_paths <- function(grid_dir = "") {
  sub_or_root <- function(base) {
    d <- if (nzchar(grid_dir)) file.path(base, grid_dir) else base
    if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    d
  }
  list(
    results_dir = sub_or_root("results"),
    tables_dir  = sub_or_root("tables"),
    figures_dir = sub_or_root("figures")
  )
}
