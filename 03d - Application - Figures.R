############################################
#
#   Application figures, from the saved results of `03c - Application - Analysis.R`
#   (no bootstrap is rerun here).
#
#   Reads `app_series_names` and `app_grid_dir` from `03a - Application - Functions.R`
#   and verifies via `load_app_results()` that both `.rds` files share the same m grid.
#
#   Separate figures (one per transformation; light blue bands):
#     application_dfa_panel.pdf, application_dfa_panel_abs.pdf
#     application_pair_matrix.pdf, application_pair_matrix_abs.pdf
#   Overlaid figures (log-returns in blue, absolute log-returns in orange):
#     application_dfa_overlay.pdf -- F^2_DFA(m), log-log axes
#     application_rho_overlay.pdf -- rho_DCCA(m), one panel per pair
#   Stacked figure (not overlaid because of the scale):
#     application_fdcca_stacked.pdf -- F_DCCA(m), log-returns on top, absolute log-returns below
#
############################################

library(DCCA)
source("03a - Application - Functions.R")

# Optional CLI override: Rscript "03d - Application - Figures.R" [grid_dir]
args <- commandArgs(trailingOnly = TRUE)
grid_dir <- if (length(args) >= 1L) app_grid_from_arg(args[1L]) else app_grid_dir

paths  <- app_paths(grid_dir)
loaded <- load_app_results(paths)
smry   <- loaded$smry

cat(sprintf("Generating figures for M = {%d, ..., %d} (%d points) -> %s\n",
            loaded$m_min, loaded$m_max, length(loaded$ms), paths$figures_dir))

# ----- Separate figures -----
for (k in names(smry)) {
  suffix <- if (k == "abs") "_abs" else ""
  pdf(file.path(paths$figures_dir, paste0("application_dfa_panel", suffix, ".pdf")), width = 20, height = 5)
  grid.draw(plot_marginal_panel(smry[[k]]$marginal$dfa, app_series_names))
  dev.off()
  pdf(file.path(paths$figures_dir, paste0("application_pair_matrix", suffix, ".pdf")), width = 20, height = 20)
  grid.draw(plot_pair_matrix(smry[[k]]$pairs, app_series_names))
  dev.off()
}

# ----- Overlaid figures -----
ggsave(file.path(paths$figures_dir, "application_dfa_overlay.pdf"),
       dfa_overlay(smry$ret, smry$abs, app_series_names), width = 11, height = 3.4)
ggsave(file.path(paths$figures_dir, "application_rho_overlay.pdf"),
       rho_overlay(smry$ret, smry$abs), width = 11, height = 5)
# F_DCCA(m): log-returns on top, absolute log-returns below (not overlaid
# because of the difference in scale)
ggsave(file.path(paths$figures_dir, "application_fdcca_stacked.pdf"),
       fdcca_stacked(smry$ret, smry$abs), width = 11, height = 9.5)
