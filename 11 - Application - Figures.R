library(DCCA)
source("09 - Application - Functions.R")

############################################
#
#   Application figures, from the saved results of script 10
#   (no bootstrap is rerun here).
#
#   Separate figures (one per transformation; light blue bands):
#     figures/application_dfa_panel.pdf, figures/application_dfa_panel_abs.pdf
#     figures/application_pair_matrix.pdf, figures/application_pair_matrix_abs.pdf
#   Overlaid figures (log-returns in blue, absolute log-returns in orange):
#     figures/application_dfa_overlay.pdf -- F^2_DFA(m), log-log axes
#     figures/application_rho_overlay.pdf -- rho_DCCA(m), one panel per pair
#   Stacked figure (not overlaid because of the scale):
#     figures/application_fdcca_stacked.pdf -- F_DCCA(m), log-returns on top, absolute log-returns below
#
############################################

series_names <- c("BTC", "BVSP", "DJI", "GSPC", "IXIC")
if (!dir.exists("figures")) dir.create("figures")

smry <- list(
  ret = summary(readRDS("results/application_result.rds")),
  abs = summary(readRDS("results/application_result_abs.rds"))
)

# ----- Separate figures -----
for (k in names(smry)) {
  suffix <- if (k == "abs") "_abs" else ""
  pdf(paste0("figures/application_dfa_panel", suffix, ".pdf"), width = 20, height = 5)
  grid.draw(plot_marginal_panel(smry[[k]]$marginal$dfa, series_names))
  dev.off()
  pdf(paste0("figures/application_pair_matrix", suffix, ".pdf"), width = 20, height = 20)
  grid.draw(plot_pair_matrix(smry[[k]]$pairs, series_names))
  dev.off()
}

# ----- Overlaid figures -----
ggsave("figures/application_dfa_overlay.pdf",
       dfa_overlay(smry$ret, smry$abs, series_names), width = 11, height = 3.4)
ggsave("figures/application_rho_overlay.pdf",
       rho_overlay(smry$ret, smry$abs), width = 11, height = 5)
# F_DCCA(m): log-returns on top, absolute log-returns below (not overlaid
# because of the difference in scale)
ggsave("figures/application_fdcca_stacked.pdf",
       fdcca_stacked(smry$ret, smry$abs), width = 11, height = 9.5)
