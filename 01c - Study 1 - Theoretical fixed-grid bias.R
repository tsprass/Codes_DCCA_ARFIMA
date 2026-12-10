# Study I: theoretical fixed-grid bias of d-hat and S-hat (column "Theor." of
# Table tab:study1-bias-dS in the paper). No simulation is run.
#
# For a fixed set of window sizes M, d-hat and S-hat converge (n -> infinity)
# to the values obtained by regressing log E[F2_DFA(m)] on log(m), m in M:
#   beta, beta0 = slope and intercept of that regression
#   d_M = (beta - 1)/2,   S_M = exp(beta0) / C(d_M, d_M)
# and the theoretical bias is d_M - d and S_M - S, with
#   S = ((1 + ma) / (1 - ar))^2   (S = 1 for ARFIMA(0,d,0)).
# E[F2_DFA(m)] is computed exactly from the autocovariances (Lemma 2.x item 1,
# nu = 0) by DCCA::F2dfaE, as in "03e - Application - Tables and numbers.R".
#
# Input : none
# Output: tables/table_bias_dS_theoretical.csv

suppressPackageStartupMessages(library(DCCA))
source("00 - config_simulation.R")

paths <- sim_paths(sim1_grid_dir)
ms <- sim_ms

# C(x, y) of the paper (Cxy), nu = 0
C_xy <- function(x, y)
  2 * (4 + x + y) * (1 - x - y) / gamma(6 + x + y) *
    cos(pi * (x - y) / 2) / cos(pi * (x + y) / 2)

scen <- list(
  SC1 = list(d = sim1_ds, ar = numeric(0), ma = numeric(0)),
  SC2 = list(d = sort(sim1_sc2$d), ar = sim1_sc2$ar, ma = sim1_sc2$ma)
)

out <- do.call(rbind, lapply(names(scen), function(nm) {
  s <- scen[[nm]]
  psi <- if (length(s$ar) == 0) 1 else ((1 + s$ma) / (1 - s$ar))^2
  do.call(rbind, lapply(s$d, function(d) {
    E <- sapply(ms, function(m)
      as.numeric(F2dfaE(m = m, nu = sim_nu,
                        G = toeplitz(arfima.acf(lag.max = m, d = d,
                                                ar = s$ar, ma = s$ma)$acf))))
    fit <- coef(lm(log(E) ~ log(ms)))
    dM  <- (fit[2] - 1) / 2
    SM  <- exp(fit[1]) / C_xy(dM, dM)
    data.frame(scenario = nm, d_true = d,
               theor_bias_d = unname(dM - d), theor_bias_S = unname(SM - psi))
  }))
}))

write.csv(out, file.path(paths$tables_dir, "table_bias_dS_theoretical.csv"), row.names = FALSE)
print(out, digits = 3, row.names = FALSE)
cat("Wrote tables/table_bias_dS_theoretical.csv (column Theor. of Table 1)\n")
