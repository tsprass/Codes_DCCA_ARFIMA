library(DCCA)
source("09 - Application - Functions.R")

############################################
#
#   Application: tables and numbers quoted in Sections 6.2-6.5,
#   from the saved results of script 10 (no bootstrap is rerun here).
#
#   Output:
#     tables/application_marginal_paper.tex -- tabular of Table tab:app-marginal
#     tables/application_pairs_paper.tex    -- tabular of Table tab:app-pairs
#     results/application_numbers.txt       -- every other number in the text:
#       fixed-grid bias, unrestricted estimates, R^2 of the log-log fits,
#       bootstrap shares of d >= 1/2, omega and limits of rho_DCCA,
#       observed rho_DCCA/F_DCCA at selected m, points where the observed
#       curves leave the bootstrap bands, band half-widths.
#
############################################

series_names <- c("BTC", "BVSP", "DJI", "GSPC", "IXIC")
ms <- seq(100, 300, by = 10)
lab <- c(ret = "log-returns", abs = "absolute log-returns")

res <- list(ret = readRDS("results/application_result.rds"),
            abs = readRDS("results/application_result_abs.rds"))
smry <- lapply(res, summary)

# Unrestricted point estimates (before the zero-in-CI restriction):
# estimate() is cheap, so it is simply recomputed from the data.
# The "unrestricted" S12 quoted in the paper is the estimate obtained
# with the restricted memory parameters (d_k = 0 where imposed) but
# without the restriction S12 = 0, i.e. the value that update() replaces
# by 0; it is computed with the same internal function used by update().
files <- list(BTC = "data/BTC-USD.csv", BVSP = "data/BVSP.csv", DJI = "data/DJI.csv",
              GSPC = "data/GSPC.csv", IXIC = "data/IXIC.csv")
data <- load_data(files)
rets <- as.matrix(data.frame(apply(data[, -1], 2, function(x) diff(log(x)) * 100)))
unres <- list(
  ret = DCCA::estimate(rets, type = "joint", m = ms, nu = 0, overlap = TRUE),
  abs = DCCA::estimate(abs(rets), type = "joint", m = ms, nu = 0, overlap = TRUE)
)
unres_S12 <- lapply(names(unres), function(k) {
  zero_d <- names(which(res[[k]]$zero_in_ci$d))
  DCCA:::.update.joint.estimates(unres[[k]], zero_d, character(0))$S12eps
})
names(unres_S12) <- names(unres)

# omega(d1, d2): limit of rho_DCCA for ARFIMA(0,d1,0)/ARFIMA(0,d2,0) with
# perfectly correlated innovations (Corollary generalDCCAdProb)
omega <- function(d1, d2) as.numeric(rhoLim(d1 = d1, d2 = d2, cov.innov = 1, only.rho = TRUE))
pair_label <- function(p) sub("_", "--", p)
star <- function(x, restricted) ifelse(restricted, paste0(x, "$^{\\ast}$"), x)

# ----- Table tab:app-marginal -----
marg_panel <- function(k) {
  P <- smry[[k]]$marginal$parameters
  get <- function(par, col) P[P$parameter == par, col][match(series_names, P$series[P$parameter == par])]
  data.frame(Series = star(series_names, res[[k]]$zero_in_ci$d[series_names]),
             d = get("d", "point_estimate"), dL = get("d", "boot_ci_lower"), dU = get("d", "boot_ci_upper"),
             S = get("Seps", "point_estimate"), SL = get("Seps", "boot_ci_lower"), SU = get("Seps", "boot_ci_upper"))
}
writeLines(latex_panels(
  list("Panel A: log-returns" = marg_panel("ret"), "Panel B: absolute log-returns" = marg_panel("abs")),
  top = c(" & & \\multicolumn{2}{c}{$95\\%$ CI for $d_k$} & & \\multicolumn{2}{c}{$95\\%$ CI for $S^\\epsilon_{kk}$}\\\\",
          "\\cmidrule(lr){3-4}\\cmidrule(lr){6-7}"),
  header = c("Series", "{$\\hat d_k$}", "{Lower}", "{Upper}", "{$\\hat S^\\epsilon_{kk}$}", "{Lower}", "{Upper}")
), "tables/application_marginal_paper.tex")

# ----- Table tab:app-pairs -----
pair_info <- function(k) {
  est <- res[[k]]$estimates
  pairs <- names(est$S12eps)
  do.call(rbind, lapply(pairs, function(p) {
    s <- strsplit(p, "_")[[1]]
    w <- omega(est$d[s[1]], est$d[s[2]])
    rhoE <- est$S12eps[p] / sqrt(est$Seps[s[1]] * est$Seps[s[2]])
    ci <- smry[[k]]$pairs[[p]]$S12eps
    rho <- est$Fs$rhodcca[, p]
    data.frame(Pair = star(pair_label(p), res[[k]]$zero_in_ci$S12eps[p]),
               S12 = est$S12eps[p], L = ci$boot_ci_lower, U = ci$boot_ci_upper,
               omega = w, rho_lim = w * rhoE,
               rho100 = rho[est$Fs$m == 100], rho300 = rho[est$Fs$m == 300],
               rhoE = rhoE, row.names = NULL)
  }))
}
pinfo <- lapply(c(ret = "ret", abs = "abs"), pair_info)
writeLines(latex_panels(
  list("Panel A: log-returns" = pinfo$ret[, 1:8], "Panel B: absolute log-returns" = pinfo$abs[, 1:8]),
  top = c(" & & \\multicolumn{2}{c}{$95\\%$ CI for $S_{ij}^\\epsilon$} & & & \\multicolumn{2}{c}{$\\rho_{\\text{DCCA}}(m)$}\\\\",
          "\\cmidrule(lr){3-4}\\cmidrule(lr){7-8}"),
  header = c("Pair", "{$\\hat S_{ij}^\\epsilon$}", "{Lower}", "{Upper}", "{$\\omega(\\hat d_i,\\hat d_j)$}",
             "{$\\hat\\rho_{ij}$}", "{$m=100$}", "{$m=300$}")
), "tables/application_pairs_paper.tex")

# ----- Numbers quoted in the text -----
sink("results/application_numbers.txt", split = TRUE)
r3 <- function(x) round(x, 3)

cat("== Section 6.2: fixed-grid bias d_M - d for ARFIMA(0,d,0), M = {100,...,300}, nu = 0 ==\n")
for (d in c(0, -0.18, 0.31, 0.35, 0.40)) {
  E <- sapply(ms, function(m) as.numeric(F2dfaE(m = m, nu = 0, G = toeplitz(arfima.acf(lag.max = m, d = d)$acf))))
  cat(sprintf("d = %5.2f: bias = %.3f\n", d, (coef(lm(log(E) ~ log(ms)))[2] - 1) / 2 - d))
}

for (k in names(res)) {
  est <- res[[k]]$estimates; F <- est$Fs; s <- smry[[k]]
  cat(sprintf("\n\n######## %s ########\n", toupper(lab[k])))

  cat("\n== Restrictions imposed (zero in the 95% CI) ==\n"); print(res[[k]]$zero_in_ci)
  cat("\n== Unrestricted estimates ==\n")
  cat("d_k:\n"); print(r3(unres[[k]]$d))
  cat("S12 (with the restricted d_k, before S12 = 0 is imposed):\n"); print(r3(unres_S12[[k]]))
  cat("Corresponding S12/sqrt(S11 S22):\n")
  print(r3(sapply(names(unres_S12[[k]]), function(p) {
    s2 <- strsplit(p, "_")[[1]]
    unname(unres_S12[[k]][p] / sqrt(est$Seps[s2[1]] * est$Seps[s2[2]]))
  })))

  cat("\n== R^2 of the log-log regressions log F2_DFA(m) ~ log m ==\n")
  print(r3(sapply(series_names, function(j) summary(lm(log(F$F2dfa[, j]) ~ log(F$m)))$r.squared)))

  cat("\n== Share of bootstrap replications with d_hat >= 1/2 (%) ==\n")
  print(round(100 * colMeans(res[[k]]$bootstrap$marginal$d >= 0.5), 1))

  cat("\n== Pairs: S12, CI, omega, rho limit, rhoE = S12/sqrt(S11 S22) ==\n")
  print(cbind(pinfo[[k]][1], r3(pinfo[[k]][-1])))

  idx <- match(c(100, 200, 300), F$m)
  cat("\n== Observed rho_DCCA(m) at m = 100, 200, 300 and range over M ==\n")
  print(r3(rbind(F$rhodcca[idx, ], min = apply(F$rhodcca, 2, min), max = apply(F$rhodcca, 2, max))))
  cat("\n== Observed F_DCCA(m) at m = 100, 200, 300 ==\n")
  print(r3(F$Fdcca[idx, ]))

  cat("\n== Observed curves outside the 95% bootstrap bands ==\n")
  d <- s$marginal$dfa
  o <- d$point_estimate < d$boot_ci_lower | d$point_estimate > d$boot_ci_upper
  if (any(o)) print(d[o, c("series", "m", "point_estimate", "boot_ci_lower", "boot_ci_upper")]) else cat("F2_DFA: none\n")
  for (p in names(s$pairs)) for (q in c("Fdcca", "rho")) {
    x <- s$pairs[[p]][[q]]
    o <- x$point_estimate < x$boot_ci_lower | x$point_estimate > x$boot_ci_upper
    if (any(o)) { cat(p, q, ":\n"); print(r3(x[o, c("m", "point_estimate", "boot_ci_lower", "boot_ci_upper")])) }
  }

  cat("\n== Half-width of the rho_DCCA band at m = 300 ==\n")
  print(r3(sapply(s$pairs, function(z) { x <- z$rho[z$rho$m == 300, ]; (x$boot_ci_upper - x$boot_ci_lower) / 2 })))
}
sink()
