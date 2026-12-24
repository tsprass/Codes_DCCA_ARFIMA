############################################
#
#   Application: tables and numbers quoted in Supplementary Material Section S.2
#   (Sections S.2.2-S.2.6), from the saved results of `03c - Application - Analysis.R`
#   (no bootstrap is rerun here).
#
#   Reads `app_files`, `app_series_names`, `app_nu`, `app_overlap`, and
#   `app_grid_dir` from `03a - Application - Functions.R`, and derives the
#   active m grid (`ms`, `m_min`, `m_mid`, `m_max`) directly from the saved
#   `.rds` objects via `load_app_results()`.
#
#   Output (under paths$tables_dir and paths$results_dir):
#     application_marginal_paper.tex -- tabular of Table tab:app-marginal
#     application_pairs_paper.tex    -- tabular of Table tab:app-pairs
#     application_numbers.txt        -- every other number in the text:
#       fixed-grid bias, unrestricted estimates, R^2 of the log-log fits,
#       bootstrap shares of d >= 1/2, omega and limits of rho_DCCA,
#       observed rho_DCCA/F_DCCA at selected m, points where the observed
#       curves leave the bootstrap bands, band half-widths.
#
############################################

library(DCCA)
source("03a - Application - Functions.R")

# Optional CLI override: Rscript "03e - Application - Tables and numbers.R" [grid_dir] [ref_grid_dir]
# With ref_grid_dir, the marginal table gets a column Delta: the bias-corrected d_k of
# grid_dir minus that of ref_grid_dir (see `d_corrected` below).
args <- commandArgs(trailingOnly = TRUE)
grid_dir <- if (length(args) >= 1L) app_grid_from_arg(args[1L]) else app_grid_dir

paths  <- app_paths(grid_dir)
loaded <- load_app_results(paths)
res    <- loaded$res
smry   <- loaded$smry
ms     <- loaded$ms
m_min  <- loaded$m_min
m_mid  <- loaded$m_mid
m_max  <- loaded$m_max
lab    <- c(ret = "log-returns", abs = "absolute log-returns")

cat(sprintf("Generating tables and numbers for M = {%d, ..., %d} (%d points) -> %s, %s\n",
            m_min, m_max, length(ms), paths$tables_dir, paths$results_dir))

# Unrestricted point estimates (before the zero-in-CI restriction):
# estimate() is cheap, so it is simply recomputed from the data.
# The "unrestricted" S12 quoted in the paper is the estimate obtained
# with the restricted memory parameters (d_k = 0 where imposed) but
# without the restriction S12 = 0, i.e. the value that update() replaces
# by 0; it is computed with the same internal function used by update().
data <- load_data(app_files)
rets <- as.matrix(data.frame(apply(data[, -1], 2, function(x) diff(log(x)) * 100)))
unres <- list(
  ret = DCCA::estimate(rets, type = "joint", m = ms, nu = app_nu, overlap = app_overlap),
  abs = DCCA::estimate(abs(rets), type = "joint", m = ms, nu = app_nu, overlap = app_overlap)
)
unres_S12 <- lapply(names(unres), function(k) {
  zero_d <- names(which(res[[k]]$zero_in_ci$d))
  DCCA:::.update.joint.estimates(unres[[k]], zero_d, character(0))$S12eps
})
names(unres_S12) <- names(unres)

# Fixed-grid bias d_M - d of ARFIMA(0,d,0) for the window sizes `ms`.
grid_bias <- function(d, ms) {
  E <- sapply(ms, function(m) as.numeric(F2dfaE(m = m, nu = app_nu, G = toeplitz(arfima.acf(lag.max = m, d = d)$acf))))
  unname((coef(lm(log(E) ~ log(ms)))[2] - 1) / 2 - d)
}
# d_k-hat used in the analysis (0 where the restriction d_k = 0 was imposed) minus the
# fixed-grid bias evaluated at it.
d_corrected <- function(res_k, ms)
  sapply(app_series_names, function(j) { d <- unname(res_k$estimates$d[j]); d - grid_bias(d, ms) })

delta_d <- NULL
if (length(args) >= 2L) {
  ref <- load_app_results(app_paths(app_grid_from_arg(args[2L])))
  delta_d <- sapply(c(ret = "ret", abs = "abs"), function(k)
    d_corrected(res[[k]], ms) - d_corrected(ref$res[[k]], ref$ms), simplify = FALSE)
}

# Range of |Delta| when d_k varies over its 95% bootstrap interval in both grids (the bias is
# evaluated at the same d_k in the two grids' own intervals, 5 points each; the upper limit is
# capped at 0.49 because the bias is only defined for d < 1/2).
delta_range <- function(k) sapply(app_series_names, function(j) {
  pts <- function(s) {
    P <- s[[k]]$marginal$parameters; P <- P[P$parameter == "d" & P$series == j, ]
    seq(P$boot_ci_lower, min(P$boot_ci_upper, 0.49), length.out = 5)
  }
  b1 <- sapply(pts(ref$smry), grid_bias, ms = ref$ms)
  b2 <- sapply(pts(smry), grid_bias, ms = ms)
  D <- outer(-b2, b1, "+") + unname(res[[k]]$estimates$d[j]) - unname(ref$res[[k]]$estimates$d[j])
  range(abs(D))
})

# omega(d1, d2): limit of rho_DCCA for ARFIMA(0,d1,0)/ARFIMA(0,d2,0) with
# perfectly correlated innovations (Corollary generalDCCAdProb)
omega <- function(d1, d2) as.numeric(rhoLim(d1 = d1, d2 = d2, cov.innov = 1, only.rho = TRUE, nu = app_nu))
pair_label <- function(p) sub("_", "--", p)
star <- function(x, restricted) ifelse(restricted, paste0(x, "$^{\\ast}$"), x)

# ----- Table tab:app-marginal -----
marg_panel <- function(k) {
  P <- smry[[k]]$marginal$parameters
  get <- function(par, col) P[P$parameter == par, col][match(app_series_names, P$series[P$parameter == par])]
  out <- data.frame(Series = star(app_series_names, res[[k]]$zero_in_ci$d[app_series_names]),
             d = get("d", "point_estimate"), dL = get("d", "boot_ci_lower"), dU = get("d", "boot_ci_upper"))
  if (!is.null(delta_d)) out$Delta <- unname(delta_d[[k]][app_series_names])
  cbind(out, S = get("Seps", "point_estimate"), SL = get("Seps", "boot_ci_lower"), SU = get("Seps", "boot_ci_upper"))
}
writeLines(latex_panels(
  list("Panel A: log-returns" = marg_panel("ret"), "Panel B: absolute log-returns" = marg_panel("abs")),
  top = if (is.null(delta_d))
    c(" & & \\multicolumn{2}{c}{$95\\%$ CI for $d_k$} & & \\multicolumn{2}{c}{$95\\%$ CI for $S^\\epsilon_{kk}$}\\\\",
      "\\cmidrule(lr){3-4}\\cmidrule(lr){6-7}")
  else
    c(" & & \\multicolumn{2}{c}{$95\\%$ CI for $d_k$} & & & \\multicolumn{2}{c}{$95\\%$ CI for $S^\\epsilon_{kk}$}\\\\",
      "\\cmidrule(lr){3-4}\\cmidrule(lr){7-8}"),
  header = c("Series", "{$\\hat d_k$}", "{Lower}", "{Upper}", if (!is.null(delta_d)) "{$\\Delta$}",
             "{$\\hat S^\\epsilon_{kk}$}", "{Lower}", "{Upper}")
), file.path(paths$tables_dir, "application_marginal_paper.tex"))

# ----- Table tab:app-pairs (and tab:app-pairs-large when ref_grid_dir is given) -----
corr_mat <- list(ret = cor(rets), abs = cor(abs(rets)))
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
               corr = unname(corr_mat[[k]][s[1], s[2]]),
               rho_min = rho[est$Fs$m == m_min], rho_max = rho[est$Fs$m == m_max],
               rhoE = rhoE, row.names = NULL)
  }))
}
pinfo <- lapply(c(ret = "ret", abs = "abs"), pair_info)
# Include contemporaneous correlation (Corr.) in the main-grid table (Table S.6);
# omit it in the comparison-grid table (Table S.8) to match the Supplementary Material.
pair_cols <- if (is.null(delta_d)) c("Pair", "S12", "L", "U", "omega", "rho_lim", "corr", "rho_min", "rho_max") else
  c("Pair", "S12", "L", "U", "omega", "rho_lim", "rho_min", "rho_max")
writeLines(latex_panels(
  list("Panel A: log-returns" = pinfo$ret[, pair_cols], "Panel B: absolute log-returns" = pinfo$abs[, pair_cols]),
  top = if (is.null(delta_d))
    c(" & & \\multicolumn{2}{c}{$95\\%$ CI for $S_{ij}^\\epsilon$} & & & & \\multicolumn{2}{c}{$\\rho_{\\text{DCCA}}(m)$}\\\\",
      "\\cmidrule(lr){3-4}\\cmidrule(lr){8-9}")
  else
    c(" & & \\multicolumn{2}{c}{$95\\%$ CI for $S_{ij}^\\epsilon$} & & & \\multicolumn{2}{c}{$\\rho_{\\text{DCCA}}(m)$}\\\\",
      "\\cmidrule(lr){3-4}\\cmidrule(lr){7-8}"),
  header = c("Pair", "{$\\hat S_{ij}^\\epsilon$}", "{Lower}", "{Upper}", "{$\\omega(\\hat d_i,\\hat d_j)$}",
             "{$\\hat\\rho_{ij}$}", if (is.null(delta_d)) "{Corr.}",
             sprintf("{$m=%d$}", m_min), sprintf("{$m=%d$}", m_max))
), file.path(paths$tables_dir, "application_pairs_paper.tex"))

# ----- Numbers quoted in the text -----
sink(file.path(paths$results_dir, "application_numbers.txt"), split = TRUE)
r3 <- function(x) round(x, 3)

cat(sprintf("== Section S.2.3: fixed-grid bias d_M - d for ARFIMA(0,d,0), M = {%s}, nu = %d ==\n",
            paste(ms, collapse = ","), app_nu))
# The true d_k is unknown in an application: the bias is evaluated at d = the
# estimate d_k-hat of each series (the one used in the analysis, i.e. after the
# zero-in-CI restriction), for an ARFIMA(0,d,0) process.
for (k in names(res)) for (j in names(res[[k]]$estimates$d)) {
  d <- unname(res[[k]]$estimates$d[j])
  E <- sapply(ms, function(m) as.numeric(F2dfaE(m = m, nu = app_nu, G = toeplitz(arfima.acf(lag.max = m, d = d)$acf))))
  cat(sprintf("%-4s %-4s d-hat = %6.3f: bias = %.3f\n", k, j, d, (coef(lm(log(E) ~ log(ms)))[2] - 1) / 2 - d))
}

if (!is.null(delta_d)) {
  cat("\n== Delta (bias-corrected d_k, this grid minus reference grid) ==\n")
  for (k in names(res)) { cat(sprintf("%s:\n", lab[k])); print(r3(delta_d[[k]])) }
  cat("\n== Range of |Delta| when d_k varies over its 95% interval (rows: min, max) ==\n")
  for (k in names(res)) { cat(sprintf("%s:\n", lab[k])); print(r3(delta_range(k))) }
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
  print(r3(sapply(app_series_names, function(j) summary(lm(log(F$F2dfa[, j]) ~ log(F$m)))$r.squared)))

  cat("\n== Share of bootstrap replications with d_hat >= 1/2 (%) ==\n")
  print(round(100 * colMeans(res[[k]]$bootstrap$marginal$d >= 0.5), 1))

  cat("\n== Pairs: S12, CI, omega, rho limit, rhoE = S12/sqrt(S11 S22) ==\n")
  print(cbind(pinfo[[k]][1], r3(pinfo[[k]][-1])))

  m_sel <- unique(c(m_min, m_mid, m_max))
  idx   <- match(m_sel, F$m)
  m_lbl <- paste(m_sel, collapse = ", ")
  cat(sprintf("\n== Observed rho_DCCA(m) at m = %s and range over M ==\n", m_lbl))
  print(r3(rbind(F$rhodcca[idx, ], min = apply(F$rhodcca, 2, min), max = apply(F$rhodcca, 2, max))))
  cat(sprintf("\n== Observed F_DCCA(m) at m = %s ==\n", m_lbl))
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

  cat(sprintf("\n== Half-width of the rho_DCCA band at m = %d ==\n", m_max))
  print(r3(sapply(s$pairs, function(z) { x <- z$rho[z$rho$m == m_max, ]; (x$boot_ci_upper - x$boot_ci_lower) / 2 })))
}
sink()
