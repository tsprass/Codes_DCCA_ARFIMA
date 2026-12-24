############################################
#
#   Application: shared configuration, data loading, plotting & table helpers
#   -----------------------------------------------------------------------
#   Sourced by scripts 03b-03e so the series list, window grid `app_ms`,
#   and optional grid subfolder `app_grid_dir` are defined in one place.
#
############################################

library(dplyr)
library(purrr)
library(ggplot2)
library(gridExtra)
library(grid)

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#  Shared application configuration (inherited by scripts 03b-03e)
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
app_files <- list(
  BTC  = "data/BTC-USD.csv",
  BVSP = "data/BVSP.csv",
  DJI  = "data/DJI.csv",
  GSPC = "data/GSPC.csv",
  IXIC = "data/IXIC.csv"
)
app_series_names <- names(app_files)

# Window grid M shared across estimation, figures, and tables.
# Main grid (Supplementary Material Section S.2.2-S.2.5): seq(10, 300, by = 20)
# Larger window grid (Supplementary Material Section S.2.6): seq(100, 300, by = 10)
app_ms       <- seq(10, 300, by = 20)
app_ms_large <- seq(100, 300, by = 10)
app_nu       <- 0
app_overlap  <- TRUE

# Optional subfolder under results/, tables/, and figures/ when comparing
# multiple m grids (e.g., "application_grid_10to290" or "application_grid_100to300").
# Leave "" to read and write directly in results/, tables/, and figures/.
app_grid_dir <- ""

# Resolve the window grid M associated with a given grid_dir name
app_ms_for_grid <- function(grid_dir = app_grid_dir) {
  if (identical(grid_dir, "application_grid_100to300")) app_ms_large else app_ms
}

# Convert a CLI grid argument into a subfolder name. Accepts either the bare
# name ("application_grid_10to290") or a path ("results/application_grid_10to290/").
# "" or "results" maps to the root output folders.
app_grid_from_arg <- function(x) {
  x <- sub("[/\\\\]+$", "", x)
  if (!nzchar(x) || x %in% c("results", "tables", "figures")) return("")
  basename(x)
}

app_paths <- function(grid_dir = app_grid_dir) {
  sub_or_root <- function(base) {
    d <- if (nzchar(grid_dir)) file.path(base, grid_dir) else base
    if (!dir.exists(d)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
    d
  }
  results_dir <- sub_or_root("results")
  tables_dir  <- sub_or_root("tables")
  figures_dir <- sub_or_root("figures")
  list(
    results_dir = results_dir,
    tables_dir  = tables_dir,
    figures_dir = figures_dir,
    result_ret  = file.path(results_dir, "application_result.rds"),
    result_abs  = file.path(results_dir, "application_result_abs.rds")
  )
}

# Load both saved application results and verify they share the exact same m grid
load_app_results <- function(paths = app_paths()) {
  missing <- c(paths$result_ret, paths$result_abs)[!file.exists(c(paths$result_ret, paths$result_abs))]
  if (length(missing)) {
    stop(
      "Missing saved application result(s): ", paste(missing, collapse = ", "),
      ". Run \"03c - Application - Analysis.R\" first."
    )
  }
  res <- list(
    ret = readRDS(paths$result_ret),
    abs = readRDS(paths$result_abs)
  )
  m_ret <- res$ret$estimates$Fs$m
  m_abs <- res$abs$estimates$Fs$m
  if (!identical(m_ret, m_abs)) {
    stop(
      "Mismatched m grids between saved results:\n",
      "  ret: ", paste(m_ret, collapse = ","), "\n",
      "  abs: ", paste(m_abs, collapse = ","), "\n",
      "Re-run \"03c - Application - Analysis.R\" for both transformations using the same `app_ms`."
    )
  }
  ms <- m_ret
  list(
    res   = res,
    smry  = lapply(res, summary),
    ms    = ms,
    m_min = min(ms),
    m_mid = ms[ceiling(length(ms) / 2)],
    m_max = max(ms)
  )
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#  Read and merge the raw price series, one CSV per series
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
load_data <- function(files) {
  series_list <- imap(files, ~ {
    df <- read.table(.x, sep = ",", header = TRUE, na.strings = "null")
    df <- df[!is.na(df$Adj.Close), ]
    df[, c("Date", "Adj.Close")]
  })

  data <- reduce(series_list, inner_join, by = "Date")
  names(data)[-1] <- names(files)
  data$Date <- as.Date(data$Date)
  data
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#  Plotting helpers
#
#  Both functions below read directly from the data frames returned by
#  summary() on a "joint_estimates_boot" object (see CodeApl.r): columns
#  `m`, `boot_mean`, `boot_ci_lower`, `boot_ci_upper`, `point_estimate`,
#  exactly as DCCA's own summary.dS_bootstrap()/summary.S12_bootstrap()
#  return them. No custom bootstrap or confidence-interval code is
#  needed here anymore -- estimate()/bootstrap()/update() already do
#  that, including the Cauchy-Schwarz check (boot.S12 excludes an
#  offending pair with a warning) and the zero-in-CI restriction
#  (update()).
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

My_theme <- theme_bw() +
  theme(
    text = element_text(size = rel(4), face = "bold"),
    strip.text.x = element_text(size = rel(4)),
    strip.text.y = element_text(size = rel(4)),
    plot.title = element_text(size = rel(4), face = "bold", hjust = 0.5)
  )

# Bootstrap band (mean +/- percentile CI) with the point estimate overlaid,
# for one series/pair/quantity at a time.
# Colours shared by all application figures: blue for the log-returns and
# orange for the absolute log-returns (same palette as the bias/coverage
# figures of the simulation study); bands are drawn with low alpha so that
# they stay light and, in the overlaid figures, both remain visible.
col_ret  <- "#0072B2"
col_abs  <- "#D55E00"
band_alpha <- 0.15

curve_plot <- function(df, colore = "grey30", title = NULL, band_fill = col_ret) {
  ggplot(df, aes(x = m)) +
    geom_ribbon(aes(ymin = boot_ci_lower, ymax = boot_ci_upper), fill = band_fill, alpha = band_alpha) +
    geom_line(aes(y = boot_mean), color = "grey20", linewidth = 1) +
    geom_line(aes(y = point_estimate), color = colore, linetype = "dashed", linewidth = 1) +
    labs(title = title, x = NULL, y = NULL) +
    My_theme
}

# Panel of marginal DFA plots, one per series (the marginal parameters
# d_k, S_k^eps -- and hence F^2_k,DFA(m) -- are bootstrapped once per
# series, not once per pair, so a single panel is all that is needed;
# unlike the pre-package code, there is no "DFA matrix by pair" to draw,
# since that would just repeat the same curve across a row/column).
plot_marginal_panel <- function(marginal_dfa, series_names, ncol = length(series_names)) {
  plots <- lapply(series_names, function(s) {
    curve_plot(marginal_dfa[marginal_dfa$series == s, ], colore = "#9B59B6", title = s)
  })
  arrangeGrob(grobs = plots, ncol = ncol)
}

# Matrix of pairwise plots: diagonal = series name, upper triangle =
# F_DCCA(m), lower triangle = rho_DCCA(m). `pairs_summary` is
# smry$pairs (a named list, one element per pair actually bootstrapped
# -- pairs excluded for violating Cauchy-Schwarz are simply absent and
# shown as a placeholder here, exactly as the pre-package code did).
plot_pair_matrix <- function(pairs_summary, series_names) {
  n <- length(series_names)
  plots <- vector("list", n * n)

  placeholder <- function(label, fontface = "italic", color = "grey50") {
    ggplot() +
      annotate("text", x = 0.5, y = 0.5, label = label, size = 5, color = color, fontface = fontface) +
      theme_void()
  }

  for (i in 1:n) {
    for (j in 1:n) {
      idx <- (i - 1) * n + j
      if (i == j) {
        plots[[idx]] <- placeholder(series_names[i], fontface = "bold", color = "black")
        next
      }
      # pair names follow the order series appear in the data matrix
      # (see estimate()/dfadcca.multi()): the lower-index series first
      pair_name <- paste0(series_names[min(i, j)], "_", series_names[max(i, j)])

      if (!(pair_name %in% names(pairs_summary))) {
        plots[[idx]] <- placeholder("CS violation")
        next
      }
      res <- pairs_summary[[pair_name]]
      plots[[idx]] <- if (i < j) {
        curve_plot(res$Fdcca, colore = "#27AE60")
      } else {
        curve_plot(res$rho, colore = "#F1C40F")
      }
    }
  }

  arrangeGrob(grobs = plots, nrow = n, ncol = n, layout_matrix = matrix(1:(n * n), nrow = n, byrow = TRUE))
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#  Overlaid figures: log-returns and absolute log-returns together
#
#  `smry_ret` and `smry_abs` are summary() of the two results
#  (application_result.rds and application_result_abs.rds).
#  Same encoding as curve_plot(): dashed = observed, solid = bootstrap
#  mean, band = 95% bootstrap percentile interval.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
lab_ret <- "Log-returns"
lab_abs <- "Absolute log-returns"

overlay_theme <- theme_bw(base_size = 11) +
  theme(
    legend.position = "bottom",
    strip.background = element_rect(fill = "grey95", color = NA),
    strip.text = element_text(face = "bold"),
    panel.grid.minor = element_blank()
  )

overlay_plot <- function(df, xlab, ylab, log_xy = FALSE, ncol = 5) {
  df$type <- factor(df$type, levels = c(lab_ret, lab_abs))
  p <- ggplot(df, aes(x = m, group = type)) +
    geom_ribbon(aes(ymin = boot_ci_lower, ymax = boot_ci_upper, fill = type), alpha = band_alpha) +
    geom_line(aes(y = boot_mean, color = type), linewidth = 0.6) +
    geom_line(aes(y = point_estimate, color = type), linetype = "dashed", linewidth = 0.8) +
    scale_color_manual(values = c(col_ret, col_abs), name = NULL) +
    scale_fill_manual(values = c(col_ret, col_abs), name = NULL) +
    facet_wrap(~ panel, ncol = ncol, scales = "free_y") +
    labs(x = xlab, y = ylab) +
    overlay_theme
  if (log_xy) p <- p + scale_x_log10() + scale_y_log10()
  p
}

# DFA: one panel per series, log-log axes (slope = 2d + 1)
dfa_overlay <- function(smry_ret, smry_abs, series_names) {
  df <- rbind(
    cbind(smry_ret$marginal$dfa, type = lab_ret),
    cbind(smry_abs$marginal$dfa, type = lab_abs)
  )
  df$panel <- factor(df$series, levels = series_names)
  overlay_plot(df, xlab = "m (log scale)", ylab = expression(F[DFA]^2*(m)~"(log scale)"),
               log_xy = TRUE, ncol = length(series_names))
}

# rho_DCCA: one panel per pair
rho_overlay <- function(smry_ret, smry_abs, ncol = 5) {
  pairs <- intersect(names(smry_ret$pairs), names(smry_abs$pairs))
  one <- function(smry, lab) do.call(rbind, lapply(pairs, function(p)
    cbind(smry$pairs[[p]]$rho, pair = p, type = lab)))
  df <- rbind(one(smry_ret, lab_ret), one(smry_abs, lab_abs))
  df$panel <- factor(gsub("_", "-", df$pair), levels = gsub("_", "-", pairs))
  # zero reference line only in the panels whose bands already cover zero,
  # so that it does not stretch the y-axis of the other panels
  zero <- data.frame(panel = levels(df$panel))
  zero$show <- sapply(zero$panel, function(p) {
    x <- df[df$panel == p, ]
    min(x$boot_ci_lower, x$point_estimate) < 0 && max(x$boot_ci_upper, x$point_estimate) > 0
  })
  zero <- zero[zero$show, , drop = FALSE]
  zero$panel <- factor(zero$panel, levels = levels(df$panel))
  overlay_plot(df, xlab = "m", ylab = expression(rho[DCCA](m)), ncol = ncol) +
    geom_hline(data = zero, aes(yintercept = 0), linetype = "dotted", color = "grey40")
}

# F_DCCA: not overlaid, because for most pairs F_DCCA(m) of the absolute
# log-returns is several times larger than that of the log-returns (and
# some bands are negative, ruling out a log scale). Instead, one figure
# with the log-returns on top (blue) and the absolute log-returns below
# (orange), each panel with its own y-axis.
fdcca_stacked <- function(smry_ret, smry_abs, ncol = 5) {
  pairs <- intersect(names(smry_ret$pairs), names(smry_abs$pairs))
  block <- function(smry, lab, col) {
    df <- do.call(rbind, lapply(pairs, function(p) cbind(smry$pairs[[p]]$Fdcca, pair = p)))
    df$panel <- factor(gsub("_", "-", df$pair), levels = gsub("_", "-", pairs))
    zero <- data.frame(panel = levels(df$panel))
    zero$show <- sapply(zero$panel, function(p) {
      x <- df[df$panel == p, ]
      min(x$boot_ci_lower, x$point_estimate) < 0 && max(x$boot_ci_upper, x$point_estimate) > 0
    })
    zero <- zero[zero$show, , drop = FALSE]
    zero$panel <- factor(zero$panel, levels = levels(df$panel))
    ggplot(df, aes(x = m)) +
      geom_ribbon(aes(ymin = boot_ci_lower, ymax = boot_ci_upper), fill = col, alpha = band_alpha) +
      geom_line(aes(y = boot_mean), color = col, linewidth = 0.6) +
      geom_line(aes(y = point_estimate), color = col, linetype = "dashed", linewidth = 0.8) +
      geom_hline(data = zero, aes(yintercept = 0), linetype = "dotted", color = "grey40") +
      facet_wrap(~ panel, ncol = ncol, scales = "free_y") +
      labs(title = lab, x = "m", y = expression(F[DCCA](m))) +
      overlay_theme + theme(plot.title = element_text(face = "bold", size = 11, color = col))
  }
  arrangeGrob(block(smry_ret, lab_ret, col_ret), block(smry_abs, lab_abs, col_abs), ncol = 1)
}

# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
#  LaTeX tables in the format used in the paper: booktabs,
#  siunitx S columns (aligned on the decimal point), every value
#  with 3 decimals, stacked panels (Panel A: log-returns,
#  Panel B: absolute log-returns).
#
#  panels: named list (panel title -> data frame whose first column
#  holds the row labels and the remaining columns are numeric).
#  The output is the tabular only (caption/label are written in
#  the paper), so it can be compared with/pasted into paper.tex.
# ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
fmt3 <- function(x) {
  out <- sprintf("%.3f", x)
  sub("^-(0\\.000)$", "\\1", out)   # no "-0.000"
}

siunitx_format <- function(x) {
  # table-format for an S column: sign, integer digits, 3 decimals
  int_digits <- max(nchar(sub("^-", "", sub("\\..*", "", fmt3(x)))))
  paste0(if (any(fmt3(x) != sub("^-", "", fmt3(x)))) "-" else "", int_digits, ".3")
}

latex_panels <- function(panels, header, top = NULL) {
  ncols <- ncol(panels[[1]])
  allnum <- do.call(rbind, lapply(panels, function(p) as.matrix(p[, -1])))
  spec <- paste(c("l", sapply(seq_len(ncols - 1), function(j)
    paste0("S[table-format=", siunitx_format(allnum[, j]), "]"))), collapse = " ")
  lines <- c(paste0("\\begin{tabular}{", spec, "}"), "\\toprule", top,
             paste0(paste(header, collapse = " & "), "\\\\"))
  for (k in seq_along(panels)) {
    p <- panels[[k]]
    lines <- c(lines, "\\midrule",
               sprintf("\\multicolumn{%d}{l}{\\textit{%s}}\\\\", ncols, names(panels)[k]),
               apply(p, 1, function(r) paste0(r[1], " & ",
                 paste(fmt3(as.numeric(r[-1])), collapse = " & "), "\\\\")))
  }
  c(lines, "\\bottomrule", "\\end{tabular}")
}
