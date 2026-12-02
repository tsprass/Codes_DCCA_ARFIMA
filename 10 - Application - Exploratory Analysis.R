source("09 - Application - Functions.R")

############################################
#
#   Application: exploratory analysis of the data
#   (no bootstrap here; run before or after "10 - Application - Analysis.R")
#
#   Everything reported in Section 6.1 (Data) of the paper and the
#   justification of nu = 0 in Section 6.2 comes from this script.
#
#   Output:
#     results/application_data_facts.txt -- sample period, number of
#       retained dates, missing prices, spacing of the retained dates,
#       BTC prices, contemporaneous correlations, Phillips-Perron tests
#       (all numbers quoted in the text of Section 6.1/6.2).
#     tables/application_descriptive.csv -- summary statistics.
#     tables/application_descriptive_paper.tex -- tabular of Table
#       tab:app-desc, exactly as in the paper.
#     tables/application_pp_test.csv/.tex -- Phillips-Perron unit-root
#       test (tseries::pp.test, H0: unit root) for each series and
#       transformation, used to justify nu = 0.
#     figures/application_series.pdf -- log-returns (blue) and absolute
#       log-returns (orange) over time (Figure fig:app-series).
#     figures/application_scatter.pdf -- scatter plot matrix of the
#       log-returns, marginal densities on the diagonal (as in Figure S6
#       of Prass and Pumi, 2021, script 07 of Paper1; not in the paper).
#
############################################

library(tseries)
library(ggforce)

files <- list(
  BTC  = "data/BTC-USD.csv",
  BVSP = "data/BVSP.csv",
  DJI  = "data/DJI.csv",
  GSPC = "data/GSPC.csv",
  IXIC = "data/IXIC.csv"
)
series_names <- names(files)
for (dd in c("results", "tables", "figures")) if (!dir.exists(dd)) dir.create(dd)

facts_file <- "results/application_data_facts.txt"
sink(facts_file, split = TRUE)

# ----- 1. Raw data: sample period and missing prices -----
raw <- lapply(files, function(f) read.csv(f, na.strings = "null"))
cat("== Raw files ==\n")
print(data.frame(
  rows = sapply(raw, nrow),
  missing_price = sapply(raw, function(d) sum(is.na(d$Adj.Close))),
  first_date = sapply(raw, function(d) d$Date[1]),
  last_date = sapply(raw, function(d) d$Date[nrow(d)])
))

# ----- 2. Merged data (same merging and transformation as script 10) -----
data <- load_data(files)
rets <- apply(data[, -1], 2, function(x) diff(log(x)) * 100)
dates <- data$Date[-1]
X <- list("Log-returns" = rets, "Absolute log-returns" = abs(rets))

cat("\n== Merged data ==\n")
cat(sprintf("Dates with the five prices: %d (%s to %s); returns: n = %d\n",
            nrow(data), min(data$Date), max(data$Date), nrow(rets)))
cat("\nCalendar days between consecutive retained dates (number of returns):\n")
print(table(as.numeric(diff(data$Date))))

cat("\n== BTC ==\n")
cat(sprintf("Price on the first/last retained date: %.2f / %.2f USD; maximum over retained dates: %.2f USD\n",
            data$BTC[1], data$BTC[nrow(data)], max(data$BTC)))
cat(sprintf("Log-returns with |X| > 20: %d\n", sum(abs(rets[, "BTC"]) > 20)))

cat("\n== Contemporaneous correlations ==\n")
for (k in names(X)) { cat("\n", k, ":\n", sep = ""); print(round(cor(X[[k]]), 3)) }

# ----- 3. Summary statistics (Table tab:app-desc) -----
skewness <- function(x) mean((x - mean(x))^3) / sd(x)^3
kurtosis <- function(x) mean((x - mean(x))^4) / mean((x - mean(x))^2)^2
describe <- function(x) c(
  Mean = mean(x), SD = sd(x), Min = min(x), Max = max(x),
  Skewness = skewness(x), Kurtosis = kurtosis(x),
  "ACF(1)" = acf(x, lag.max = 1, plot = FALSE)$acf[2]
)
desc <- lapply(X, function(x) data.frame(Series = series_names, t(apply(x, 2, describe)),
                                         check.names = FALSE, row.names = NULL))
cat("\n== Summary statistics ==\n"); print(desc, digits = 4)
write.table(do.call(rbind, Map(cbind, Transformation = names(desc), desc)),
            "tables/application_descriptive.csv", sep = ";", row.names = FALSE)
writeLines(latex_panels(
  setNames(desc, c("Panel A: log-returns", "Panel B: absolute log-returns")),
  header = c("Series", "{Mean}", "{SD}", "{Min}", "{Max}", "{Skewness}", "{Kurtosis}", "{ACF(1)}")
), "tables/application_descriptive_paper.tex")

# ----- 4. Phillips-Perron unit-root test (justifies nu = 0) -----
# tseries::pp.test reports p-values interpolated from a table and
# truncated to [0.01, 0.99]; "0.01" therefore means p < 0.01.
pp <- do.call(rbind, lapply(names(X), function(k) do.call(rbind, lapply(series_names, function(s) {
  tt <- suppressWarnings(pp.test(X[[k]][, s], alternative = "stationary", type = "Z(alpha)", lshort = TRUE))
  data.frame(Transformation = k, Series = s, Statistic = unname(tt$statistic),
             Lag = unname(tt$parameter), p.value = tt$p.value)
}))))
cat("\n== Phillips-Perron test (H0: unit root) ==\n"); print(pp, digits = 4)
write.table(pp, "tables/application_pp_test.csv", sep = ";", row.names = FALSE)
print(xtable::xtable(pp, digits = 3), file = "tables/application_pp_test.tex", include.rownames = FALSE)

sink()

# ----- 5. Figure: the series over time (fig:app-series) -----
df <- do.call(rbind, lapply(names(X), function(k)
  data.frame(Date = rep(dates, length(series_names)),
             Series = factor(rep(series_names, each = length(dates)), levels = series_names),
             value = as.vector(X[[k]]), type = factor(k, levels = names(X)))))
p <- ggplot(df, aes(x = Date, y = value, color = type)) +
  geom_line(linewidth = 0.25) +
  facet_grid(Series ~ type, scales = "free_y") +
  scale_color_manual(values = c(col_ret, col_abs), guide = "none") +
  labs(x = NULL, y = NULL) +
  overlay_theme
ggsave("figures/application_series.pdf", p, width = 11, height = 8)

# ----- 6. Figure: scatter plot matrix of the log-returns -----
p_sc <- ggplot(as.data.frame(rets), aes(x = .panel_x, y = .panel_y)) +
  geom_point(alpha = 0.2, shape = 16, size = 0.5, color = col_ret) +
  geom_autodensity(fill = col_ret, alpha = 0.3, color = NA) +
  facet_matrix(vars(everything()), layer.diag = 2) +
  labs(x = NULL, y = NULL) +
  overlay_theme
ggsave("figures/application_scatter.pdf", p_sc, width = 9, height = 9)
