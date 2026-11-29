### Anaylsis of PEM tree with a lognormal baseline and comparison with a weibull AFT tree
source("simulation_batchtools/analysis/analysis_helpers.R")

run_id <- "pemtree_covariate_lognormal_v2"
results_dir <- results_path(run_id)
plots_dir <- file.path(results_dir, "figures")

res <- load_results(run_id)
mark_valid(res)

## 1. Checks
invalid_jobs <- res[, .(n_invalid = sum(!valid), share_invalid = mean(!valid)),
  by = c("n", "delta", "censoring_rate", "model")
][n_invalid > 0]
invalid_jobs
censoring_check <- check_censoring(res, by = c("n", "delta", "censoring_rate", "model"))
censoring_check

## 2. Type I error
summary_h0 <- summarise_rejection(
  res[delta == 0 & valid == TRUE],
  by = c("n", "delta", "censoring_rate", "model")
)
summary_h0

p_type1 <- plot_rejection_by_censoring(
  summary_h0,
  group = "n",
  facet = facet_thesis(rows = "model")
)
p_type1

# Plot p value ecdf
censoring_plot <- 0.5
p_ecdf <- plot_pvalue_ecdf(
  res[delta == 0 & valid == TRUE & censoring_rate == censoring_plot],
  group = "n",
  facet = facet_thesis(rows = "model")
)
p_ecdf

## 2. Power analysis
summary_power <- summarise_rejection(
  res[delta > 0 & valid == TRUE],
  by = c("n", "delta", "censoring_rate", "model")
)
summary_power

# Power curves over delta (delta = 0 is the type I error)
power_curves_data <- rbind(
  copy(summary_h0)[, delta := 0],
  summary_power,
  use.names = TRUE
)
power_curve <- plot_power_curve(
  power_curves_data,
  facet = facet_thesis(rows = "model", cols = "censoring_rate"),
  x_breaks = seq(0, 1, by = 0.25)
)

delta <- seq(0.25, 1, by = 0.25)
power_plots <- lapply(delta, function(d) {
  plot_rejection_by_censoring(
    data = summary_power[delta == d],
    group = "n",
    facet = facet_thesis(rows = "model"),
    y_max = 1,
    ref_line = NULL
  )
})
names(power_plots) <- paste0("power_delta_", delta)
power_plots$power_delta_0.5

## 3. Split point analysis
tau_hat_data <- res[valid == TRUE & split == TRUE]
summary_split_point <- summarise_split_points(
  tau_hat_data,
  truth = 0, within = 0.1,
  by = c("n", "censoring_rate", "delta", "model")
)

# Plot split points as boxplot
censoring_plot <- 0.5
p_box <- plot_split_points_box(
  tau_hat_data[censoring_rate == censoring_plot & delta > 0],
  truth = 0,
  facet = facet_thesis(rows = "model"),
  y_limits = c(-1, 1), y_breaks = seq(-1, 1, by = 0.5)
)
p_box

## 4. Save tables and plots
## 4. Save tables and plots
save_tables(
  list(
    invalid_jobs = invalid_jobs,
    censoring_check = censoring_check,
    summary_h0 = summary_h0,
    summary_power = summary_power,
    summary_split_point = summary_split_point
  ),
  results_dir
)

save_plot(p_type1, "type1_error", plot_dir, width = 8, height = 4.5)
save_plot(p_ecdf, paste0("p_value_ecdf_cens", 100 * censoring_plot), plot_dir)
save_plot(power_curve, "power_curves", plot_dir, width = 10, height = 6.5)
save_plot(p_box, paste0("split_points_boxplot_cens", 100 * censoring_plot), plot_dir, width = 10, height = 6.5)

# Liste: der Name jedes Elements wird zum Dateinamen
for (nm in names(power_plots)) {
  save_plot(power_plots[[nm]], nm, plot_dir, width = 8, height = 4.5)
}
