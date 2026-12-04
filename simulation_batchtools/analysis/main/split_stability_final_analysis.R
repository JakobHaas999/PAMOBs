### Analysis of split stability results
source("simulation_batchtools/analysis/analysis_helpers.R")

run_id <- "split_stability_final_v1"
results_dir <- results_path(run_id)
plot_dir <- file.path(results_dir, "figures")

res <- load_results(run_id)
part_a <- res[keep_all == TRUE]
part_b <- res[keep_all == FALSE]

## Part a
stability <- part_a[,
  {
    sp <- split_point[split %in% TRUE]
    .(
      k = length(sp), full_point = full_split_point[1], median = median(sp),
      lower = quantile(sp, 0.025), upper = quantile(sp, 0.975)
    )
  },
  by = c("setting", "delta", "censoring_rate")
]

plot_stability_hist <- function(data, summary, truth, binwidth, x_lab, x_limits) {
  lines <- rbind(
    summary[, .(delta, censoring_rate, line = "Median", value = median)],
    summary[, .(delta, censoring_rate, line = "2.5% / 97.5% quantile", value = lower)],
    summary[, .(delta, censoring_rate, line = "2.5% / 97.5% quantile", value = upper)],
    summary[, .(delta, censoring_rate, line = "True split point", value = truth)]
  )
  lines[, line := factor(line, levels = c("True split point", "Median", "2.5% / 97.5% quantile"))]

  ggplot(data[split %in% TRUE], aes(split_point)) +
    geom_histogram(binwidth = binwidth, center = 0, fill = "grey75", colour = "white", linewidth = 0.2) +
    geom_vline(data = lines, aes(xintercept = value, linetype = line, colour = line), linewidth = 0.6) +
    scale_linetype_manual(
      values = c("True split point" = "dashed", "Median" = "solid", "2.5% / 97.5% quantile" = "dotted"),
      name = NULL
    ) +
    scale_colour_manual(
      values = c("True split point" = "grey30", "Median" = pal_n[["500"]], "2.5% / 97.5% quantile" = pal_n[["500"]]),
      name = NULL
    ) +
    coord_cartesian(xlim = x_limits) +
    labs(x = x_lab, y = "Number of subsamples") +
    theme_thesis()
}

delta_plot <- 0.5
censoring_plot <- 0.5
hist_covariate <- plot_stability_hist(
  data = part_a[delta == delta_plot & setting == "covariate" & censoring_rate == censoring_plot],
  summary = stability[delta == delta_plot & setting == "covariate" & censoring_rate == censoring_plot],
  truth = 0,
  binwidth = 0.05,
  x_lab = "Split point in z",
  x_limits = c(-1, 1)
)
hist_covariate

hist_time <- plot_stability_hist(
  data = part_a[delta == delta_plot & setting == "pch" & censoring_rate == censoring_plot],
  summary = stability[delta == delta_plot & setting == "pch" & censoring_rate == censoring_plot],
  truth = 3,
  binwidth = 0.1,
  x_lab = "Split point in t",
  x_limits = c(0, 6)
)
hist_time

save_plot(hist_covariate, "stability_hist_covariate", plot_dir, width = 6.5, height = 2.8)
save_plot(hist_time, "stability_hist_time", plot_dir, width = 6.5, height = 2.8)

## Part b
part_b[, covered := covered %in% TRUE]

coverage <- summarise_rejection(part_b, by = c("setting", "delta"), split_col = "covered")
setnames(coverage, c("n_splits", "split_rate"), c("n_covered", "coverage"))

widths <- part_b[, .(
  median_width = median(width, na.rm = TRUE),
  mean_split_rate = mean(split_rate),
  share_few_splits = mean(n_split < 100)
), by = c("setting", "delta")]
widths

coverage_tab <- merge(coverage, widths, by = c("setting", "delta"))
coverage_tab

save_tables(list(coverage = coverage_tab), results_dir)
