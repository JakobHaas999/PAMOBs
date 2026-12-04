### Analysis of palmtree/pemtree/Weibull AFT run
source("simulation_batchtools/analysis/analysis_helpers.R")

run_id <- "palmtree_weibull_aft_comparison_v1"
results_dir <- results_path(run_id)
plot_dir <- file.path(results_dir, "figures")
grouping_cols <- c("scenario", "delta", "censoring_rate", "n", "model")

res <- load_results(run_id)
setnames(res, "method", "model")
res[model == "aft_tree", model := "weibull_aft"]
mark_valid(res)

## 0. Checks
invalid_jobs <- res[,
  .(n_invalid = sum(!valid), share_invalid = mean(!valid)),
  by = grouping_cols
][n_invalid > 0]
invalid_jobs

## 1. Type I error analysis
summary_h0 <- summarise_rejection(
  res[delta == 0 & valid == TRUE],
  by = grouping_cols
)
summary_h0

p_type1 <- plot_rejection_by_censoring(
  summary_h0,
  group = "n",
  facet = facet_thesis(rows = "model", cols = "scenario")
)
p_type1

## 2. Power analysis
summary_power <- summarise_rejection(
  res[delta > 0 & valid == TRUE],
  by = grouping_cols
)
summary_power

# Plot power
p_power <- ggplot(
  summary_power[delta == 0.5],
  aes(x = model, y = split_rate, colour = factor(n), shape = factor(n))
) +
  geom_pointrange(
    aes(ymin = ci_lower, ymax = ci_upper),
    position = position_dodge(width = 0.4)
  ) +
  scale_x_discrete(labels = labels_tree_model) +
  scale_y_continuous(limits = c(0, 1), labels = scales::label_percent(accuracy = 1)) +
  scale_n(c("colour", "shape")) +
  facet_thesis(cols = "scenario") +
  labs(x = NULL, y = "Rejection rate") +
  theme_thesis()

p_power

## Save tables and plots
save_tables(
  list(
    invalid_jobs = invalid_jobs,
    summary_h0 = summary_h0,
    summary_power = summary_power
  ),
  results_dir
)

save_plot(p_type1, "type1_error", plot_dir, width = 8, height = 7)
save_plot(p_power, "power_delta05", plot_dir, width = 8, height = 4)

## Tabel for appendix
rej <- rbind(summary_h0, summary_power)
tab <- dcast(rej, scenario + n + model ~ delta, value.var = "split_rate")
setnames(tab, c("0", "0.5", "1"), c("rej_0", "rej_05", "rej_1"))

tab[, scenario := factor(scenario,
  levels = c("weibull", "lognormal"),
  labels = c("Weibull", "Log-normal")
)]
tab[, model := factor(model,
  levels = c("pemtree", "palmtree", "weibull_aft"),
  labels = c("PEM tree", "PALM tree", "Weibull AFT tree")
)]
setorder(tab, scenario, n, model)
tab

pct <- function(x) sprintf("%.1f", 100 * x)
tab[, `:=`(
  rej_0 = pct(rej_0),
  rej_05 = pct(rej_05),
  rej_1 = pct(rej_1)
)]
tab[, `:=`(scenario = as.character(scenario), n = as.character(n))]
tab[, n := fifelse(duplicated(paste(scenario, n)), "", n)]
tab[, scenario := fifelse(duplicated(scenario), "", scenario)]

tab_tex <- knitr::kable(
  tab,
  format = "latex", booktabs = TRUE, escape = FALSE, align = "llrrr",
  col.names = c(
    "Baseline", "$n$", "Model",
    "$\\delta = 0$", "$\\delta = 0.5$", "$\\delta = 1$"
  ),
  caption = "Rejection rates (in \\%) of the PEM tree, the PALM tree and the Weibull AFT tree (50\\% censoring). For $\\delta = 0$, the rejection rate is the type I error rate.",
  label = "palmtree"
)
tab_tex
