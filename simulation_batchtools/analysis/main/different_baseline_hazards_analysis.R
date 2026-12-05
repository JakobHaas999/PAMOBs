### Analysis script for different baseline hazards
source("simulation_batchtools/analysis/analysis_helpers.R")

run_id <- "different_baseline_hazards_v1"
results_dir <- results_path(run_id)
plot_dir <- file.path(results_dir, "figures")

results <- load_results(run_id)
mark_valid(results)

# Plot the two baselines
baseline_z0 <- function(t) log(1.5) + log(0.05) + 0.5 * log(t)
baseline_z1 <- function(t) log(0.3) + log(t) - t / 2
mix_z1 <- function(t) 0.5 * baseline_z0(t) + 0.5 * baseline_z1(t)

t_grid <- seq(0.01, 10, by = 0.01)
plot_data <- data.table(
  t = t_grid,
  z0 = exp(baseline_z0(t_grid)),
  z1 = exp(mix_z1(t_grid))
)
plot_data_long <- melt(
  data = plot_data,
  id.vars = "t",
  variable.name = "group",
  value.name = "hazard"
)

p_hazards <- ggplot(plot_data_long, aes(x = t, y = hazard, linetype = group, colour = group)) +
  geom_line(linewidth = 0.7) +
  scale_colour_manual(
    values = c(z0 = "grey20", z1 = "#D55E00"),
    labels = c(z0 = "z = 0 (both scenarios)", z1 = "z = 1 (alternative)"),
    name = NULL
  ) +
  scale_linetype_manual(
    values = c(z0 = "solid", z1 = "dashed"),
    labels = c(z0 = "z = 0 (both scenarios)", z1 = "z = 1 (alternative)"),
    name = NULL
  ) +
  scale_x_continuous(breaks = seq(0, 10, by = 2)) +
  labs(x = "t", y = expression(lambda(t))) +
  theme_thesis() +
  theme(legend.position = "top")

# Plot fitted trees for alternative scenarios
set.seed(1609)
lambda_c <- results[scenario == "alternative"]$lambda_c[[1]]
z <- rbinom(n = 1000, size = 1, prob = 0.5)


#### Analysis of simulation study
## 0. Checks
invalid_jobs <- results[, .(share_invalid = mean(!valid), n_invalid = sum(!valid)),
  by = c("n", "scenario")
][n_invalid > 0]
invalid_jobs

## 1. Type I error
summary_h0 <- summarise_rejection(
  data = results[scenario == "null"],
  by = c("n", "model")
)
summary_h0

p_type1 <- plot_rejection_by_censoring(
  data = summary_h0,
  group = "n",
  facet = facet_thesis(rows = "model")
)
p_type1

## 2. Power analysis
summary_power <- summarise_rejection(
  data = results[scenario == "alternative"],
  by = c("n", "model")
)
summary_power

p_power <- plot_rejection_by_censoring(
  data = summary_power,
  group = "n",
  facet = facet_thesis("model")
)
p_power

save_tables(
  list(invalid_jobs = invalid_jobs, summary_h0 = summary_h0, summary_power = summary_power),
  file.path(results_dir, "tables")
)

save_plot(p_hazards, "baseline_hazards", plot_dir, width = 8, height = 4)
save_plot(p_type1, "type1_error", plot_dir, width = 8, height = 6)
save_plot(p_power, "power", plot_dir, width = 8, height = 6)

## Table for appendix
# rej <- summarise_rejection(results[valid == TRUE], by = c("scenario", "n", "model"))
#
# pct <- function(x) sprintf("%.1f", 100 * x)
# rej[, cell := paste0(pct(split_rate), " [", pct(ci_lower), ", ", pct(ci_upper), "]")]
#
# tab <- dcast(rej, n + model ~ scenario, value.var = "cell")
#
# tab[, model := factor(model,
#                       levels = c("pemtree", "weibull_aft"),
#                       labels = c("PEM tree", "Weibull AFT tree")
# )]
# setorder(tab, n, model)
# tab[, n := as.character(n)]
# tab[, n := fifelse(duplicated(n), "", n)]
#
# tab_tex <- knitr::kable(
#   tab[, .(n, model, null, alternative)],
#   format = "latex", booktabs = TRUE, escape = FALSE, align = "llcc",
#   col.names = c("$n$", "Model", "Null scenario", "Alternative scenario"),
#   caption = "Rejection rates (in \\%) with 95\\% Clopper--Pearson intervals of the PEM tree and the Weibull AFT tree for different baseline hazards in the subgroups (50\\% censoring). In the null scenario, the rejection rate is the type I error rate.",
#   label = "baseline_hazards"
# )
# tab_tex
