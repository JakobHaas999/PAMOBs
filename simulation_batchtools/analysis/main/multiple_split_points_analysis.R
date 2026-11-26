### Analysis: Multiple split points in a piecewise constant hazard (exposure-scaled PEM tree)
source("simulation_batchtools/analysis/analysis_helpers.R")

run_id <- "multiple_split_points_v1"
results_dir <- results_path(run_id)
plot_dir <- file.path(results_dir, "figures")
n_rep <- 1000
margin <- 0.5

res <- load_results(run_id)
res <- res[model == "pemtree_es"]
res[, valid := is.na(error)]
res[, scenario := factor(scenario, levels = c("stair", "up_and_down", "three_splits"))]

truth <- data.table(
  scenario = factor(
    c("stair", "stair", "up_and_down", "up_and_down", "three_splits", "three_splits", "three_splits"),
    levels = levels(res$scenario)
  ),
  k = c(1, 2, 1, 2, 1, 2, 3),
  tau = c(1.5, 3.5, 1.5, 3.5, 1, 2.5, 4)
)
truth_n <- truth[, .(n_true = .N), by = "scenario"]

## 0. True hazards
beta0 <- -2
admin_time <- 10
scenarios <- list(
  stair = list(tau = c(1.5, 3.5), delta = rep(0.5, 2)),
  up_and_down = list(tau = c(1.5, 3.5), delta = c(0.5, -0.5)),
  three_splits = list(tau = c(1, 2.5, 4), delta = c(0.6, -0.4, 0.5))
)
true_hazard <- data.table::rbindlist(lapply(names(scenarios), function(s) {
  sc <- scenarios[[s]]
  log_hazard <- beta0 + cumsum(c(0, sc$delta))
  data.table::data.table(
    scenario = s,
    t = c(0, sc$tau, admin_time),
    hazard = exp(c(log_hazard, tail(log_hazard, 1)))
  )
}))
true_hazard[, scenario := factor(scenario, levels = levels(res$scenario))]
p_hazard <- ggplot(true_hazard, aes(t, hazard)) +
  geom_vline(data = truth, aes(xintercept = tau), linetype = "dashed", colour = "grey45", linewidth = 0.5) +
  geom_step(linewidth = 0.8, colour = pal_n[["1000"]]) +
  facet_thesis(cols = "scenario") +
  scale_x_continuous(breaks = seq(0, admin_time, by = 2)) +
  scale_y_continuous(limits = c(0, NA)) +
  labs(x = "Time t", y = expression("Hazard " * lambda(t))) +
  theme_thesis()
p_hazard

## 1. Checks
invalid_jobs <- res[valid == FALSE, .N, by = c("scenario", "n", "censoring_rate")]
invalid_jobs
censoring_check <- check_censoring(res, by = c("scenario", "n", "censoring_rate"))
censoring_check

valid_res <- merge(res[valid == TRUE], truth_n, by = "scenario")

## 2. Number of detected split points
count_tab <- valid_res[
  , n_cat := factor(pmin(4, n_splits), levels = 0:4, labels = c("0", "1", "2", "3", "4+"))
][, .N, by = c("scenario", "n", "n_cat")]
count_tab[, share := N / sum(N), by = c("scenario", "n")]

count_summary <- valid_res[, .(
  correct = mean(n_splits == n_true),
  under = mean(n_splits < n_true),
  over = mean(n_splits > n_true),
  mean_abs_error = mean(abs(n_splits - n_true))
), by = c("scenario", "n")][order(scenario, n)]
count_summary

p_count <- ggplot(count_tab, aes(n_cat, share, fill = factor(n, levels = names(pal_n)))) +
  geom_col(position = position_dodge(width = 0.8, preserve = "single"), width = 0.75) +
  geom_vline(
    data = truth_n,
    aes(xintercept = n_true + 1),
    linetype = "dashed",
    colour = "grey45",
    linewidth = 0.5
  ) +
  facet_thesis(cols = "scenario") +
  scale_n("fill") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(
    x = "Number of detected change points",
    y = "Share of replications"
  ) +
  theme_thesis(discrete_x = TRUE)
p_count

## 3. Recall: share of replications with a split within +- margin of each true break
recall <- merge(
  valid_res[, .(job.id, scenario, n, split_points)],
  truth,
  by = "scenario",
  allow.cartesian = TRUE
)
recall[, hit := mapply(function(s, t) any(abs(s - t) <= margin), split_points, tau)]
recall_tab <- recall[, .(recall = mean(hit)), by = c("scenario", "n", "k", "tau")][order(scenario, n, k)]
recall_tab

p_recall <- ggplot(recall_tab, aes(factor(tau), recall, fill = factor(n, levels = names(pal_n)))) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75) +
  facet_thesis(cols = "scenario", scales = "free_x", space = "free_x") +
  scale_n("fill") +
  scale_y_continuous(labels = scales::percent, limits = c(0, 1)) +
  labs(
    x = expression("True change point " * tau[k]), y = "Recall",
    subtitle = paste0("Share of replications with a detected split within +-", margin, " of the true break")
  ) +
  theme_thesis(discrete_x = TRUE)
p_recall

## 4. Precision: share of detected spits within +- margin of any true break
splits <- valid_res[, .(split_point = unlist(split_points)), by = c("job.id", "scenario", "n")]
splits <- merge(splits, truth, by = "scenario", allow.cartesian = TRUE)[
  , .(dist = min(abs(split_point - tau))),
  by = .(job.id, scenario, n, split_point)
]
splits[, true_hit := dist <= margin]

precision_tab <- splits[, .(
  n_detected = .N,
  precision = mean(true_hit),
  false_per_rep = sum(!true_hit) / n_rep
), by = c("scenario", "n")][order(scenario, n)]
precision_tab

## 5. Location of all detected split points
p_location <- ggplot(splits[n == 1000], aes(split_point, fill = true_hit)) +
  geom_histogram(aes(y = after_stat(count / n_rep)), binwidth = 0.1, boundary = 0) +
  geom_vline(data = truth, aes(xintercept = tau), linetype = "dashed", colour = "grey45") +
  facet_thesis(cols = "scenario") +
  scale_fill_manual(
    values = c("TRUE" = pal_n[["500"]], "FALSE" = "grey65"),
    labels = c("TRUE" = paste0("Within +-", margin, " of a true break"), "FALSE" = "Other"),
    name = NULL
  ) +
  scale_x_continuous(breaks = 0:10) +
  coord_cartesian(xlim = c(0, 10)) +
  labs(
    x = "Detected change point", y = "Detections per replication"
  ) +
  theme_thesis()
p_location

## 6. Save
save_plot(p_hazard, "true_hazards", plot_dir, width = 9, height = 3.5)
save_plot(p_count, "number_of_change_points", plot_dir, width = 9, height = 4)
save_plot(p_recall, "recall", plot_dir, width = 9, height = 4)
save_plot(p_location, "split_point_location", plot_dir, width = 9, height = 4)

save_tables(
  list(
    invalid_jobs = invalid_jobs,
    censoring_check = censoring_check,
    count_summary = count_summary,
    recall = recall_tab,
    precision = precision_tab
  ),
  file.path(results_dir, "tables")
)
