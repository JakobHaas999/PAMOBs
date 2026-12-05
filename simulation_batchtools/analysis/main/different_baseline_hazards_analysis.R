### Analysis script for different baseline hazards
source("setup.R")
source("R/pemtree_splines.R")
source("R/sim_surv.R")
source("simulation_batchtools/analysis/analysis_helpers.R")


run_id <- "different_baseline_hazards_v1"
results_dir <- results_path(run_id)
plot_dir <- file.path(results_dir, "figures")

results <- load_results(run_id)
mark_valid(results)
results[, censoring_rate := 0.5]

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
# Helper function for Weibull AFT fit
make_wbreg_fit <- function(min_events) {
  function(y, x, start = NULL, weights = NULL, offset = NULL, ..., estfun = FALSE, object = FALSE) {
    invalid <- list(
      coefficients = setNames(numeric(ncol(x)), colnames(x)),
      objfun = Inf,
      estfun = NULL,
      object = NULL
    )

    if (sum(y[, "status"]) < min_events) {
      return(invalid)
    }

    fit <- tryCatch(
      suppressWarnings(survreg(y ~ 0 + x, weights = weights, dist = "weibull")),
      error = function(e) NULL
    )

    if (is.null(fit) || any(!is.finite(coef(fit)))) {
      return(invalid)
    }

    list(
      coefficients = coef(fit),
      objfun = -as.numeric(logLik(fit)),
      estfun = if (estfun) estfun(fit) else NULL,
      object = if (object) fit else NULL
    )
  }
}

set.seed(1609)
lambda_c <- results[scenario == "alternative"]$lambda_c[[1]]
split <- FALSE
while (!split) {
  z <- rbinom(n = 1000, size = 1, prob = 0.5)
  sim_data <- sim_surv(
    formula = ~ ifelse(z == 1, mix_z1(t), baseline_z0(t)),
    data = data.frame(id = seq_len(1000), z = z),
    lambda_c = lambda_c,
    admin_time = 10
  )

  fit_aft <- mob(
    Surv(time, status) ~ 1 | z,
    data = sim_data,
    fit = make_wbreg_fit(min_events = 20),
    control = mob_control(alpha = 0.05, maxdepth = 2)
  )
  root_aft <- node_party(fit_aft)
  fit_pem <- pemtree(
    Surv(time, status) ~ bs(tend, df = 6) + offset(offset) | z,
    data = sim_data,
    min_events = 20,
    alpha = 0.05,
    maxdepth = 2
  )
  root_pem <- node_party(fit_pem$tree)

  if (!is.terminal(root_aft) && !is.terminal(root_pem)) split <- TRUE
}

t_grid <- seq(
  min(fit_pem$ped$tend),
  quantile(sim_data$time[sim_data$status == 1], 0.95),
  length.out = 200
)
ids <- 2:3

aft_obj <- nodeapply(fit_aft, ids = ids, FUN = function(node) {
  info_node(node)$object
})
pem_obj <- nodeapply(fit_pem$tree, ids = ids, FUN = function(node) {
  info_node(node)$object
})

haz_weibull <- function(fit, t) {
  k <- 1 / fit$scale
  mu <- unname(coef(fit))
  k * exp(-mu * k) * t^(k - 1)
}
haz_pem <- function(fit, t) {
  predict(fit, newdata = data.frame(tend = t, offset = 0), type = "response")
}

fits <- rbindlist(lapply(seq_along(ids), function(i) {
  data.table(
    t = t_grid,
    z = c("z = 0", "z = 1")[[i]],
    pem = haz_pem(pem_obj[[i]], t_grid),
    weibull = haz_weibull(aft_obj[[i]], t_grid)
  )
}))

fits[, truth := fifelse(z == "z = 0", exp(baseline_z0(t)), exp(mix_z1(t)))]
fits_long <- melt(
  fits,
  id.vars = c("t", "z"),
  variable.name = "model",
  value.name = "hazard"
)

p_fitted <- ggplot(fits_long, aes(t, hazard, colour = model)) +
  geom_line(linewidth = 0.7) +
  facet_wrap(~z) +
  scale_color_manual(
    values = c(truth = "grey20", pem = "#0072B2", weibull = "#CC79A4"),
    labels = c(truth = "True", pem = "PEM (B-spline, df = 6)", weibull = "Weibull"),
    name = NULL
  ) +
  labs(x = "t", y = expression(lambda(t))) +
  theme_thesis() +
  theme(legend.position = "top")
p_fitted

#### Analysis of simulation study
## 0. Checks
invalid_jobs <- results[, .(share_invalid = mean(!valid), n_invalid = sum(!valid)),
  by = c("n", "scenario")
][n_invalid > 0]
invalid_jobs

## 1. Type I error
summary_h0 <- summarise_rejection(
  data = results[scenario == "null"],
  by = c("n", "model", "censoring_rate")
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
  by = c("n", "model", "censoring_rate")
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

save_plot(p_fitted, "fitted_baselines", dir = plot_dir, width = 6.5, height = 3.5)
save_plot(p_hazards, "baseline_hazards", plot_dir, width = 8, height = 4)
save_plot(p_type1, "type1_error", plot_dir, width = 8, height = 6)
save_plot(p_power, "power", plot_dir, width = 8, height = 6)
