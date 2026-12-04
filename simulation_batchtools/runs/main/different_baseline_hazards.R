### Simulation study that investigates whether the PEM tree
### can detect different baseline hazards in subgroups
# No use of batchtools here
source("setup.R")
source("R/pemtree_splines.R")
source("R/sim_surv.R")

### Helper functions -----------------------------------

# Baseline functions (log)
baseline_z0 <- function(t) log(1.5) + log(0.05) + 0.5 * log(t)
baseline_z1 <- function(t) log(0.3) + log(t) - t / 2

# Function that simulates the data
sim_baselines <- function(n, lambda_c, scenario = c("null", "alternative")) {
  scenario <- match.arg(scenario)
  z <- rbinom(n, size = 1, prob = 0.5)
  bz1 <- if (scenario == "null") baseline_z0 else function(t) 0.5 * baseline_z0(t) + 0.5 * baseline_z1(t)
  sim_surv(
    formula = ~ ifelse(z == 1, bz1(t), baseline_z0(t)),
    data = data.frame(z = factor(z), id = seq_len(n)),
    admin_time = 10,
    lambda_c = lambda_c
  )
}

# Helper function to fit Weibull AFT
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

# Function that fits the trees
fit_models <- function(data, alpha = 0.05, min_events = 20) {
  fits <- vector("list", 2)
  fits[[1]] <- tryCatch(
    pemtree(
      formula = Surv(time, status) ~ bs(tend, df = 6) + offset(offset) | z,
      data = data,
      alpha = alpha,
      min_events = min_events,
      maxdepth = 2
    )$tree,
    error = function(e) e
  )

  fits[[2]] <- tryCatch(
    mob(
      formula = Surv(time, status) ~ 1 | z,
      data = data,
      fit = make_wbreg_fit(min_events = min_events),
      control = mob_control(
        alpha = alpha,
        maxdepth = 2
      )
    ),
    error = function(e) e
  )

  fits
}

summarise_fits <- function(fit, model) {
  if (inherits(fit, "error")) {
    return(data.table(
      model = model, split = NA, p_root = NA_real_, error = conditionMessage(fit)
    ))
  }

  root <- node_party(fit)
  split <- !is.terminal(root)
  p <- info_node(root)$p.value

  data.table(
    model = model, split = split,
    p_root = if (length(p) == 1) unname(p) else NA_real_,
    error = NA_character_
  )
}

# Helper function that runs one simulation
run_one <- function(id, n, scenario, lambda_c, seed) {
  set.seed(seed)
  sim_data <- sim_baselines(n, lambda_c = lambda_c, scenario = scenario)
  fits <- fit_models(sim_data)
  out <- rbindlist(Map(summarise_fits, fits, c("pemtree", "weibull_aft")))
  cbind(
    id = id, n = n, scenario = scenario, lambda_c = lambda_c, seed = seed, out
  )
}


### Calibrate censoring -----------------------------
run_id <- "different_baseline_hazards_v1"
n_calibration <- 10000
censoring_rate <- 0.5
set.seed(412)
calib <- rbindlist(lapply(c("null", "alternative"), function(s) {
  df <- sim_baselines(n_calibration, lambda_c = 0, scenario = s)
  event_times <- data.frame(eventtime = df$time)
  data.table(scenario = s, lambda_c = calibrate_censoring(event_times, censoring_rate, 10))
}))

### Run simulation ---------------------------------------------
design <- CJ(
  n = c(250, 500),
  scenario = c("null", "alternative"),
  id = seq_len(1000)
)
design <- calib[design, on = "scenario"]

design$seed <- 512 + seq_len(nrow(design))
res <- vector("list", length = nrow(design))

for (i in seq_len(nrow(design))) {
  cat("\nRunning simulation ", i, "\n")
  args <- design[i, ]
  res[[i]] <- do.call(run_one, args)
}

# Save results
res_dir <- file.path("simulation_batchtools/results/main", run_id)
dir.create(res_dir, recursive = TRUE, showWarnings = FALSE)
res_dt <- rbindlist(res)
saveRDS(res_dt, file = file.path(res_dir, "job_results.rds"))
