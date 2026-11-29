Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, MKL_NUM_THREADS = 1)
library("batchtools")
source("setup.R")
source("R/sim_surv.R")

# ----- 1. Design -----
run_id <- "palmtree_weibull_aft_comparison_v1"
n_rep <- 1000
beta <- 0.6
admin_time <- 10
n_calibration <- 50000
censoring_rate <- 0.5

design <- CJ(
  scenario = c("weibull", "lognormal"),
  n = c(500, 1000),
  delta = seq(0, 1, by = 0.5)
)
design[, `:=`(beta = beta, admin_time = admin_time, censoring_rate = censoring_rate)]

# ----- 2. Calibration -----
set.seed(67)
calib <- unique(design[, .(scenario, delta)])[,
  {
    log_h0 <- switch(scenario,
      lognormal = function(t) {
        dlnorm(t, meanlog = log(4), sdlog = 1.25, log = TRUE) -
          plnorm(t, meanlog = log(4), sdlog = 1.25, lower.tail = FALSE, log.p = TRUE)
      },
      weibull = function(t) {
        log(1.5) + log(0.05) + 0.5 * log(t)
      }
    )

    df <- data.frame(
      id = seq_len(n_calibration),
      x = rnorm(n_calibration),
      z = round(runif(n_calibration, min = -1, max = 1), 2)
    )

    d <- sim_surv(
      formula = ~ log_h0(t) + beta * x + delta * x * (z > 0),
      data = df,
      admin_time = admin_time,
      lambda_c = 0
    )

    event_times <- data.frame(eventtime = d$time)
    data.table(
      censoring_rate = censoring_rate,
      lambda_c = calibrate_censoring(event_times, censoring_rate, admin_time)
    )
  },
  by = c("scenario", "delta")
]
design <- merge(design, calib, by = c("scenario", "delta", "censoring_rate"))

# ----- 3. Registry -----
reg_dir <- "simulation_batchtools/registries/main"
dir.create(reg_dir, recursive = TRUE, showWarnings = FALSE)
reg <- makeExperimentRegistry(
  file.dir = file.path(reg_dir, run_id),
  seed = 98756,
  packages = c(
    "survival", "partykit", "pammtools", "splines", "simsurv",
    "Formula", "checkmate", "sandwich", "data.table", "palmtree"
  ),
  source = c("R/sim_surv.R", "R/pemtree_splines.R")
)
reg$cluster.functions <- makeClusterFunctionsMulticore(ncpus = 16)

addProblem("covariate", fun = function(data, job, scenario, n, delta, beta,
                                       admin_time, lambda_c, ...) {
  df <- data.frame(
    id = seq_len(n),
    x = rnorm(n),
    z = round(runif(n, min = -1, max = 1), 2)
  )

  log_h0 <- switch(scenario,
    lognormal = function(t) {
      dlnorm(t, meanlog = log(4), sdlog = 1.25, log = TRUE) -
        plnorm(t, meanlog = log(4), sdlog = 1.25, lower.tail = FALSE, log.p = TRUE)
    },
    weibull = function(t) {
      log(1.5) + log(0.05) + 0.5 * log(t)
    }
  )

  sim_surv(
    formula = ~ log_h0(t) + beta * x + delta * x * (z > 0),
    data = df,
    admin_time = admin_time,
    lambda_c = lambda_c
  )
})

addAlgorithm("models_fit", function(data, job, instance, cut_step,
                                    min_events, alpha, maxdepth, ...) {
  data <- instance[, c("time", "status", "x", "z")]
  fits <- vector("list", 3)

  # Helper fit function for mob
  make_wbreg_fit <- function(min_events) {
    force(min_events)
    function(y, x, start = NULL, weights = NULL, offset = NULL, ..., estfun = FALSE, object = FALSE) {
      invalid <- list(
        coefficients = setNames(numeric(ncol(x)), colnames(x)),
        objfun = Inf, estfun = NULL, object = NULL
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

  fits[[1]] <- tryCatch(
    pemtree(
      formula = Surv(time, status) ~ bs(tend, df = 6) + x + offset(offset) | z,
      data = data,
      cut = seq(0, ceiling(max(data$time)), by = cut_step),
      min_events = min_events,
      alpha = alpha,
      maxdepth = maxdepth
    ),
    error = function(e) e
  )

  fits[[2]] <- tryCatch(
    {
      ped <- as_ped(Surv(time, status) ~ x + z,
        data = data,
        cut = seq(0, ceiling(max(data$time)), by = cut_step)
      )
      ev_rate <- sum(ped$ped_status) / nrow(ped)
      palmtree(
        formula = ped_status ~ x | bs(tend, df = 6) + offset(offset) | z,
        data = ped,
        family = poisson(),
        alpha = alpha,
        maxdepth = maxdepth,
        minsize = ceiling(min_events / ev_rate)
      )
    },
    error = function(e) e
  )

  fits[[3]] <- tryCatch(
    mob(
      formula = Surv(time, status) ~ x | z,
      data = data,
      fit = make_wbreg_fit(min_events),
      control = mob_control(
        alpha = alpha,
        maxdepth = maxdepth
      )
    ),
    error = function(e) e
  )

  summarise_tree <- function(fit, method) {
    if (inherits(fit, "error")) {
      return(data.table(
        method = method, split = NA, p_root = NA_real_,
        split_point = NA_real_, error = conditionMessage(fit)
      ))
    }

    tr <- if (!is.null(fit$tree)) fit$tree else fit
    root <- node_party(tr)
    split <- !is.terminal(root)
    p <- info_node(root)$p.value
    data.table(
      method = method,
      split = split,
      p_root = if (length(p) == 1) unname(p) else NA_real_,
      split_point = if (split) breaks_split(split_node(root)) else NA_real_,
      error = NA_character_
    )
  }

  rbindlist(list(
    summarise_tree(fits[[1]], "pemtree"),
    summarise_tree(fits[[2]], "palmtree"),
    summarise_tree(fits[[3]], "aft_tree")
  ))
})

addExperiments(
  prob.designs = list(covariate = design),
  algo.designs = list(models_fit = data.table(
    cut_step = 0.1, min_events = 20, alpha = 0.05, maxdepth = Inf
  )),
  repls = n_rep
)

pars <- unwrap(getJobPars())
testJob(pars[n == 1000 & delta == 1 & scenario == "weibull"][1, job.id], external = TRUE)
testJob(pars[n == 1000 & delta == 1 & scenario == "lognormal"][1, job.id], external = TRUE)

ids <- findNotDone()
ids[, chunk := chunk(job.id, chunk.size = 25)]
submitJobs(ids)
waitForJobs()
