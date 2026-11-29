### Application of tumor data on pemtree
### setup
source("setup.R")
source("R/pemtree_splines.R")

# Load data
d <- as.data.frame(tumor)

# ----- PEM tree -----
fit_pem <- pemtree(
  Surv(days, status) ~ bs(tend, df = 4) + complications + offset(offset) |
    age + sex + charlson_score + transfusion + metastases + resection,
  data = d, cut = seq(0, 3810, by = 30), min_events = 20, alpha = 0.05
)

tr <- fit_pem$tree
plot(tr)


# ----- Weibull AFT tree -----
# Fit function for MOB
make_wbreg_fit <- function(min_events) {
  force(min_events)
  function(x, y, start = NULL, weights = NULL, offset = NULL, ..., estfun = FALSE, object = FALSE) {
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
fit_aft <- mob(
  Surv(days, status) ~ complications |
    age + sex + charlson_score + transfusion + metastases + resection,
  data = d, fit = make_wbreg_fit(min_events = 20),
  control = mob_control(alpha = 0.05)
)
plot(fit_aft)
