### Application of exposure-scaled PEM tree on coal data
source("setup.R")
source("R/pemtree_exact.R")

# Load data
coal <- boot::coal
head(coal)

# Ped transformation
ev <- sort(coal$date) - 1851
coal_ped <- data.frame(
  tend = ev,
  ped_status = 1
)
coal_ped <- aggregate(ped_status ~ tend, data = coal_ped, FUN = sum)
coal_ped$tstart <- c(0, coal_ped$tend[-nrow(coal_ped)])
coal_ped$offset <- log(coal_ped$tend - coal_ped$tstart)

# Fit exposure-s aled PEM tree
fit_pem_es <- pem_tree(
  ped = coal_ped,
  alpha = 0.05,
  pi0 = 0.05,
  R = 1e4,
  minevents = 10,
  maxdepth = Inf
)

# Fit PAM as comparison model
fit_pam <- gam(
  formula = ped_status ~ s(tend, bs = "ps"),
  family = poisson(link = "log"),
  offset = offset,
  data = coal_ped,
  method = "REML"
)

# Fit a PAM tree
make_coal_pam_fit <- function(ped, df, min_events) {
  force(ped)
  force(df)
  force(min_events)
  cf_names <- c("(Intercept)", paste0("bs", seq_len(df)))

  function(y, x = NULL, start = NULL, weights = NULL, offset = NULL, ..., estfun = FALSE, object = FALSE) {
    invalid <- list(
      coefficients = setNames(numeric(df + 1), cf_names),
      objfun = Inf,
      estfun = NULL,
      object = NULL
    )

    node_data <- ped[as.integer(y), , drop = FALSE]
    if (sum(node_data$ped_status) < min_events) {
      return(invalid)
    }

    fit <- tryCatch(
      suppressWarnings(glm(
        ped_status ~ bs(tend, df = 4) + offset(offset),
        family = poisson(),
        data = node_data
      )),
      error = function(e) NULL
    )

    if (is.null(fit) || !fit$converged || any(!is.finite(coef(fit)))) {
      return(invalid)
    }

    list(
      coefficients = setNames(coef(fit), cf_names),
      objfun = -as.numeric(logLik(fit)),
      estfun = if (estfun) sandwich::estfun(fit) else NULL,
      object = if (object) fit else NULL
    )
  }
}


# # Compare models as plot
#
# # Predictions of PAM
# nd <- data.frame(tend = seq(0, max(coal_ped$tend), length.out = 500))
# pred_pam <- predict(fit_pam, newdata = nd, se.fit = TRUE)
# nd$rate <- exp(pred_pam$fit)
# lower <- exp(pred_pam$fit - 1.96 * pred_pam$se.fit)
# upper <- exp(pred_pam$fit + 1.96 * pred_pam$se.fit)
# nd$year <- nd$tend + 1851
#
# # Predictions of exposure-scaled PEM tree
# terminal <- fit_pem_es[fit_pem_es$terminal, ]
# steps <- data.frame(
#   year = c(terminal$from, terminal$to[length(terminal$to)]) + 1851,
#   lambda = c(terminal$lambda, terminal$lambda[length(terminal$lambda)])
# )
#
# coal_plot <- ggplot() +
#   geom_ribbon(data = nd, aes(x = year, ymin = lower, ymax = upper), alpha = 0.25) +
#   geom_line(data = nd, aes(x = year, y = rate, linetype = "PAM")) +
#   geom_step(data = steps, aes(x = year, y = lambda, linetype = "Exposure-scaled PEM tree")) +
#   labs(x = "Year", y = "Disasters per year", linetype = NULL) +
#   theme_bw() +
#   theme(legend.position = "top")
#
# print(coal_plot)
