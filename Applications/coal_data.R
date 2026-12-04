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
coal_ped <- coal_ped[, c("ped_status", "tstart", "tend", "offset")]

# Fit exposure-s aled PEM tree
fit_pem_es <- pem_tree(
  ped = coal_ped,
  alpha = 0.05,
  pi0 = 0.1,
  R = 1e4,
  minevents = 20,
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
sum(fit_pam$edf[-1])

# Compare models as plot

# Predictions of PAM
nd <- data.frame(tend = seq(0, max(coal_ped$tend), length.out = 500))
pred_pam <- predict(fit_pam, newdata = nd, se.fit = TRUE)
nd$rate <- exp(pred_pam$fit)
lower <- exp(pred_pam$fit - 1.96 * pred_pam$se.fit)
upper <- exp(pred_pam$fit + 1.96 * pred_pam$se.fit)
nd$year <- nd$tend + 1851

# Predictions of exposure-scaled PEM tree
terminal <- fit_pem_es[fit_pem_es$terminal, ]
steps <- data.frame(
  year = c(terminal$from, terminal$to[length(terminal$to)]) + 1851,
  lambda = c(terminal$lambda, terminal$lambda[length(terminal$lambda)])
)

coal_plot <- ggplot() +
  geom_ribbon(data = nd, aes(x = year, ymin = lower, ymax = upper), alpha = 0.25) +
  geom_line(data = nd, aes(x = year, y = rate, linetype = "PAM")) +
  geom_step(data = steps, aes(x = year, y = lambda, linetype = "Exposure-scaled PEM tree")) +
  labs(x = "Year", y = "Disasters per year", linetype = NULL) +
  theme_bw() +
  theme(legend.position = "top")

print(coal_plot)

# Save plot
dir.create("Applications/figures", recursive = TRUE, showWarnings = FALSE)
ggsave("Applications/figures/coal_rate.pdf", coal_plot, width = 6.5, height = 4)

# Predict specific years
years <- c(1851, 1870, 1875, 1876, 1877, 1879, 1880, 1890, 1900, 1905, 1910, 1937, 1962)
years_pred <- predict(fit_pam, newdata = data.frame(tend = years - 1851), se.fit = TRUE)
round(data.frame(
  year = years,
  rate = exp(years_pred$fit),
  lower = exp(years_pred$fit - 1.96 * years_pred$se.fit),
  upper = exp(years_pred$fit + 1.96 * years_pred$se.fit)
), 3)
