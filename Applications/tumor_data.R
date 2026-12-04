### Application of tumor data on pemtree
### We want to find different baseline hazards
### setup
source("setup.R")
source("R/pemtree_splines.R")

# Load data
tum <- as.data.table(tumor)[, .(days, status, complications)]
head(tum)
lev <- levels(tum$complications)

# ----- 1. PEM tree -----
fit_pemtree <- pemtree(
  formula = Surv(days, status) ~ bs(tend, df = 6) + offset(offset) | complications,
  data = tum,
  min_events = 1,
  alpha = 0.05
)
tr_pem <- fit_pemtree$tree

pem <- as.data.table(int_info(fit_pemtree$ped))[,
  .(complications = factor(lev, levels = lev)),
  by = c("tstart", "tend", "intlen")
]
pem$offset <- 0
pem$loghaz <- predict(tr_pem, newdata = pem, type = "link")
setorder(pem, complications, tend)
pem[, cumhaz := cumsum(exp(loghaz) * intlen), by = "complications"]
pem_ch <- rbind(
  data.table(time = 0, cumhaz = 0, complications = factor(lev, levels = lev)),
  pem[, .(time = tend, cumhaz, complications)]
)
pem_ch$method <- "pemtree"

# ----- 2. Weibull AFT tree -----
# Helper function for Weibull regression
wbreg <- function(y, x, start = NULL, weights = NULL, offset = NULL, ...) {
  survreg(y ~ 0 + x, weights = weights, dist = "weibull")
}
tr_weibull <- mob(
  formula = Surv(days, status) ~ 1 | complications,
  data = tum,
  fit = wbreg,
  control = mob_control(alpha = 0.05)
)

nodes_wb <- nodeids(tr_weibull, terminal = TRUE)
wb_fits <- refit.modelparty(tr_weibull, node = nodes_wb)
if (length(nodes_wb) == 1) wb_fits <- list(wb_fits)
wb_par <- data.table(
  node = nodes_wb,
  mu = vapply(wb_fits, function(m) coef(m)[1], numeric(1)),
  sigma = vapply(wb_fits, function(m) m$scale, numeric(1))
)

wb_ch <- CJ(
  time = seq(0, max(tum$days), length.out = 500),
  complications = factor(lev, levels = lev)
)
wb_ch$node <- predict(tr_weibull, newdata = wb_ch, type = "node")
wb_ch <- wb_par[wb_ch, on = "node"]
wb_ch[, cumhaz := (time / exp(mu))^(1 / sigma)]
wb_ch <- wb_ch[, .(time, cumhaz, complications)]
wb_ch$method <- "Weibull-AFT-tree"

# ----- 3. Stratified Cox model -----
cox_fit <- coxph(Surv(days, status) ~ strata(complications), data = tum)
sf <- survfit(cox_fit)
cox_ch <- data.table(time = sf$time, cumhaz = sf$cumhaz, complications = factor(rep(lev, sf$strata), levels = lev))
cox_ch$method <- "Stratified-cox-model"

# Plot H(t) and S(t)
all_ch <- rbind(
  cox_ch, pem_ch, wb_ch
)
all_ch$method <- factor(all_ch$method, levels = c("Stratified-cox-model", "Weibull-AFT-tree", "pemtree"))

plot_dt <- rbind(
  all_ch[, .(time, value = cumhaz, complications, method, measure = "Cumulative hazard H(t)")],
  all_ch[, .(time, value = exp(-cumhaz), complications, method, measure = "Survival function S(t)")]
)

ggplot(mapping = aes(time, value, colour = complications, linetype = method)) +
  geom_step(data = plot_dt[method == "Stratified-cox-model"]) +
  geom_line(data = plot_dt[method != "Stratified-cox-model"], linewidth = 0.8) +
  facet_wrap(~measure, scales = "free_y") +
  scale_linetype_manual(values = c("solid", "dashed", "dotted")) +
  labs(x = "Days", y = NULL, colour = "Complications", linetype = "Method") +
  theme_bw() +
  theme(legend.position = "top")
