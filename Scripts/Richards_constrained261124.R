library(minpack.lm)
Medi_anomaly<-readRDS("data/Medi_anomaly.rds")
trend.solar<-Medi_anomaly$trend.solar
# 1. Observed  maximum slope: Algebraic relation derived from
S_max <- 0.05

# 2. Define the Richards model with k algebraically bound to S_max, A, and nu
# Formula derives k = S_max * (nu + 1)^(nu + 1) / (A * nu^nu)
richards_constrained <- function(t, b, A, nu, M, S_max) {
  k_bound <- (S_max * (nu + 1)^(nu + 1)) / (A * (nu^nu))
  b + A * (1 + exp(-k_bound * (t - M)))^(-1 / nu)
}

# 3. Run nlsLM (note: k is no longer in start, lower, or upper)
nls_control <- nls.lm.control(maxiter = 1000)

fit_constrained <- nlsLM(
  anomaly ~ richards_constrained(dt.mnth, b, A, nu, M, S_max),
  data = df_anomaly,
  start = list(b = -0.15, A = 3.0, nu = 0.2, M = 1970),
  lower = c(b = -Inf, A = 1e-4, nu = 1e-4, M = 1950),
  upper = c(b =  Inf, A =  Inf, nu =  Inf, M = 2026),
  control = nls_control
)

summary(fit_constrained)

# 4. Recover the implied value of k from the fitted parameters
coefs <- coef(fit_constrained)
k_implied <- (S_max * (coefs["nu"] + 1)^(coefs["nu"] + 1)) / (coefs["A"] * (coefs["nu"]^coefs["nu"]))
print(c(k_implied = unname(k_implied)))