# load database
source("Scripts/Medi_anomaly.R")
# Standalone function: fit Richards + linear-phase harmonic to a target series (e.g. base anomaly)
fit_base_rich_harm <- function(t_vec, y_vec, b_fixed, init_params, p_val) {
  w <- 2 * pi / p_val
  df_tmp <- data.frame(
    t       = t_vec,
    y       = y_vec,
    b_fixed = b_fixed,
    c_wt    = cos(w * t_vec),
    s_wt    = sin(w * t_vec)
  )

  minpack.lm::nlsLM(
    formula = y ~ A + (K - A) / (1 + nu * exp(-b_fixed * (t - t0)))^(1 / nu) +
      alpha * c_wt + beta * s_wt,
    data    = df_tmp,
    start   = list(
      A     = init_params[["A"]],
      K     = init_params[["K"]],
      nu    = init_params[["nu"]],
      t0    = init_params[["t0"]],
      alpha = init_params[["alpha"]],
      beta  = init_params[["beta"]]
    ),
    lower   = c(A = -3, K = 0.2, nu = 0.05, t0 = min(t_vec, na.rm = TRUE), alpha = -2, beta = -2),
    upper   = c(A =  1, K = 8.0, nu = 10.0, t0 = max(t_vec, na.rm = TRUE) + 50, alpha = 2, beta = 2),
    control = minpack.lm::nls.lm.control(maxiter = 500, ftol = 1e-8, ptol = 1e-8)
  )
}

# Standalone function: extract key diagnostics from a base anomaly fit
extract_base_fit_summary <- function(fit_obj, p_val) {
  cf <- stats::coef(fit_obj)
  sm <- summary(fit_obj)

  tibble(
    period_yr = p_val,
    rss       = sum(stats::residuals(fit_obj)^2),
    sigma     = sm$sigma,
    amp_C     = sqrt(cf[["alpha"]]^2 + cf[["beta"]]^2),
    A_est     = cf[["A"]],
    K_est     = cf[["K"]],
    nu_est    = cf[["nu"]],
    t0_est    = cf[["t0"]],
    alpha_est = cf[["alpha"]],
    beta_est  = cf[["beta"]]
  )
}

# --- Run at P = 81.5 years on the base anomaly series ---
# Replace Medi_anomaly$anomaly with the exact anomaly column in Medi_anomaly if needed
df_fit<-Medi_anomaly%>%rename("t"=dt.mnth)
y_base <- Medi_anomaly$anomaly

m_base_81_5 <- fit_base_rich_harm(
  t_vec       = df_fit$t,
  y_vec       = y_base,
  b_fixed     = b_fix_1_2,
  init_params = stats::coef(m_85_1_2),
  p_val       = 81.5
)

summary(m_base_81_5)
extract_base_fit_summary(m_base_81_5, p_val = 81.5)

