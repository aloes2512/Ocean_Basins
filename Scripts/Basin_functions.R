library(minpack.lm)
library(Rssa)
library(tibble)
library(purrr)
library(dplyr)

# 1. Fit simple logistic (nu = 1)
fit_logistic_step <- function(t_vec, y_vec) {
  df_tmp <- data.frame(t = t_vec, y = y_vec)

  minpack.lm::nlsLM(
    formula = y ~ A + (K - A) / (1 + exp(-B * (t - t0))),
    data    = df_tmp,
    start   = list(
      A  = min(y_vec, na.rm = TRUE),
      K  = max(y_vec, na.rm = TRUE) + 0.5,
      B  = 0.10,
      t0 = stats::median(t_vec, na.rm = TRUE)
    ),
    control = minpack.lm::nls.lm.control(maxiter = 500)
  )
}

# 2. Fit Richards with B fixed from logistic step
fit_richards_fixed_b <- function(t_vec, y_vec, b_fixed, init_log) {
  df_tmp <- data.frame(
    t       = t_vec,
    y       = y_vec,
    b_fixed = b_fixed
  )

  minpack.lm::nlsLM(
    formula = y ~ A + (K - A) / (1 + nu * exp(-b_fixed * (t - t0)))^(1 / nu),
    data    = df_tmp,
    start   = list(
      A  = init_log[["A"]],
      K  = init_log[["K"]],
      nu = 1.0,
      t0 = init_log[["t0"]]
    ),
    lower   = c(A = -3, K = 0.2, nu = 0.05, t0 = min(t_vec, na.rm = TRUE)),
    upper   = c(A =  1, K = 8.0, nu = 10.0, t0 = max(t_vec, na.rm = TRUE) + 50),
    control = minpack.lm::nls.lm.control(maxiter = 500)
  )
}

# 3. Fit Richards + linear-phase harmonic for a single period p_val (in years)
fit_rich_harm_single_p <- function(t_vec, y_vec, b_fixed, init_rich, p_val) {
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
      A     = init_rich[["A"]],
      K     = init_rich[["K"]],
      nu    = init_rich[["nu"]],
      t0    = init_rich[["t0"]],
      alpha = 0.02,
      beta  = 0.02
    ),
    lower   = c(A = -3, K = 0.2, nu = 0.05, t0 = min(t_vec, na.rm = TRUE), alpha = -2, beta = -2),
    upper   = c(A =  1, K = 8.0, nu = 10.0, t0 = max(t_vec, na.rm = TRUE) + 50, alpha = 2, beta = 2),
    control = minpack.lm::nls.lm.control(maxiter = 500, ftol = 1e-8, ptol = 1e-8)
  )
}

# 4. Summarize one fitted period model into a 1-row tibble
summarize_period_fit <- function(fit_obj, p_val) {
  if (is.null(fit_obj)) {
    return(tibble(
      period_yr = p_val,
      converged = FALSE,
      rss       = NA_real_,
      sigma     = NA_real_,
      amp_C     = NA_real_,
      K_est     = NA_real_,
      t0_est    = NA_real_
    ))
  }

  cf <- stats::coef(fit_obj)
  sm <- summary(fit_obj)

  tibble(
    period_yr = p_val,
    converged = TRUE,
    rss       = sum(stats::residuals(fit_obj)^2),
    sigma     = sm$sigma,
    amp_C     = sqrt(cf[["alpha"]]^2 + cf[["beta"]]^2),
    K_est     = cf[["K"]],
    t0_est    = cf[["t0"]]
  )
}

# 5. Sweep a period grid using purrr::map and list_rbind
scan_harmonic_periods <- function(t_vec, y_vec, b_fixed, init_rich, p_grid) {
  purrr::map(p_grid, function(p_step) {
    m_step <- tryCatch(
      fit_rich_harm_single_p(
        t_vec     = t_vec,
        y_vec     = y_vec,
        b_fixed   = b_fixed,
        init_rich = init_rich,
        p_val     = p_step
      ),
      error = function(e) NULL
    )
    summarize_period_fit(m_step, p_step)
  }) |>
    purrr::list_rbind()
}

# 6. Run trend fit -> total residual -> SSA decomposition & ESPRIT on pairs
run_basin_residual_ssa <- function(basin_df, y_trd_vec, p_target = 81.5,
                                   k_frac = 1 / 3,
                                   dom_pairs = list(Har1 = 1:2, Har2 = 3:4, Har3 = 5:6, Har4 = 7:8)) {
  t_vec <- basin_df$dt.mnth
  y_obs <- basin_df$anomaly

  m_log  <- fit_logistic_step(t_vec, y_trd_vec)
  p_log  <- stats::coef(m_log)
  b_fix  <- p_log[["B"]]

  m_rich <- fit_richards_fixed_b(t_vec, y_trd_vec, b_fix, p_log)
  p_rich <- stats::coef(m_rich)

  m_harm <- fit_rich_harm_single_p(t_vec, y_trd_vec, b_fix, p_rich, p_val = p_target)

  df_out <- basin_df |>
    dplyr::mutate(
      trd.rich    = stats::fitted(m_harm),
      total.resds = anomaly - trd.rich
    )

  n_obs <- nrow(df_out)
  k_win <- floor(n_obs * k_frac)
  s_resd <- Rssa::ssa(df_out$total.resds, L = k_win)
  w_resd <- Rssa::wcor(s_resd, groups = 1:20)
  rc_resd <- Rssa::reconstruct(s_resd, groups = dom_pairs)
  p_dom  <- Rssa::parestimate(s_resd, groups = dom_pairs, method = "esprit")

  list(
    data      = df_out,
    m_log     = m_log,
    m_rich    = m_rich,
    m_harm    = m_harm,
    s_resd    = s_resd,
    w_resd    = w_resd,
    rc_resd   = rc_resd,
    p_dom     = p_dom
  )
}
