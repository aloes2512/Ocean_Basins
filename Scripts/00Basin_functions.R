library(minpack.lm)
library(Rssa)
library(tibble)
library(purrr)
library(dplyr)
library(splines)
# 00 import global data
##Function was developed with "projects/Ocean_Analysis.R"
import_global.ocean <- function() {
  # Load historical dataset from external project
  Global_Ocean<-readRDS("~/projects/Ocean_Analysis/data/Ocean_data_update.rds")
  sst_stack <- Global_Ocean$sst_stack%>%unwrap()
  date <- time(sst_stack)

  # Load Berkeley Earth mask and derive ocean fractions/masks
  berk_mask <- terra::rast("~/projects/Ocean_Analysis/data/Land_and_Ocean_1x1_SST_at_sea_ice.nc")$land_mask

  ocean_mask <- terra::mask(berk_mask, berk_mask < 0.1, maskvalues = FALSE)
  ocean_frac <- 1 - berk_mask

  # Calculate spatial area weights (relative to maximum equatorial cell area)
  weights_abs <- terra::cellSize(sst_stack[[1]], unit = "km")
  weights_rel <- weights_abs / terra::global(weights_abs, "max", na.rm = TRUE)[1, 1]

  # Resample and apply NA masking to match target geometry
  ocean_mask_fixed <- terra::resample(ocean_frac, sst_stack, method = "near")
  ocean_mask_na <- ocean_mask_fixed
  ocean_mask_na[ocean_mask_na == 0] <- NA
  # Return core objects as a list for downstream analysis
  rtrn=list(
    sst_stack     = sst_stack,
    date          = date,
    weights_rel   = weights_rel,
    ocean_mask_na = ocean_mask_na,
    ocean_mask_fixed = ocean_mask_fixed
  )
  return(rtrn)
}
# A. Region TS
region_ts <- function(regext, g_data = global.data) {
  sst_stack     <- terra::rotate(g_data$sst_stack)
  ocean_mask_na <- terra::rotate(g_data$ocean_mask_na)
  weights_rel   <- terra::rotate(g_data$weights_rel)

  reg_stack       <- terra::crop(sst_stack, regext)
  reg_mask        <- terra::crop(ocean_mask_na, regext)
  reg_weights_rel <- terra::crop(weights_rel, regext)

  reg_effective_weights <- reg_weights_rel * reg_mask
  reg_total_weight <- terra::global(
    reg_effective_weights,
    fun   = "sum",
    na.rm = TRUE
  )[1, 1]

  regional_ts <- terra::global(
    reg_stack * reg_effective_weights,
    fun   = "sum",
    na.rm = TRUE
  ) / reg_total_weight

  regional_ts <- as.numeric(unlist(regional_ts))

  tibble::tibble(
    dt.mnth = as.numeric(zoo::as.yearmon(terra::time(reg_stack))),
    Anomaly = regional_ts
  )
}
# B. Solar locked trend
# Region_anomaly  (example: Medi_anomaly
##extracted with skript 01Mediterranean_data.R.
## generalized with "Skripts/01Basindata.R"
# combine solar_monthly with Region_anomaly
trend_solar_locking<-function(Region_anomaly){
  library(splines)
solar_mnthly=readRDS("~/projects/Ocean_Analysis/data/S_power.rds")%>%
  mutate(SI=TSI-mean(TSI))
# anchor  at time-series solar power
## find zero crossings of Solar Irradiation SI
find_nodes <- function(x) {
  which(diff(sign(diff(x))) == 2) + 1
}
## nodes <- find_nodes(solar_mnthly$SI)
## time coordinates of zero-crossings
zero_crossing_times <- solar_mnthly$dt.mnth[find_nodes(solar_mnthly$SI)]

# 2. Fit a continuous spline locked @ exact nodes
# spline: degree = 3 creates a smooth, continuous curve through the zero-crossings
trd.Regionsolar <- lm(anomaly ~ splines::bs(dt.mnth, knots = zero_crossing_times, degree = 3),
                    data = Region_anomaly)
Region_anomaly<-Region_anomaly%>%mutate(trend.solar=predict(trd.Regionsolar),
                                        resid.solar=anomaly-trend.solar)
return(Region_anomaly)
}



# Fitting Richards with two steps
##slope B of Richards taken from independent analysis
## Fitting can be done using an added single frequency harmonic (step 3)
# 1. Fit simple logistic (nu = 1)
fit_logistic_step <- function(df) {
  df_tmp <- df%>% dplyr::select(-Anomaly)
  t_vec<-df$dt.mnth
  log.mdl=minpack.lm::nlsLM(
    formula = anomaly ~ A + (K - A) / (1 + exp(-B * (dt.mnth - t0))),
    data    = df_tmp,
    start   = list(
      A  = min(df$anomaly, na.rm = TRUE),
      K  = max(df$anomaly, na.rm = TRUE) + 0.5,
      B  = 0.10,
      t0 = stats::median(t_vec, na.rm = TRUE)
    ),
    control = minpack.lm::nls.lm.control(maxiter = 500)
  )
  return(logst.mdl=log.mdl)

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
# helper function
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
# Decomposition using Singular Spectrum analysis
# 6. SSA Run trend fit -> total residual -> SSA decomposition & ESPRIT on pairs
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

#7. GAM low pass filtering to be less dependent on margin data
gam_filter.reml=function(.x){
  df<-.x
  trd.gam<-predict(gam(anomaly ~ s(dt.mnth),method="REML",data=df))%>%unlist()
  df<-df%>%mutate(gam.reml=trd.gam)
}
## k= 40
gam_k40=function(.x){
  df<-.x
  trd.gam<-predict(gam(anomaly ~ s(dt.mnth,k=40),method="REML",data=df))%>%unlist()
  df<-df%>%mutate(gam_k40=trd.gam)
}
#________
calc_slope <- function(t, y, cond) {
  idx <- which(cond & !is.na(t) & !is.na(y))
  if (length(idx) >= 2) {
    dt <- t[last(idx)] - t[first(idx)]
    if (dt > 0) return((y[last(idx)] - y[first(idx)]) / dt)
  }
  NA_real_
}
