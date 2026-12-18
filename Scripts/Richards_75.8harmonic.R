source("methods_archive/Medi_anomaly.R")
Medi_anomaly<-readRDS("data/Medi_anomaly.rds")
library(minpack.lm)
library(tidyverse)
Medi.trd.rc<-readRDS("data/Medi.Trend.rc.rds")
# 1. Prepare reconstructed data (dt.mnth is in decimal years)
df_fit=tibble(t=Medi.trd.rc$dt.mnth,
              y1_2=Medi.trd.rc$y1_2,
              y1_3=Medi.trd.rc$y1_3,
              trd.sol=Medi.trd.rc$Trend)
df_fit%>%ggplot(aes(x=t,y=trd.sol))+geom_line()

df_pivot=df_fit%>%pivot_longer(cols=-t,
                 names_to="trend",
                 values_to = "anomaly")

plt.dec.trd=df_pivot%>%ggplot(aes(x=t))+
  geom_line(aes(y=anomaly,col=trend))+
          labs(x=NULL,title = "Solar locked trend",
                 subtitle = "SSA decomposed comp: 1:2 & 1:3")
ggsave("Basin_figs/Decomp_sol.lckd.trend.png")

# 2. Standalone function: fit simple logistic (nu = 1)
t_vec<-Medi_anomaly$dt.mnth
y_vec<-Medi_anomaly$anomaly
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
coef(fit_logistic_step(t_vec,y_vec)) # A =-0.162; K=2.142; B= 0.14; t0=2017
fit_logistic_step(t_vec,y_vec)%>%summary()
plt.logstc<-tibble(dt.mnth=t_vec,y=predict(fit_logistic_step(t_vec,y_vec)))%>%
  ggplot(aes(x=dt.mnth,y=y))+geom_line()
#================
# 3. Standalone function: fit Richards with B fixed from logistic step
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
# apply
t_vec
y_vec
b_fixed<-coef(fit_logistic_step(t_vec,y_vec))[["B"]]
init_log=coef(fit_logistic_step(t_vec,y_vec))
Richards.mdl=fit_richards_fixed_b(t_vec, y_vec, b_fixed, init_log)
summary(Richards.mdl)
init_rich=coef(Richards.mdl) # fixed_B= 0.104,A= -0.16; K= 2.01; nu= 0.88; t0= 2016
# 4. Standalone function: fit Richards + linear-phase harmonic for one period P_val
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
# taking p_val from ssa(anomaly,L=703) = 91.25
p_val=91.25
init_rich=coef(Richards.mdl)
fit_rich_91.period<-fit_rich_harm_single_p(t_vec, y_vec, b_fixed, init_rich, p_val)
summary(fit_rich_91.period) # convergence in 12 iterations
coef(fit_rich_91.period)# A= -0.2; K= 1.5; nu= 0.99, t0= 2007; alpha=-0.172;beta=0.11
# 5. Standalone function: summarize one fitted model into a 1-row tibble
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
# search initial value for the period optim
source("Scripts/Medi.sol.trd_ssa_Rich.R")
p_val # 91.25
fit_rich_91.period
summarize_period_fit(fit_rich_91.period,p_val)
#________
m_log_trd.sol  <- fit_logistic_step(df_fit$t, df_fit$trd.sol)
p_log_trd.sol  <- coef(m_log_trd.sol) # A= -0.161; K= 2.115;B=0.105; t0=2017
b_fix_trd.sol  <- p_log_trd.sol[["B"]] # 0.148

m_rich_trd.sol <- fit_richards_fixed_b(df_fit$t, df_fit$trd.sol, b_fix_trd.sol, p_log_trd.sol)
p_rich_trd.sol <- coef(m_rich_trd.sol)# A= -0.159; K=1.99; nu=0.88; t0= 2015


summarize_period_fit(fit_rich_91.period,p_val)
# Sweep periods from 80 to 90 years in 0.5-year steps
p_grid <- seq(from = 70, to = 85, by = 0.1)

scan_91_trd.sol <- purrr::map(p_grid, function(p_step) {
  m_step <- tryCatch(
    fit_rich_harm_single_p(
      t_vec     = df_fit$t,
      y_vec     = df_fit$trd.sol,
      b_fixed   = b_fix_trd.sol,
      init_rich = p_rich_trd.sol,
      p_val     = p_step
    ),
    error = function(e) NULL
  )
  summarize_period_fit(m_step, p_step)
}) |>
  purrr::list_rbind()

rss.min=scan_91_trd.sol$rss%>%which.min() # 58
p_value=scan_91_trd.sol[58,][[1]]
# checking Minimum at 75.8
m_75.8_trd.sol <- fit_rich_harm_single_p(
  t_vec     = df_fit$t,
  y_vec     = df_fit$trd.sol,
  b_fixed   = b_fix_trd.sol,
  init_rich = p_rich_trd.sol,
  p_val     = p_value
)
#summary(m_75.8_trd.sol)
#predict(m_75.8_trd.sol)
df_plot <- df_fit |>
  dplyr::select("dt.mnth"=t, trd.sol) |>
  dplyr::mutate(
    fitted   = predict(m_75.8_trd.sol)
    )
df_long<-df_plot%>%pivot_longer(cols=-dt.mnth,
                       names_to="trend",
                       values_to="anoma")
p_fit <-df_long%>%  ggplot(
                aes(x = dt.mnth,
                    y = anoma,
                    color = trend))+
                geom_line(linewidth = 0.9)+
  labs(x=NULL, title= "Mediterranean Solar Locked Trend",
       subtitle="fitted to Richards Growth Curve + Harmonic period 75.8 years")
ggsave("Basin_figs/Sol_lckd_Rich.mdl.png")

df_fit<-df_fit%>%dplyr::mutate(
  fitted   = predict(m_75.8_trd.sol),
  resds_75.8    =resid(m_75.8_trd.sol))
df_fit<-df_fit%>%rename("dt.mnth"=t)
Medi_trd_model<-Medi_anomaly%>%left_join(df_fit)%>%
  dplyr::select(dt.mnth,anomaly,"trend.fit"=fitted)
plt.trd.mdl<-Medi_trd_model%>%
  ggplot(aes(x=dt.mnth,y=trend.fit))+
  geom_line(aes(y=anomaly),col="grey")+
  geom_line(aes(y=trend.fit),col=2)+
  labs(x=NULL,title = "Trend Model",
       subtitle = "Richards + Principal Harmonic")
saveRDS(Medi_trd_model,"data/Medi_trd_model.rds")
