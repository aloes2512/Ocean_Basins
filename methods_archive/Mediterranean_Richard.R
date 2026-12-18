source("Scripts/01Basindata.R")
basin_anomalies$mediterranean
t_vec<-basin_anomalies$mediterranean$dt.mnth
y_vec<-basin_anomalies$mediterranean$anomaly
log_mdl<-fit_logistic_step(t_vec, y_vec)
cof.init<-coef(log_mdl)
log_function<-function(df){
  t_vec<- df$dt.mnth
  y_vec<- df$anomaly
  log_mdl<-fit_logistic_step(t_vec, y_vec)
  df$log_fit<-predict(log_mdl)
  aic<- AIC(log_mdl)
  smry<-summary(log_mdl)
  cef<- coef(log_mdl)
  rslt <- list(
    df      = df,
    cef     = cef,         # <-- named "cef" here
    b_fix   = unname(cef[["B"]]),
     aic    =  aic)
    return(rslt)
}
step1.res<-basin_anomalies%>%purrr::map(~log_function(.x))
basin_log_all$atlantic_equator$aic #1341.8
basin_log_all$mediterranean$aic #2520
b_fix.medi<-basin_log_all$mediterranean$coef[["B"]]
step1.res<-basin_log_all
# check result
rich.mdl<-fit_richards_fixed_b (t_vec, y_vec, b_fixed=cof.init[["B"]], init_log=cof.init)
coef(rich.mdl) # A= -0.16, K= 2.09, nu= 0.88, t0= 2016.566
tibble(dt.mnth=t_vec,y_rich=predict(rich.mdl))%>%
  ggplot(aes(x=dt.mnth,y=y_rich))+geom_line()
# 2. Fit Richards with B fixed from logistic step
richards_function <- function(step1_res) {
  df       <- step1_res$df
  t_vec    <- df$dt.mnth
  y_vec    <- df$anomaly
  b_fixed  <- step1_res$b_fix
  init_log <- step1_res$coef

  rich_mdl <- fit_richards_fixed_b(
    t_vec    = t_vec,
    y_vec    = y_vec,
    b_fixed  = b_fixed,
    init_log = init_log
  )

  df$richards_fit <- predict(rich_mdl)

  list(
    df               = df,
    log_coef         = init_log,
    log_aic          = step1_res$aic,
    richards_coef    = coef(rich_mdl),
    richards_aic     = AIC(rich_mdl),
    richards_summary = summary(rich_mdl)
  )
}
richards_function(step1.rslt)
