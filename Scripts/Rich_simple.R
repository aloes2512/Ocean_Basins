Medi_anomaly<-readRDS("data/Medi_anomaly.rds")
# 2. Standalone function: fit simple logistic (nu = 1)
fit_logistic_step <- function(df) {
  df_tmp <- df%>%rename("t"=dt.mnth,"y"=anomaly)
  minpack.lm::nlsLM(
    formula = y ~ A + (K - A) / (1 + exp(-B * (t - t0))),
    data    = df_tmp,
    start   = list(
      A  = min(df_tmp$y, na.rm = TRUE),
      K  = max(df_tmp$y, na.rm = TRUE) + 0.5,
      B  = 0.10,
      t0 = stats::median(df_tmp$t, na.rm = TRUE)
    ),
    control = minpack.lm::nls.lm.control(maxiter = 500)
  )
}
fit_logistic_step(df=Medi_anomaly)
init_log<-coef(fit_logistic_step(df=Medi_anomaly)) # A =-0.162; K=2.142; B= 0.14; t0=2017
fit_logistic_step(df=Medi_anomaly)%>%summary()
# 3. Standalone function: fit Richards with B fixed from logistic step
fit_richards_fixed_b <- function(df, init_log) {
  df_tmp <- df%>%rename("t"=dt.mnth,"y"=anomaly)
  b_fixed <- init_log[["B"]]
  minpack.lm::nlsLM(
    formula = y ~ A + (K - A) / (1 + nu * exp(-b_fixed * (t - t0)))^(1 / nu),
    data    = df_tmp,
    start   = list(
      A  = init_log[["A"]],
      K  = init_log[["K"]],
      nu = 1.0,
      t0 = init_log[["t0"]]
    ),
    lower   = c(A = -3, K = 0.2, nu = 0.05, t0 = min(df_tmp$t, na.rm = TRUE)),
    upper   = c(A =  1, K = 8.0, nu = 10.0, t0 = max(df_tmp$t, na.rm = TRUE) + 50),
    control = minpack.lm::nls.lm.control(maxiter = 500)
  )
}
# apply

b_fixed<-coef(fit_logistic_step(df=Medi_anomaly))[["B"]]
init_log=coef(fit_logistic_step(df=Medi_anomaly))
Richards.mdl=fit_richards_fixed_b(df=Medi_anomaly,init_log)
summary(Richards.mdl)
init_rich<-coef(Richards.mdl)

# plot result
fitted_rich <- function(df,init_rich) {
  df_tmp <- df%>%rename("t"=dt.mnth,y=anomaly)
    b_fixed = init_log[["B"]]
    A= init_rich[["A"]]
    K= init_rich[["K"]]
    nu= init_rich[["nu"]]
    t0= init_rich[["t0"]]
    y.rich = A + (K - A) / (1 + nu * exp(-b_fixed * (df_tmp$t - t0)))^(1 / nu)
    Rich.trd<-df_tmp
    Rich.trd$y.rich<-y.rich
    return(Rich.trd)
}
#  apply
Medi_anomaly$y.rich<-predict(Richards.mdl)
Medi_anomaly%>%
  ggplot(aes(x=dt.mnth))+geom_line(aes(y=y.rich),col=2)+
  geom_line(aes(y=trend.solar))
Medi_anomaly<-Medi_anomaly%>% mutate(resid.rich=anomaly-y.rich)
Medi_anomaly%>%
  ggplot(aes(x=dt.mnth))+
  geom_line(aes(y=anomaly))+
  geom_line(aes(y=resid.rich),col= 3)+
  geom_line(aes(y=y.rich),col=2)+
  labs(x=NULL,title = "Mediterranean Anomaly",
       subtitle = "fitted to Richards (red) & residuals (green) ")
