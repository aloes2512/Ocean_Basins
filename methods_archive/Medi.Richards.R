# Basins_Richard
basin_anomalies<-readRDS("data/00basin_anomalies.rds")
signl<-basin_anomalies$mediterranean$anomaly
source("Scripts/00Basin_functions.R")
basin_trd.gam<-basin_anomalies%>%purrr::map(~gam_filter.reml(.x))
summary(basin_trd.gam)
# develop using mediterranean
basin_trd.gam$mediterranean%>%head()
t_vec<-basin_trd.gam$mediterranean$dt.mnth
y_vec<-basin_trd.gam$mediterranean$gam.reml
log_mdl<-fit_logistic_step(df=basin_trd.gam$mediterranean)
tibble(dt.mnth=t_vec,gam.trd=y_vec,rich=predict(log_mdl))%>%
  ggplot(aes(x=dt.mnth,y=rich))+geom_line()
init_log<-coef(log_mdl) # A= -0.16, K= 1.58 B= 0.13 t0=2012
b_fixed<-init_log[["B"]]
rich.mdl<-fit_richards_fixed_b(t_vec, y_vec, b_fixed, init_log)
cof<- coef(rich.mdl) # A= -0.16, K= 1.55, nu= 0.9, t0= 2011, b_fixed=init_log[["B"]]
rich_tbbl<- tibble(dt.mnth=t_vec,
                   gam.trd=y_vec,
                   rich=predict(log_mdl),
                   rich2=predict(rich.mdl) )

rich.ano.mdl<-fit_richards_fixed_b(t_vec,signl,b_fixed,init_log)
summary(rich.ano.mdl)
coef(rich.ano.mdl)# A =-1.6; K=1.9; nu= 1.48 t0= 2017
rich_tbbl$rich.anom<-predict(rich.ano.mdl)
rich_tbbl%>%pivot_longer(cols=-dt.mnth,
                         names_to = "model",
                         values_to = "fit")%>%
  ggplot(aes(x=dt.mnth,y=fit,col=model))+geom_line()
