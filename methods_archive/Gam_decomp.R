library(tidyverse)
library(mgcv)
Medi_anomaly<-readRDS("data/Medi_anomaly.rds")
trend.solar<-Medi_anomaly$trend.solar
anomaly<-Medi_anomaly$anomaly
dt.mnth<-Medi_anomaly$dt.mnth
df_full<- Medi_anomaly
N<- NROW(Medi_anomaly)
k_full <- 50
k.smth=predict(gam(anomaly ~ s(dt.mnth,k=k_full,bs="cc"),data=df_full))
df_full$k.smth<-k.smth
#Rolling Cor
N_train<-floor(N/2)
df_train<- df_full[1:N_train,]
k_train<-N_train*k_full/N # 25


train.mdl= gam(anomaly~s(dt.mnth,k=k_train, bs = "cc"),data = df_train)
ext.train<-predict(train.mdl, newdata = df_full)
# argument for WWII: Emission (effects) negligible
#dt.mnth<-Medi_anomaly$dt.mnth
gam.mdl.secul<- gam(anomaly ~ s(dt.mnth),method="REML")
gamfull.mdl<-gam(anomaly ~ s(dt.mnth,k=k_full,bs="cc"),
               data=df_full)
df_full<-df_full%>%mutate(ext.train=predict(train.mdl, newdata = df_full))

gam.mdl.secul<- gam(anomaly ~ s(dt.mnth),method="REML")
df_full<-df_full%>%mutate(secul=predict(gam.mdl.secul))
bases <- c("cs", "cr", "tp")

gam_fits <- purrr::map(bases, function(b) {
  mgcv::gam(
    anomaly ~ s(dt.mnth, k = 200, bs = b),
    data = df_full,
    method = "REML"
  )
}) |>
  rlang::set_names(bases)

# Check effective degrees of freedom (edf) for each basis
purrr::map_dbl(gam_fits, ~ sum(.x$edf))

# Add predictions side by side for visual or Rssa comparison
df_comp <- df_full |>
  dplyr::mutate(
    pred_cs = as.numeric(stats::predict(gam_fits$cs, newdata = df_full)),
    pred_cr = as.numeric(stats::predict(gam_fits$cr, newdata = df_full)),
    pred_tp = as.numeric(stats::predict(gam_fits$tp, newdata = df_full))
  )
df_comp%>%dplyr::select(dt.mnth,pred_cs,pred_cr,pred_tp)%>%
  pivot_longer(cols=-dt.mnth,names_to = "comp",values_to = "predict")%>%
  ggplot(aes(x=dt.mnth,y=predict,col=comp))+geom_line()
df_gam<-df_full%>%left_join(df_comp)%>%
  dplyr::select(dt.mnth,anomaly,
                        trend.solar,
                        ext.train,
                        secul,pred_cs)
df_gam<-df_gam%>%mutate(diff.trd=pred_cs-ext.train)
df_gam%>%ggplot(aes(x=dt.mnth))+
  #geom_line(aes(y=secul),col=1,linetype= 3,lwd=1.1)+
  geom_line(aes(y=ext.train),col=4)+
  geom_line(aes(y=pred_cs))+
  geom_line(aes(y=diff.trd),,col=2,lwd=1.2)+
  geom_vline(xintercept = 1938,linetype = 3)+
  geom_vline(xintercept = 1958.25,linetype = 4)+
  geom_vline(xintercept = 2000, linetype = 4)

