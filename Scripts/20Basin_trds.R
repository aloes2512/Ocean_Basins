library(tidyverse)
library(itsmr)
library(mgcv)
basin_anomalies<-readRDS("data/00basin_anomalies.rds")
source("Scripts/00Basin_functions.R")
# solar locked trend
basin_trd.sol=basin_anomalies%>%map(~trend_solar_locking(.))
# poly_trend
basin_poly.trd=basin_anomalies%>%purrr::map(function(.x) {
  df=.x
  dplyr::mutate(
    df,
    trd.5=itsmr::trend(anomaly,5),
    trd.7=itsmr::trend(anomaly,7))
})
# low_pass filter
basin_trd.hr=basin_anomalies%>%purrr::map(function(.x){
  df=.x
  N=NROW(df)
  dplyr::mutate(df,tr.hr=hr(anomaly,N/1:10))
})
# gam method ="REML"

#basin_trd.gam<-basin_anomalies%>%purrr::map(function(.x){
#  df<-.x
#  trd.gam<-predict(gam(anomaly ~ s(dt.mnth),method="REML",data=df))%>%unlist()
#  df<-df%>%mutate(gam40=trd.gam)
#})
basin_trd.gam<-basin_anomalies%>%purrr::map(~gam_filter.reml(.x))
#. gam k=40
basin_trd.gam40<-basin_anomalies%>%purrr::map(~gam_k40(.x))
