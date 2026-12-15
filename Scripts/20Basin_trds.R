# 4 methods to extract trend and calculate residuals
##quasi stationary as required for timeseries
### basinreferences.bib  @brockwell2016introduction
### 1. solar locked trend;2. polynomial trend;3. low pass filter;4. gam filter
library(tidyverse)
library(itsmr)
library(mgcv)
basin_anomalies<-readRDS("data/00basin_anomalies.rds")
# same code with new 10 basins
basin_anomalies.1<-readRDS("data/00basin.1_anomalies.rds")

source("Scripts/00Basin_functions.R")
# 1.solar locked trend
basin_trd.sol=basin_anomalies%>%map(~trend_solar_locking(.))
# same code with new 10 basins
basin.1_trd.sol=basin_anomalies.1%>%map(~trend_solar_locking(.))

# 2. poly_trend
basin_poly.trd=basin_anomalies%>%purrr::map(function(.x) {
  df=.x
  dplyr::mutate(
    df,
    trd.5=itsmr::trend(anomaly,5),
    trd.7=itsmr::trend(anomaly,7))
})
# same code with new 10 basins
basin.1_poly.trd=basin_anomalies.1%>%purrr::map(function(.x) {
  df=.x
  dplyr::mutate(
    df,
    trd.5=itsmr::trend(anomaly,5),
    trd.7=itsmr::trend(anomaly,7))
})


# 3.low_pass filter hr
basin_trd.hr=basin_anomalies%>%purrr::map(function(.x){
  df=.x
  N=NROW(df)
  dplyr::mutate(df,tr.hr=hr(anomaly,N/1:10))
})
# same code with new 10 basins
basin.1_trd.hr=basin_anomalies.1%>%purrr::map(function(.x){
  df=.x
  N=NROW(df)
  dplyr::mutate(df,tr.hr=hr(anomaly,N/1:10))
})
# 4.gam method ="REML"

#basin_trd.gam<-basin_anomalies%>%purrr::map(function(.x){
#  df<-.x
#  trd.gam<-predict(gam(anomaly ~ s(dt.mnth),method="REML",data=df))%>%unlist()
#  df<-df%>%mutate(gam40=trd.gam)
#})
basin_trd.gam<-basin_anomalies%>%purrr::map(~gam_filter.reml(.x))
# same code with new 10 basins
basin.1_trd.gam<-basin_anomalies.1%>%purrr::map(~gam_filter.reml(.x))

#. gam k=40
basin_trd.gam40<-basin_anomalies%>%purrr::map(~gam_k40(.x))
# same code with new 10 basins
basin.1_trd.gam40<-basin_anomalies.1%>%purrr::map(~gam_k40(.x))

