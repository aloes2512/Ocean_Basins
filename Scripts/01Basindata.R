library(tidyverse)
library(terra)
source("Scripts/00Basin_list.R")

source("Scripts/00Basin_functions.R")
global.data <- import_global.ocean()
# BASINS0 includes ENSO
# Extract regional anomaly data frames for every basin name in BASINS0$extds
basin_anomalies <- purrr::imap(BASINS0$extds, function(ext_item, basin_name) {
  region_ts(regext = ext_item, g_data = global.data) |>
    dplyr::mutate(basin = basin_name, .before = 1)
})
basin_anomalies<-basin_anomalies%>%map(~rename(.x,"Anomaly"=anomaly))
library(itsmr)
M.ssn<- c("season",12,"season",6)
basin_anomalies <- basin_anomalies |>
  purrr::map(function(df) {
    dplyr::mutate(
      df,
      anomaly = Resid(Anomaly, M.ssn)
    )
  })

saveRDS(basin_anomalies,"data/00basin_anomalies.rds")
# new list BASINS1 (without enso) used
basin_anomalies.1 <- purrr::imap(BASINS1$extds, function(ext_item, basin_name) {
  region_ts(regext = ext_item, g_data = global.data) |>
    dplyr::mutate(basin = basin_name, .before = 1)
})
basin_anomalies.1<-basin_anomalies.1%>%map(~rename(.x,"Anomaly"=anomaly))
library(itsmr)
M.ssn<- c("season",12,"season",6)
basin_anomalies.1 <- basin_anomalies.1 |>
  purrr::map(function(df) {
    dplyr::mutate(
      df,
      anomaly = Resid(Anomaly, M.ssn)
    )
  })

saveRDS(basin_anomalies.1,"data/00basin.1_anomalies.rds")
