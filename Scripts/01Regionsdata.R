library(tidyverse)
library(terra)
library(zoo)
#source("Scripts/00Basin_tribble.R")
#direkt:
Regions_tbl<-readRDS("data/Regions.rds")
names(Regions_tbl)
source("Scripts/00Basin_functions.R")
global.data <- import_global.ocean()
Regions_tbl <- Regions_tbl %>%
  rowwise() %>%
  mutate(ext_item = list(c(west_lon, east_lon, south_lat, north_lat))) %>%
  ungroup()
spat_exts <- map(Regions_tbl$ext_item, terra::ext)

# 1. Pre-rotate global layers once (if needed)
g_data_rot <- list(
  sst_stack     = terra::rotate(global.data$sst_stack),
  ocean_mask_na = terra::rotate(global.data$ocean_mask_na),
  weights_rel   = terra::rotate(global.data$weights_rel)
)

# 2. Ensure extents are a named list of SpatExtent objects
named_exts <- setNames(spat_exts, Regions_tbl$region)

region_ts <- function(regext, g_data = g_data_rot) {
  reg_stack       <- terra::crop(g_data$sst_stack, regext)
  reg_mask        <- terra::crop(g_data$ocean_mask_na, regext)
  reg_weights_rel <- terra::crop(g_data$weights_rel, regext)

  reg_effective_weights <- reg_weights_rel * reg_mask
  reg_total_weight <- terra::global(
    reg_effective_weights,
    fun   = "sum",
    na.rm = TRUE
  )[1, 1]

  if (is.na(reg_total_weight) || reg_total_weight == 0) {
    regional_ts <- rep(NA_real_, terra::nlyr(reg_stack))
  } else {
    weighted_sum <- terra::global(
      reg_stack * reg_effective_weights,
      fun   = "sum",
      na.rm = TRUE
    )[, 1]
    regional_ts <- as.numeric(weighted_sum) / reg_total_weight
  }

  tibble::tibble(
    dt.mnth = as.numeric(zoo::as.yearmon(terra::time(reg_stack))),
    Anomaly = regional_ts
  )
}

# 3. Map over each extent with its basin name
basin_anomalies <- purrr::imap(named_exts, function(ext_item, basin_name) {
  region_ts(regext = ext_item, g_data = g_data_rot) |>
    dplyr::mutate(basin = basin_name, .before = 1)
})
#####

# seasons Residuals
library(itsmr)
M.ssn<- c("season",12,"season",6)
regions_anomalies <- basin_anomalies |>
  purrr::map(function(df) {
    dplyr::mutate(
      df,
      anomaly = Resid(Anomaly, M.ssn)
    )
  })
regions_tbl<-regions_anomalies|>
  dplyr::bind_rows()

saveRDS(regions_anomalies,"data/00regions_anomalies.rds")


