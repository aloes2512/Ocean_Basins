# 4 methods to extract trend and calculate residuals
##quasi stationary as required for timeseries
### basinreferences.bib  @brockwell2016introduction
### 1. solar locked trend;2. polynomial trend;3. low pass filter;4. gam filter
library(tidyverse)
library(itsmr)
library(mgcv)
source("Scripts/00Basin_functions.R")
#   10 basins
basin_anomalies.1<-readRDS("data/00basin.1_anomalies.rds")
names(basin_anomalies.1) # mediterranean atlantic equator enso north_atlantic
                      # "indian_equator" "Gulf_of_Mexico" "West_Pacific"
                        #"north_pacific_west" "north_pacific_east" "east_pacific_ct"

# 1.solar locked trend
basin.1_trd.sol=basin_anomalies.1%>%map(~trend_solar_locking(.))
trd_sol_all.basins.1<- basin.1_trd.sol|>
  purrr::map(function(df) {
    dplyr::mutate(
      df,
      trend.solar = as.numeric(trend.solar))

  }) |>
  dplyr::bind_rows()
#===== plot sol
ggplot2::ggplot(
  trd_sol_all.basins.1,
  ggplot2::aes(x = dt.mnth, y = trend.solar, colour = basin)
) +
  ggplot2::geom_line(linewidth = 0.7) +
  #ggplot2::facet_wrap(~ basin, scales = "free_y") +
  ggplot2::labs(
    x = NULL,
    y = "sol.lckt.trd",
    title = "Solar locked trend across ocean basins"
  ) +
  ggplot2::theme_minimal()


# 2. poly_trend
#  10 basins
basin.1_poly.trd=basin_anomalies.1%>%purrr::map(function(.x) {
  df=.x
  dplyr::mutate(
    df,
    trd.5=itsmr::trend(anomaly,5),
    trd.7=itsmr::trend(anomaly,7))
})
poly_all_basins.1 <- basin.1_poly.trd |>
  purrr::map(function(df) {
    dplyr::mutate(
      df,
      trd.5 = as.numeric(trd.5),
      trd.7 = as.numeric(trd.7)
    )
  }) |>
  dplyr::bind_rows()
poly_all_basins.1%>%ggplot(
  ggplot2::aes(x = dt.mnth, y = trd.7, colour = basin))+

  ggplot2::geom_line(linewidth = 0.7)+
  labs(
    x = NULL,
    y = "poly.trd",
    title = "Polynomial 7 trend across ocean basins"
  )
# 3.low_pass filter hr
# same code with new 10 basins
basin.1_trd.hr=basin_anomalies.1%>%purrr::map(function(.x){
  df=.x
  N=NROW(df)
  dplyr::mutate(df,tr.hr=hr(anomaly,N/1:10))
})|>bind_rows()
names(basin.1_trd.hr)
# plot the result
ggplot2::ggplot(
  basin.1_trd.hr,
  ggplot2::aes(x = dt.mnth, y = tr.hr, colour = basin)
) +
  ggplot2::geom_line(linewidth = 0.7) +
  ggplot2::labs(
    x = NULL,
    y = "trend hr(N/1:20)",
    title = "Lowpass trend across ocean basins",
    subtitle = "periods > 18 years"
  )



# 4.gam method ="REML"
# same code with new 10 basins
basin.1_trd.gam<-basin_anomalies.1%>%purrr::map(~gam_filter.reml(.x))
dt.mnth<-purrr::map(basin.1_trd.gam, "dt.mnth") # length is identical
gam_all_basins <- basin.1_trd.gam |>
  purrr::map(function(df) {
    dplyr::mutate(
      df,
      gam.reml = as.numeric(gam.reml)
    )
  }) |>
  dplyr::bind_rows()
# plot the result
ggplot2::ggplot(
  gam_all_basins,
  ggplot2::aes(x = dt.mnth, y = gam.reml, colour = basin)
) +
  ggplot2::geom_line(linewidth = 0.7) +
  #ggplot2::facet_wrap(~ basin, scales = "free_y") +
  ggplot2::labs(
    x = NULL,
    y = "GAM trend (REML)",
    title = "GAM (REML) trend across ocean basins"
  ) +
  ggplot2::theme_minimal()
#. gam k=40
# same code with new 10 basins
basin.1_trd.gam40<-basin_anomalies.1%>%purrr::map(~gam_k40(.x))
gam40_all_basins=basin.1_trd.gam40 |>
  purrr::map(function(df) {
    dplyr::mutate(
      df,
      gam.40 = as.numeric(gam_k40)
    )
  }) |>
  dplyr::bind_rows()
gam40_all_basins%>%ggplot(aes(x=dt.mnth,y=gam.40,col=basin))+
  geom_line(lwd=0.7)+
  labs(
    x = NULL,
    y = "gam.40",
    title = "GAM-trd k=40 across ocean basins"
  )


