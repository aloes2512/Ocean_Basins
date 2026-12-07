source("Scripts/20Basin_trds.R")
dt.mnth<-purrr::map(basin_trd.gam, "dt.mnth")
gam_all_basins <- basin_trd.gam |>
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
  ggplot2::theme_minimal() #+
 # ggplot2::theme(legend.position = "none")
#============
#============
trd_sol_all.basins<- basin_trd.sol|>
  purrr::map(function(df) {
    dplyr::mutate(
      df,
      trend.solar = as.numeric(trend.solar))

  }) |>
  dplyr::bind_rows()
#===== plot sol
ggplot2::ggplot(
  trd_sol_all.basins,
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
# poly trend
poly_all_basins <- basin_poly.trd |>
  purrr::map(function(df) {
    dplyr::mutate(
      df,
      trd.5 = as.numeric(trd.5),
      trd.7 = as.numeric(trd.7)
    )
  }) |>
  dplyr::bind_rows()
poly_all_basins%>%ggplot(
  ggplot2::aes(x = dt.mnth, y = trd.7, colour = basin))+

  ggplot2::geom_line(linewidth = 0.7)+
  labs(
    x = NULL,
    y = "poly.trd",
    title = "Polynomial 7 trend across ocean basins"
  )
# gam40
gam40_all_basins=basin_trd.gam40 |>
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

