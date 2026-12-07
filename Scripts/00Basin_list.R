# basins to be considered
BASINS <- list(
  nams = list(
    mediterranean    = "Medi_anomaly",
    atlantic_equator = "AtlEq_anomaly",
    enso             = "ENSO_anomaly",
    north_atlantic   = "NAMO_anomaly",
    indian_equator   = "InEq_anomaly",
    Gulf_of_Mexico   = "GOM_anomaly",
    West_Pacific      = "WPWP_anomaly"
  ),
  extds = list(
    mediterranean    = terra::ext(-6, 36, 30, 46),
    atlantic_equator = terra::ext(-50, 15, -5, 5),
    enso             = terra::ext(-170, -120, -5, 5),
    north_atlantic   = terra::ext(-80, 0, 20, 65),
    indian_equator   = terra::ext(50, 100, -5, 5),
    Gulf_of_Mexico   = terra::ext(-98, -80, 18, 31),
    West_Pacific      = terra::ext(120, 180, -15, 20)
  )
)
saveRDS(BASINS,"data/Basins.rds")

