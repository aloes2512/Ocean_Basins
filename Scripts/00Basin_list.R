# basins to be considered
library(terra)
BASINS0 <- list(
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
    mediterranean    = c(-6, 36, 30, 46),
    atlantic_equator = c(-50, 15, -5, 5),
    enso             = c(-170, -120, -5, 5),
    north_atlantic   = c(-80, 0, 20, 65),
    indian_equator   = c(50, 100, -5, 5),
    Gulf_of_Mexico   = c(-98, -80, 18, 31),
    West_Pacific      = c(120, 180, -15, 20)
  )
)
#library(terra)

BASINS1 <- list(
  nams = list(
    mediterranean       = "Medi_anomaly",
    atlantic_equator    = "AtlEq_anomaly",
    north_atlantic      = "NAMO_anomaly",
    south_atlantic      = "SAMO_anomaly",
    indian_equator      = "InEq_anomaly",
    Gulf_of_Mexico      = "GOM_anomaly",
    north_pacific_west  = "NPacW_anomaly",
    north_pacific_east  = "NPacE_anomaly",
    West_Pacific        = "WPWP_sst",
    east_pacific_ct     = "Nino3_CT_anomaly"
  ),
  extds = list(
    mediterranean       = c(-6, 36, 30, 46),
    atlantic_equator    = c(-50, 15, -5, 5),
    north_atlantic      = c(-80, 0, 20, 65),
    south_atlantic      = c(-70, 20, -55, -15),
    indian_equator      = c(50, 100, -5, 5),
    Gulf_of_Mexico      = c(-98, -80, 18, 31),
    north_pacific_west  = c(120, 180, 20, 60),
    north_pacific_east  = c(-180, -110, 20, 60),
    West_Pacific        = c(120, 180, -15, 20),
    east_pacific_ct     = c(-150, -90, -5, 5)
  )
)

saveRDS(BASINS1, "data/Basins1.rds")
saveRDS(BASINS0, "data/Basins0.rds")

