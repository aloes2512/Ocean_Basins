# Region List

REGIONS <- list(
  arctic.nrth      = c(-40, 60, 60, 75),
  northw.pass      = c(-90, -46, 60, 75),
  arctic.ocean     = c(-118, 107, 65, 75),
  north.pacifc     = c(136, 180, 40, 65),
  nrth.pacf.west   = c(114, 180, 48, 65),
  nrth.pacf.center = c(148, 180, 48, 65),
  nrth.pacf.south  = c(148, 180, 0, 48),
  south.pacf.center = c(148, 180, -65, 0),
  south.pacf.sth   = c(148, 180, -65, -30),
  arabian.see.nrth = c(50, 71, 20, 30),
  arabian.see      = c(50, 71, 0, 20),
  indian.south     = c(34, 113, -65, 0),
  indian.s.south   = c(34, 113, -65, -30),
  indian.s.center  = c(34, 113, -30, 0),
  gulf.bengalen    = c(80, 103, 0, 20),
  norwegian.see   = c(-15,15,70,80),
  labrador.see     = c(-60,-44,52,64),
  wedell.see       = c(-60,-20,-74,-62),
  ross.see         = c(165,-160,-78,-66),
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
saveRDS(REGIONS,"data/Regions.rds")
