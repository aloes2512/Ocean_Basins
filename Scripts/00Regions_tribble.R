library(tidyverse)

regions_select <- tribble(
  ~region,              ~basin,      ~west_lon, ~east_lon, ~south_lat, ~north_lat, ~source,
  "mediterranean",      "Atlantic",        -6,        36,         30,         46, "initial_set",
  "atlantic_equator",   "Atlantic",       -50,        15,         -5,          5, "initial_set",
  "north_atlantic",     "Atlantic",       -80,         0,         20,         65, "initial_set",
  "south_atlantic",     "Atlantic",       -70,        20,        -55,        -15, "initial_set",
  "indian_equator",     "Indian",          50,       100,         -5,          5, "initial_set",
  "gulf_of_mexico",     "Atlantic",       -98,       -80,         18,         31, "initial_set",
  "north_pacific_west", "Pacific",        120,       180,         20,         60, "initial_set",
  "north_pacific_east", "Pacific",       -180,      -110,         20,         60, "initial_set",
  "west_pacific",       "Pacific",        120,       180,        -15,         20, "initial_set",
  "east_pacific_ct",    "Pacific",       -150,       -90,         -5,          5, "initial_set",
  "gulf_bengalen",      "Indian",          80,       103,          0,          20, "REGIONS_set",
  "arctic_north",       "Arctic",         -40,         60,         60,         75, "REGIONS_set",
  "north_west_passage", "Arctic",         -90,        -46,         60,         75,  "REGIONS_set",
  "arctic_ocean",        "Arctic",        -118,       107,         65,         75,  "REGIONS_set",
  "arctic.nrth",          "Arctic",       -40,        60,          60,         75,  "Regions",
   "north_pacific_south",  "Pacific",     -148,       180,          0,        48,    "REGIONS_set",
  "south_pacific_south",  "Pacific",      148,        180,        -65,       -30,  "REGIONS_set",
  "south_pacific_total",  "Pacific",      148,        180,        -65,         0,  "REGIONS_set",
  "arabian_see_total",     "Indian",       50,         71,          0,        30,  "REGIONS_set",
  "arabian_see_north",     "Indian",       50,         71,         20,        30,  "REGIONS_set",
   "indian_south_total",    "Indian",       34,       113,        -65,         0,  "REGIONS_set",
  "indian_south_south",     "Indian",       34,       113,        -65,        -30,  "REGIONS_set",
  "indian_south_equator",   "Indian",       34,       113,        -30,          0,  "REGIONS_set"

  )
saveRDS(regions_select,"data/Regions.rds")
