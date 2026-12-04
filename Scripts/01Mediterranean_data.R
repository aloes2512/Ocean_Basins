Global_Ocean<-readRDS("~/projects/Ocean_Analysis/data/Ocean_data_update.rds")
sst_stack=Global_Ocean$sst_stack%>%unwrap()

global.sst.stack=readRDS("~/projects/Ocean_Analysis/data/Ocean_data_update.rds")%>%{unwrap(.$sst_stack)}


# used skripts
import_global.ocean <- function() {
  # Load historical dataset from external project
  Global_Ocean<-readRDS("~/projects/Ocean_Analysis/data/Ocean_data_update.rds")
  sst_stack <- Global_Ocean$sst_stack%>%unwrap()
  date <- time(sst_stack)

  # Load Berkeley Earth mask and derive ocean fractions/masks
  berk_mask <- terra::rast("~/projects/Ocean_Analysis/data/Land_and_Ocean_1x1_SST_at_sea_ice.nc")$land_mask

  ocean_mask <- terra::mask(berk_mask, berk_mask < 0.1, maskvalues = FALSE)
  ocean_frac <- 1 - berk_mask

  # Calculate spatial area weights (relative to maximum equatorial cell area)
  weights_abs <- terra::cellSize(sst_stack[[1]], unit = "km")
  weights_rel <- weights_abs / terra::global(weights_abs, "max", na.rm = TRUE)[1, 1]

  # Resample and apply NA masking to match target geometry
  ocean_mask_fixed <- terra::resample(ocean_frac, sst_stack, method = "near")
  ocean_mask_na <- ocean_mask_fixed
  ocean_mask_na[ocean_mask_na == 0] <- NA
  # Return core objects as a list for downstream analysis
  rtrn=list(
    sst_stack     = sst_stack,
    date          = date,
    weights_rel   = weights_rel,
    ocean_mask_na = ocean_mask_na,
    ocean_mask_fixed = ocean_mask_fixed
  )
  return(rtrn)
}
region_ts<-function(regext){
  global.data<-import_global.ocean()
  sst_stack<-global.data$sst_stack
  ocean_mask_na<-global.data$ocean_mask_na
  weights_rel<-global.data$weights_rel
  extd=regext
  # crop data to regext
  reg_stack  <- crop(sst_stack, extd)
  reg_mask  <- crop(ocean_mask_na, extd)
  reg_weights_rel <- crop(weights_rel, extd)
  # correct coord
  reg_stack        <- rotate(reg_stack)
  reg_mask    <- rotate(reg_mask)
  reg_weights_rel      <- rotate(reg_weights_rel)
  # 3. Combine mask and weights for the region
  reg_effective_weights <- reg_weights_rel * reg_mask
  # 4. Find the total sum of weights specifically within the Mediterranean basin
  reg_total_weight <- global(reg_effective_weights, fun = "sum", na.rm = TRUE)[1, 1]
  regional_ts <- global(reg_stack * reg_effective_weights, fun = "sum", na.rm = TRUE) / reg_total_weight
  regional_ts<-unlist(regional_ts)
  ts=tibble(dt.mnth=as.yearmon(time(reg_stack))%>%as.numeric(),
            Anomaly=regional_ts)

  return(ts)
}
global.data<-import_global.ocean()
med_extent <- ext(-6, 36, 30, 46)
Medi_anomaly=region_ts(med_extent)
M.ssn=c("season",12,"season",6)
Medi_anomaly<-Medi_anomaly%>%
  mutate(anomaly=Resid(Anomaly,M.ssn),smth.anom=predict(loess(anomaly~ dt.mnth,span = 0.15) ))

saveRDS(Medi_anomaly,"data/Mediterranean_dat.rds") #Mediterranean_dat.rds
