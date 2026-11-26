library(terra)
library(tidyverse)
library(itsmr)
library(zoo)
library(Rssa)
library(splines)
library(minpack.lm)
library(knitr)
library(kableExtra)
file.create(".here")
import_global.ocean <- function() {
  # Load historical dataset from external project
  Ocean_data_update <- readRDS("~/projects/Ocean_Analysis/data/Ocean_data_update.rds")
  ocean_stack <- Ocean_data_update$sst_stack
  sst_stack <- terra::unwrap(ocean_stack)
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
  return(list(
    sst_stack     = sst_stack,
    date          = date,
    weights_rel   = weights_rel,
    ocean_mask_na = ocean_mask_na,
    ocean_mask_fixed = ocean_mask_fixed
  ))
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
# Solar locked trend
# combine solar_monthly with ocean anomaly
solar_mnthly=readRDS("~/projects/Ocean_Analysis/data/S_power.rds")%>%
  mutate(SI=TSI-mean(TSI))
# anchor  at time-series solar power
# find zero crossings of Solar Irradiation SI
find_nodes <- function(x) {
  which(diff(sign(diff(x))) == 2) + 1
}
# nodes <- find_nodes(solar_mnthly$SI)
# time coordinates of zero-crossings
zero_crossing_times <- solar_mnthly$dt.mnth[find_nodes(solar_mnthly$SI)]
# 2. Fit a continuous spline locked @ exact nodes
# degree = 1 creates  sawtooth a continuous line that bends at the zero-crossings
# spline: degree = 3 creates a smooth, continuous curve through the zero-crossings
trd.Medisolar <- lm(anomaly ~ bs(dt.mnth, knots = zero_crossing_times, degree = 3),
                    data = Medi_anomaly)

Medi_anomaly<-Medi_anomaly%>%mutate(trend.solar=predict(trd.Medisolar))
Medi_anomaly<-Medi_anomaly%>%mutate(residual=anomaly-trend.solar)
plt.sol.lckd<-Medi_anomaly%>%ggplot(aes(x=dt.mnth))+
  geom_line(aes(y=residual),lwd=0.5,col="grey")+
  geom_line(aes(y=trend.solar),col=2,lwd= 1.2)+
    labs(x=NULL,title="Solar Locked Mediterranean Anomaly",
       subtitle="decomposed: solar-locked-trend | harmonic residual ")
ggsave("Basin_figs/Medi.anoma_sol.lckd.png")
Medi_anomaly<-Medi_anomaly%>% mutate(smth.res=smooth.fft(residual,f=0.05))
plt.sol.lckd+geom_line(data=Medi_anomaly,aes(y=smth.res))
#---------
plt.trd.smth<-Medi_anomaly%>%dplyr::select(-c(Anomaly,anomaly,residual))%>%
  pivot_longer(cols=-dt.mnth,
               names_to = "comp",
               values_to = "anomaly")%>%
  ggplot(aes(x=dt.mnth,y=anomaly,col=comp))+geom_line()+
  labs(x=NULL,title="Mediterranean Anomaly: Trend & Residual",
       subtitle = "smoothed (smth.anom,smth.res) with splines linear model(lm)")
 ggsave("Basin_figs/Medi.smth_trd.res.png")
#===================

# solar trend decomposed
#======================
trd.signal<-Medi_anomaly$trend.solar

N<- length(trd.signal) #2122
L <- floor(N/3)
s.trd <- ssa(trd.signal, L = L)
# 1. Compute wcor
w.trd <- wcor(s.trd, groups = 1:20)
# 2. Extract matrix and convert to long-format tibble
w.trd_mat <- as.matrix(w.trd)

w.trd_df <- expand.grid(F1 = 1:20, F2 = 1:20) %>%
  mutate(trd.value = abs(as.vector(w.trd_mat)))
# 3. Plot with clear axes
ggplot(w.trd_df, aes(x = F1, y = F2, fill = trd.value)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "black", limits = c(0, 1)) +
  scale_x_continuous(breaks = 1:20, expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:20, expand = c(0, 0)) +
  coord_fixed() +
  labs(
    title = "W_trend-Correlation Matrix",
    x = "Eigenvector Index",
    y = "Eigenvector Index",
    fill = "W-Cor"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 8),
    panel.grid = element_blank()
  )
ggsave("Basin_figs/SSA_COR_matrix.Sol.trd.png")
# 1. Extract the reconstructed trend component vector
pairs.lst=list(trd=1:2,base =1:3,Har2=4:5,Har3=4:7,full=1:20)
rc.Medi.trd <- reconstruct(s.trd, groups = pairs.lst
)
pe.trd<-parestimate(s.trd, groups = pairs.lst,method = "esprit") #

pe.trd_tibble <- map_dfr(names(pe.trd), function(nm) {
  item <- pe.trd[[nm]]

  # Convert the fdimpars object to a data frame by extracting its internal structure or unclassing
  # Usually fdimpars objects contain a matrix or data frame of the estimates
  df<- tibble()

  df <- as.data.frame(unclass(item))
  df$component <- nm
  df<-df%>%dplyr::select(component,periods,moduli,rates)

  df
}, .id = NULL) %>%
  as_tibble()%>%subset(periods>0)

Medi.trd_rec=tibble(dt.mnth=Medi_anomaly$dt.mnth,
                    trd=unlist(rc.Medi.trd$trd),
                    base=unlist(rc.Medi.trd$base),   # 1098
                    Har2=unlist(rc.Medi.trd$Har2),   # 493  293
                    Har3=unlist(rc.Medi.trd$Har3),
                   full=unlist(rc.Medi.trd$full))
Medi.trd_rec%>%pivot_longer(cols=-dt.mnth,
                            names_to = "comps",
                            values_to = "trends")%>%
  ggplot(aes(x=dt.mnth,y=trends,col=comps))+geom_line()+
  labs(x=NULL,title="Solar Locked Anomaly Trend",
       subtitle= "Reconstructed Dominant Periods")
ggsave("Basin_figs/SSA_Reconstructed_Trend.png")



trd.har=pe.trd_tibble%>%subset(component %in% c("Har2","Har3","Har3"))
trd.har$component<-c("trd.Har2","trd.Har3.1","trd.Har3.2")
plt.sol.trd.har=Medi.trd_rec%>%dplyr::select(dt.mnth,base,Har2,Har3)%>%
  pivot_longer(cols=-dt.mnth,names_to = "components",values_to = "trd.sol")%>%
  ggplot(aes(x=dt.mnth,y=trd.sol,col=components))+
  geom_line()+
  labs(x=NULL,title="Dominant Trend (Long Periods)\nMediterranean Solar Locked ")

ggsave("Basin_figs/Sol.trd.harmon.png")

natr.harmonics=pe.trd_tibble %>%
  mutate(
    periods = round(periods, 1),
    moduli  = round(moduli, 3),
    rates   = round(rates, 5)
  ) %>% bind_rows(trd.har)%>%subset(abs(periods)<Inf)
natr.harmonics%>%
  kable(
    format = "markdown",
    col.names = c("Component", "Period (mo)", "Modulus", "Rate"),
    caption = "Estimated parameters for SSA oscillatory components."
  )
natr.harmonics
#===================
#========= SSA ===== decompose residuals
resds<-Medi_anomaly$residual
s.res <- ssa(resds, L = L)
# 1. Compute wcor
w.res <- wcor(s.res, groups = 1:20)
# 2. Extract matrix and convert to long-format tibble
w.res_mat <- as.matrix(w.res)

w.res_df <- expand.grid(F1 = 1:20, F2 = 1:20) %>%
  mutate(trd.value = abs(as.vector(w.res_mat)))
# 3. Plot with clear axes
ggplot(w.res_df, aes(x = F1, y = F2, fill = trd.value)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "blue", limits = c(0, 1)) +
  scale_x_continuous(breaks = 1:20, expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:20, expand = c(0, 0)) +
  coord_fixed() +
  labs(
    title = "W_trend-Correlation Matrix",
    x = "Eigenvector Index",
    y = "Eigenvector Index",
    fill = "W-Cor"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 8),
    panel.grid = element_blank()
  )


# 1. Extract the reconstructed trend component vector
pairs.lst=list(trd=1:2,base =3:4,Har2=5:6,Har3=7:10,full=1:20)
rc.Medi.res <- reconstruct(s.res, groups = pairs.lst
)
pe.res<-parestimate(s.res, groups = pairs.lst,method = "esprit") #
Medi.res_rec=tibble(dt.mnth=Medi_anomaly$dt.mnth,
                    trd=unlist(rc.Medi.res$trd),
                    base=unlist(rc.Medi.res$base),   # 1098
                    Har2=unlist(rc.Medi.res$Har2),   # 493  293
                    Har3=unlist(rc.Medi.res$Har3),
                    full=unlist(rc.Medi.res$full))

plt.sol.res<-  Medi.res_rec%>%pivot_longer(cols=-dt.mnth,
                            names_to="comps",
                            values_to = "resids")%>%
ggplot(aes(x=dt.mnth,y=resids,col=comps))+
  geom_line()+
  labs(x=NULL,title= "Mediterranean Dominant Quasi Harmonics",
       subtitle= "Rssa decomposed residuals")
ggsave("Basin_figs/Medi.sol.residuals.png")
plt.sol.res.base<-Medi.res_rec%>% dplyr::select(dt.mnth,base,Har2)%>%
  pivot_longer(cols=-dt.mnth,
                            names_to="comps",
                            values_to = "resids")%>%
  ggplot(aes(x=dt.mnth,y=resids,col=comps))+
  geom_line()+
  labs(x=NULL, title="Mediterranean Components base=3:4; Har2=5:6",
       subtitle = "residuals decomposed;Component trd= 1:2 suppressed ")
ggsave("Basin_figs/Medi_solar_resids_2.png")
Medi_anomaly$smth.anom<-NULL
saveRDS(Medi_anomaly,"data/Medi_anomaly.rds")
