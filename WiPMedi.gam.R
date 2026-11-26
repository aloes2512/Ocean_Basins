# gam
library(mgcv)
library(minpack.lm)
Medi_anomaly=readRDS("data/Medi_anomaly.rds")
N<-NROW(Medi_anomaly) #2121
dt.mnth<-Medi_anomaly$dt.mnth
gam_model <- gam(anomaly ~ s(dt.mnth, k = 100, bs = "cc"), data = Medi_anomaly)
Medi_anomaly$gamtrd100<-predict(gam_model)
Medi_anomaly%>%ggplot(aes(x=dt.mnth))+
  geom_line(aes(y=gamtrd100,col="gam100.trd"))+
  geom_line(aes(y=trend.solar,col="trend.solar"))+
  labs(x="",
       title = "Trend-Comparison: GAM spline vs\n Solar-Power Phase-locked Trend")
# 3.2 train with half obs ("Solar_anomalies_extended.R")
N_train=floor(N/2) # 1060

dt.mnth[N_train] # 1938.25
df_train<-Medi_anomaly[1:N_train,]
#gam_full <- Medi_anomaly
# 2. GAM fit  cyclic  Splines (bs = "cc")

# k = 50 fits the  1905er trough perfect : cyclical smooth (bs = "cc"),
# fitting with Penalized Maximum Likelihood Estimation 90 parameters say beta 1 t0 beta 90
gam_train <- gam(anomaly ~ s(dt.mnth, k = 50, bs = "cc"), data = df_train)
Medi_anomaly$ext.train<-predict(gam_train, newdata = Medi_anomaly)
Medi_anomaly<-Medi_anomaly%>%mutate(trend.ind=anomaly-ext.train)
plt.medi.gam=Medi_anomaly%>%ggplot(aes(x=dt.mnth))+
  geom_line(aes(y=ext.train,col="train.ext"))+
  geom_line(aes(y=gamtrd100,col="gam.trd"))+
  #geom_line(aes(y=trend.ind,col="trend.ind"))+
  geom_vline(xintercept = dt.mnth[N_train],
             linetype = 2,col=2)+
  labs(x=NULL,
    title="Splitted anomaly: gam.trd/ Extdended train",
    subtitle="train defined: before 1938; dotted lines: correlation breaks")
# Rolling correlation
library(slider)
# Calculate the rolling correlation over a 132-month (11-year) window
# 'slide_index' passes a slice of the indices to your function
vector_obs<-Medi_anomaly$gamtrd100
vector_train<-Medi_anomaly$ext.train
rolling_corr <- slide_index_dbl(
  .x = 1:length(vector_obs),
  .i = 1:length(vector_obs),
  .f = function(idx) {
    # If the window doesn't have a full 11 years of data, return NA
    if(length(idx) < 132) return(NA)

    # Calculate simple vector correlation on the current slice of indices
    cor(vector_obs[idx], vector_train[idx])
  },
  .before = 131,   # Looks 131 steps backward + current step = 132 months
  .complete = TRUE # Automatically returns NA for incomplete windows at the start
)

RollingCor=tibble(Time=dt.mnth,rolling_corr=as.numeric(rolling_corr))
brk1<-dt.mnth[which.min(RollingCor$rolling_corr)]
brk2<-as.numeric(RollingCor%>%subset(dt.mnth>1975)%>%
  arrange(rolling_corr)%>%
  slice(1)%>%{.[1]}) #2009.5
brk3<-as.numeric(RollingCor%>%subset(dt.mnth>1975&dt.mnth<2008)%>%
                   arrange(rolling_corr)%>%
                   slice(1)%>%{.[1]}) #2001.7
plt.cor=RollingCor%>%ggplot(aes(x=Time,y=rolling_corr))+
  geom_line(col="blue")+
  geom_vline(xintercept = dt.mnth[N_train],
             linetype = 3,col=2)+
  geom_vline(xintercept=brk1,linetype = 2,col=2)+
  geom_vline(xintercept=brk2,linetype = 2,col=2)+
  labs(x=NULL,y="11-Year Rolling Correlation",
       title="Correlation of gam k=100 fitted observations\n  and train k=50 residuals")
plt.cor
round(c(brk1,brk2,brk3)) # 1955 2010 2002

plt.medi.gam+geom_vline(xintercept = round(c(brk1,brk2,brk3)),linetype = 3,col=2)
# Richards fit
Medi_df=Medi_anomaly%>%dplyr::select(dt.mnth,gamtrd100,anomaly)
# start with t0= brk3
fit_M_stability <- nlsLM(
  gamtrd100 ~ b+A*(1+exp(-B*(dt.mnth-t0)))^(-1/nu),
  data = Medi_df,
  start=list(b=0,A=1,B=0.1, t0= brk3,nu=1),
  control = nls.control(maxiter = 200)
)
coef(fit_M_stability) # t0 = 1900!!!!
AIC(fit_M_stability) # - 693.2493
summary(fit_M_stability)
# alternative fitting smoothed trd t0= brk3
fit_stability <- nlsLM(
  gamtrd100 ~ b+A*(1+exp(-B*(dt.mnth-brk3)))^(-1/nu),
  data = Medi_df,
  start=list(b=0,A=1,B=0.1,nu=1),
  control = nls.control(maxiter = 200)
)
coef(fit_stability)
summary(fit_stability)
AIC(fit_stability) # -683.0291
# try 2nd cor break
brk3<-as.numeric(RollingCor%>%subset(dt.mnth>1975&dt.mnth<2008)%>%
                   arrange(rolling_corr)%>%
                   slice(1)%>%{.[1]}) #2001.7
#  try t0=2000 and 2nd iteration
fit_stability2000 <- nlsLM(
  gamtrd100 ~ b+A*(1+exp(-B*(dt.mnth-2000)))^(-1/nu),
  data = Medi_df,
  start=list(b=0,A=1,B=0.1,nu=1),
  control = nls.control(maxiter = 200)
)
AIC(fit_stability2000) # -684.2383
coef2000<-coef(fit_stability2000)
# 2nd iteration keeping b,A,B,nu and let t0 optimize
b=as.numeric(coef2000["b"])
A=as.numeric(coef2000["A"])
B=as.numeric(coef2000["B"])
nu=as.numeric(coef2000["nu"])
fit_2nd <- nlsLM(

  gamtrd100 ~ b+A*(1+exp(-B*(dt.mnth-t0)))^(-1/nu),
  data = Medi_df,
  start=list(t0=2000),
  control = nls.control(maxiter = 200)
)
AIC(fit_2nd) # -693.141  ~  693.2442
coef(fit_2nd) # 1994.985
# 3rd iteration
fit_stability1995 <- nlsLM(
  gamtrd100 ~ b+A*(1+exp(-B*(dt.mnth-1994.985)))^(-1/nu),
  data = Medi_df,
  start=list(b=0,A=1,B=0.1,nu=1),
  control = nls.control(maxiter = 200)
)
AIC(fit_stability1995) # -687.1448
coef(fit_stability1995)
summary(fit_stability1995)
# best fit is fit 2nd!!!!!!
plt.medi.richards=tibble(dt.mnth=dt.mnth,
       richrds=predict(fit_stability1995)) %>%ggplot(aes(x=dt.mnth))+
  geom_line(aes(y=richrds,col="richrd"))
plt.medi.richards+geom_line(data=Medi_anomaly,aes(y=trend.solar,col="sol.lck.trd"))+
  labs(x=NULL,title="Mediterrean anomaly ",subtitle = "Richards & Trend (solar locked) fitted")


