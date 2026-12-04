# Medi_har.trd
library(itsmr)
Medi_anomaly<-readRDS("data/Mediterranean_dat.rds")
N=NROW(Medi_anomaly)
Medi_anomaly<-Medi_anomaly%>%
  mutate(hr.trd=hr(anomaly,N/1:10),
         smth.trd=smooth.fft(anomaly,f=0.01),
         poly5.trd=trend(anomaly,5),
         poly7.trd=trend(anomaly,7))
plt.trends=Medi_anomaly%>%ggplot(aes(x=dt.mnth))+
  geom_line(aes(y=hr.trd))+
  geom_line(aes(y=smth.trd),col=2)+
  geom_line(aes(y=poly5.trd),col=3)+
  geom_line(aes(y=poly7.trd),col=4)
# get solar trend from 02Medi_sol.trd.R df_sol
Medi_anomaly%>%left_join(df_sol)%>%dplyr::select(-c(Anomaly,anomaly))%>%
  pivot_longer(cols=-dt.mnth,names_to="Trends",values_to= "anoma")%>%
  ggplot((aes(x=dt.mnth,y=anoma,col=Trends)))+geom_line()
