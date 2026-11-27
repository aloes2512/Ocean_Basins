anomaly<-Medi_anomaly$anomaly
library(Rssa)
N=length(anomaly)
s.trd.sol<-ssa(anomaly,L=floor(N/3))
w.trd.sol <- wcor(s.trd.sol, groups = 1:20)
w_mat.trd <- as.matrix(w.trd.sol)
w_df.trd <- expand.grid(F1 = 1:20, F2 = 1:20) %>%
  mutate(value = abs(as.vector(w_mat.trd)))
ggplot(w_df.trd, aes(x = F1, y = F2, fill = value)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "black", limits = c(0, 1)) +
  scale_x_continuous(breaks = 1:20, expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:20, expand = c(0, 0)) +
  coord_fixed() +
  labs(
    title = "W.trd-Correlation Matrix",
    x = "Eigenvector Index",
    y = "Eigenvector Index",
    fill = "W-Cor"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 8),
    panel.grid = element_blank()
  )
rc.trd <- reconstruct(s.trd.sol, groups = list(Trend = 1:3,
                                           Har2=4:7,
                                           Har3=8:10,
                                           Har4=11:12,
                                           trd.full=1:40))
rc.tibble=tibble(dt.mnth=Medi_anomaly$dt.mnth,
                Trend=unlist(rc.trd$Trend),
                Har2=unlist(rc.trd$Har2),
                Har3=unlist(rc.trd$Har3))
rc.tibble%>%pivot_longer(cols=-dt.mnth,
                         names_to = "comps",
                         values_to= "anoma")%>%
  ggplot(aes(x=dt.mnth,y=anoma,col=comps))+geom_line()
# calculate period
pe.trd.sol <- parestimate(s.trd.sol, groups = list(trd=c(1:3),base=1:2,rst=2:3,Har1=(4:7),Har3= c(8,10)))
1095/12 # trend 1:3 =91.25 years
3045/12 # base 1:2 = 253
1673/12  #rst=2:3 =139
