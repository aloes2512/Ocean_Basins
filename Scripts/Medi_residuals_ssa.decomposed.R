# Residuals of Richards_75.8harmonic.R
source("Scripts/Richards_75.8harmonic.R")
df_fit<-df_fit%>%dplyr::mutate(
  fitted   = predict(m_75.8_trd.sol),
  resds.total    =resid(m_75.8_trd.sol))
# ssa decompose resds.total
resds.total<-df_fit$resds.total
library(Rssa)
L = floor(length(resds.total)/3) #707
s.res.tot<-ssa(resds.total,L)
w.res.tot<- wcor(s.res.tot,groups = 1:20)%>%as.matrix()
w_df.resds <- expand.grid(F1 = 1:20, F2 = 1:20) %>%
  mutate(value = abs(as.vector(w.res.tot)))
ggplot(w_df.resds, aes(x = F1, y = F2, fill = value)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "blue", limits = c(0, 1)) +
  scale_x_continuous(breaks = 1:20, expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:20, expand = c(0, 0)) +
  coord_fixed() +
  labs(
    title = "W.resds-Correlation Matrix",
    x = "Eigenvector Index",
    y = "Eigenvector Index",
    fill = "W-Cor"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 8),
    panel.grid = element_blank()
  )
rc.res.tot<- reconstruct(s.res.tot, groups = list( Trend.rsd=1:2,
                                               Har.rsd2=3:7,
                                               Har.rsd3=4:6,
                                               Har.rsd4=8:9,
                                               rsds.full=1:40))
res.tot.rc.tbl=tibble(dt.mnth=df_fit$t,
                    base=unlist(rc.res.tot$Trend.rsd),
                    Har2=unlist(rc.res.tot$Har.rsd2),
                    Har3=unlist(rc.res.tot$Har.rsd3),
                    Har4=unlist(rc.res.tot$Har.rsd4),
                    Full=unlist(rc.res.tot$rsds.full))
plt_ssa.res.tot<-res.tot.rc.tbl%>%pivot_longer(cols=-dt.mnth,
                            values_to="resids",
                            names_to="comps")%>%
  ggplot(aes(x=dt.mnth,y=resids,col=comps))+
  geom_line()+
  labs(x=NULL,title = "Medi_total_Residuals",
       subtitle="ssa decomposed and reconstructed")
pe.trd <- parestimate(s.trd, groups = list(Trend.rsd=1:2,
                                           Har.rsd2=3:7,
                                           Har.rsd3=4:6,
                                           Har.rsd4=8:9,

                                                                                      rsds.full=1:40))
3451/12 # Trend.res 287 Jahre
476/12. # Har Res2 39.66 Jahre
312/12  # Har Res3 26 Jahre
342.7/12 # Har Res 4 28.5 Jahre
