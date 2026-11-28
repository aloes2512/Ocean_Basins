# Residuals of Richards_75.8harmonic.R
source("Scripts/Richards_75.8harmonic.R")
df_fit<-df_fit%>%dplyr::mutate(
  fitted   = predict(m_75.8_trd.sol),
  resds_75.8    =resid(m_75.8_trd.sol))
# ssa decompose resds_75.8
Resds_75.8<-df_fit$resds_75.8
library(Rssa)
L = floor(length(Resds_75.8)/3) #707
s.res75<-ssa(Resds_75.8,L)
w.res75<- wcor(s.res75,groups = 1:20)%>%as.matrix()
w_df.resds <- expand.grid(F1 = 1:20, F2 = 1:20) %>%
  mutate(value = abs(as.vector(w.res75)))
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
rc.res75<- reconstruct(s.res75, groups = list( Trend.rsd=1:2,
                                               Har.rsd2=3:7,
                                               Har.rsd3=4:6,
                                               Har.rsd4=8:9,
                                               rsds.full=1:40))
Res75.rc.tbl=tibble(dt.mnth=df_fit$t,
                    base=unlist(rc.res75$Trend.rsd),
                    Har2=unlist(rc.res75$Har.rsd2),
                    Har3=unlist(rc.res75$Har.rsd3),
                    Har4=unlist(rc.res75$Har.rsd4),
                    Full=unlist(rc.res75$rsds.full))
Res75.rc.tbl%>%pivot_longer(cols=-dt.mnth,
                            values_to="resids",
                            names_to="comps")%>%
  ggplot(aes(x=dt.mnth,y=resids,col=comps))+
  geom_line()
pe.trd <- parestimate(s.trd, groups = list(Trend.rsd=1:2,
                                           Har.rsd2=3:7,
                                           Har.rsd3=4:6,
                                           Har.rsd4=8:9,
                                           rsds.full=1:40))
3451/12 # Trend.res 287 Jahre
476/12. # Har Res2 39.66 Jahre
312/12  # Har Res3 26 Jahre
342.7/12 # Har Res 4 28.5 Jahre
