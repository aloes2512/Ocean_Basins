library(tidyverse)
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
rc.res.tot<- reconstruct(s.res.tot, groups = list( main=1:2,
                                               Har.rsd2=3:4,
                                               Har.rsd3=5:6,
                                               Har.rsd4=7:8,
                                               rsds.full=1:20))
Pairs.lst=list(main=1:2,
               secnd=3:4,
               third=5:6,
               fourth=7:8,
               full=1:20)
rc.res.pairs<-reconstruct(s.res.tot,groups = Pairs.lst)

Pairs.tbl=tibble(dt.mnth=df_fit$dt.mnth,
                 main=unlist(rc.res.pairs$main),
                 secnd=unlist(rc.res.pairs$secnd),
                 third=unlist(rc.res.pairs$third),
                 fourth=unlist(rc.res.pairs$fourth))
Pairs.tbl%>%pivot_longer(cols=-dt.mnth,
                         names_to= "pair",
                         values_to= "strgth")%>%
  ggplot(aes(x=dt.mnth,y=strgth,col=pair))+geom_line()

per=parestimate(s.res.tot, groups = Pairs.lst,method = "esprit") #
per$main$periods # 572 48 years
per$secnd$periods # 1320 110 years
per$third$periods # 351 29 years
per$fourth$periods # 311 26 years
res.tot.rc.tbl=tibble(dt.mnth=df_fit$dt.mnth,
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
pe.trd <- parestimate(s.res.tot, groups = list(Trend.rsd=1:2,
                                           Har.rsd2=3:4,
                                           Har.rsd3=5:6,
                                           Har.rsd4=7:8,
                                           rsds.full=1:20))
pe.trd$Trend.rsd$periods
572/12 # Trend.res 48 Jahre
pe.trd$Har.rsd2$periods
1320/12. # Har Res2 110 Jahre
pe.trd$Har.rsd3$periods
351/12  # Har Res3 29 Jahre
pe.trd$Har.rsd4$periods
311/12 # Har Res 4 25 Jahre
#========================= Gemini proposed
# Decomposition with L = 600 (50 years)
L = 600 #600
s.res.tot60<-ssa(resds.total,L)
w.res.tot60<- wcor(s.res.tot60,groups = 1:20)%>%as.matrix()
w_df.resds60 <- expand.grid(F1 = 1:20, F2 = 1:20) %>%
  mutate(value = abs(as.vector(w.res.tot60)))
ggplot(w_df.resds60, aes(x = F1, y = F2, fill = value)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "brown", limits = c(0, 1)) +
  scale_x_continuous(breaks = 1:20, expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:20, expand = c(0, 0)) +
  coord_fixed() +
  labs(
    title = "W.resds-Correlation Matrix",
    subtitle=" L= 600",
    x = "Eigenvector Index",
    y = "Eigenvector Index",
    fill = "W-Cor"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 8),
    panel.grid = element_blank()
  )
pairs60.lst=list(main=1:2,
                 secnd=3:4,
                 third=10:11,
                 frth=14:15,
                 fth=16:17)
rc.pairs60<-reconstruct(s.res.tot,groups = pairs60.lst)

Pairs60.tbl=tibble(dt.mnth=df_fit$dt.mnth,
                 main=unlist(rc.pairs60$main),
                 secnd=unlist(rc.pairs60$secnd),
                 third=unlist(rc.pairs60$third),
                 fourth=unlist(rc.pairs60$frth),
                 fth=unlist(rc.pairs60$fth))

Pairs60.tbl%>%pivot_longer(cols=-dt.mnth,
                        values_to="resids",
                        names_to="comps")%>%
  ggplot(aes(x=dt.mnth,y=resids,col=comps))+
  geom_line()+
  labs(x=NULL,title = "Medi_total_Residuals",
                   subtitle="ssa decomposed L=600 and reconstructed")
# combine the first 4 components
rc.4domin60<-reconstruct(s.res.tot,groups = list(frst4=1:4))
principal.comp<-tibble(dt.mnth=df_fit$dt.mnth,
       dom4=unlist(rc.4domin60$frst4))
plt.princip.comp<-principal.comp%>%
  ggplot(aes(x=dt.mnth))+
  geom_line(aes(y=dom4))+
  labs(x=NULL,title = "Medi_Residuals Principal Component",
       subtitle="ssa decomposed L=600 and reconstructed 1:4")

ggsave("Basin_figs/Medi_principal.png") #Basin_figs/Medi_principal.png
Medi_trd_model<-readRDS("data/Medi_trd_model.rds")
Medi_trd_model<-Medi_trd_model%>%left_join(principal.comp)%>%rename("resd.dom"=dom4)

Medi_trd_model%>%saveRDS("data/Medi_trd_model.rds")
