# residual decompose 2nd step
library(tidyverse)
# Residuals of Richards_75.8harmonic.R
Medi_trd_model<-readRDS("data/Medi_trd_model.rds")
Medi_trd_model%>%ggplot(aes(x=dt.mnth))+
  geom_line(aes(y=anomaly),col="grey")+
  geom_line(aes(y=trend.fit),col=2)+
  geom_line(aes(y=resd.dom),col=3,lwd=2)+
 # geom_line(aes(y=trend.fit+resd.dom))+
  labs(x=NULL,title="Medianomaly + \ntrend and 2 dominant harmonics")
# costruct residuals
Medi_trd_model%>%
  mutate(resd2=anomaly-trend.fit-resd.dom)%>%
  ggplot(aes(x=dt.mnth))+geom_line(aes(y=resd2))
Resd2=Medi_trd_model$resd.dom
library(Rssa)
N<- length(Resd2)
L<- 600
s.res2<-ssa(Resd2,L=L)
w.res2<- wcor(s.res2,groups = 1:20)%>%as.matrix()
w_df.res2 <- expand.grid(F1 = 1:20, F2 = 1:20) %>%
  mutate(value = abs(as.vector(w.res2)))
ggplot(w_df.res2, aes(x = F1, y = F2, fill = value)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "blue", limits = c(0, 1)) +
  scale_x_continuous(breaks = 1:20, expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:20, expand = c(0, 0)) +
  coord_fixed() +
  labs(
    title = "W.res2-Correlation Matrix",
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
# make a scree plot
library(tidyverse)
library(Rssa)

# Quick built-in view of singular values (usually log scale by default)
plot(s.res2, type = "values", numvalues = 30)

# Explicit ggplot2 scree plot on a log scale (first 30 components)
scree_df <- tibble(
  index = seq_along(s.res2$sigma[seq_len(30)]),
  sigma = s.res2$sigma[seq_len(30)],
  var_share = (s.res2$sigma[seq_len(30)]^2) / sum(s.res2$sigma^2)
)

ggplot(scree_df, aes(x = index, y = sigma)) +
  geom_line() +
  geom_point(size = 2) +
  scale_y_log10() +
  labs(
    x = "Component index (i)",
    y = "Singular value (log10 scale)",
    title = "SSA Scree Plot for res2 (L = 600)"
  )
# the scree plot shows 4 correlated pairs
pairs.4= list(frst=1:2,scnd=3:4,thrd=5:6,frth=7:8,all=1:8)
rc.4res2=reconstruct(s.res2,groups=pairs.4)
tbl.4rc = tibble(dt.mnth=Medi_trd_model$dt.mnth,
                frst=unlist(rc.4res2$frst),
                scnd=unlist(rc.4res2$scnd),
                thrd=unlist(rc.4res2$thrd),
                ftrh=unlist(rc.4res2$frth),
                all=unlist(rc.4res2$all))
tbl.4rc %>%pivot_longer(cols=-dt.mnth,
                        names_to = "group",
                        values_to= "strght")%>%
  ggplot(aes(x=dt.mnth,y=strght,col=group))+
  geom_line()+
  labs(x=NULL,title = "Reidual 2 decomposed",
       subtitle = "first principal pairs and sum(=all)")

