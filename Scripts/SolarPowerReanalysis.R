power <- S_power_variation$SI
N.pw <- length(power)        # 2507
L.pw <- floor(N.pw / 3)      # 835
s.pw <- ssa(power, L = L.pw)
w.pw <- as.matrix(wcor(s.pw, groups = 1:20))

wcor.plt <- function(w.pw) {
  w.pw <- as.matrix(w.pw)
  dims <- dim(w.pw)

  df_wcor <- expand.grid(
    F1 = seq_len(dims[1]),
    F2 = seq_len(dims[2])
  )
  df_wcor$Wcor <- as.vector(w.pw)

  ggplot2::ggplot(
    df_wcor,
    ggplot2::aes(x = F1, y = F2, fill = Wcor)
  ) +
    ggplot2::geom_tile() +
    ggplot2::scale_fill_gradient(low = "white", high = "darkred") +
    ggplot2::scale_x_continuous(breaks = seq_len(dims[1]), expand = c(0, 0)) +
    ggplot2::scale_y_continuous(breaks = seq_len(dims[2]), expand = c(0, 0)) +
    ggplot2::coord_fixed() +
    ggplot2::labs(
      title = "W-Correlation Matrix",
      x = "Component",
      y = "Component",
      fill = "W-corr"
    ) +
    ggplot2::theme_minimal(base_size = 10)
}

wcor.plt(w.pw)
pairs.pw<- list(trd=1:2,base=1:4,scnd=5:6,thrd=7:8,frth=7:10,fth=11:12)
pw.per<-parestimate(s.pw, groups = pairs.pw, method = "esprit")
trd.per=129.5/12 # 10.79
base.per=mean(128,147)/12 # 10.66
scnd.per= 1129/12 # 94 yrs
thrd.per= 94/12 # 7.8
frth.per= mean(100,127)/12 # 8.33
fth.per= 65/12 # 5.4 yrs
