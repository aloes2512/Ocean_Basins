source("Scripts/Medi_anomaly.R")

library(minpack.lm)
library(tibble)
library(purrr)

# 1. Prepare data (dt.mnth is in decimal years)
df_fit <- tibble(
  t     = Medi_anomaly$dt.mnth,
  y_1_2 = unlist(Medi.trd_rec$trd),
  y_1_3 = unlist(Medi.trd_rec$base)
)

# 2. Standalone function: fit simple logistic (nu = 1)
fit_logistic_step <- function(t_vec, y_vec) {
  df_tmp <- data.frame(t = t_vec, y = y_vec)

  minpack.lm::nlsLM(
    formula = y ~ A + (K - A) / (1 + exp(-B * (t - t0))),
    data    = df_tmp,
    start   = list(
      A  = min(y_vec, na.rm = TRUE),
      K  = max(y_vec, na.rm = TRUE) + 0.5,
      B  = 0.10,
      t0 = stats::median(t_vec, na.rm = TRUE)
    ),
    control = minpack.lm::nls.lm.control(maxiter = 500)
  )
}

# 3. Standalone function: fit Richards with B fixed from logistic step
fit_richards_fixed_b <- function(t_vec, y_vec, b_fixed, init_log) {
  df_tmp <- data.frame(
    t       = t_vec,
    y       = y_vec,
    b_fixed = b_fixed
  )

  minpack.lm::nlsLM(
    formula = y ~ A + (K - A) / (1 + nu * exp(-b_fixed * (t - t0)))^(1 / nu),
    data    = df_tmp,
    start   = list(
      A  = init_log[["A"]],
      K  = init_log[["K"]],
      nu = 1.0,
      t0 = init_log[["t0"]]
    ),
    lower   = c(A = -3, K = 0.2, nu = 0.05, t0 = min(t_vec, na.rm = TRUE)),
    upper   = c(A =  1, K = 8.0, nu = 10.0, t0 = max(t_vec, na.rm = TRUE) + 50),
    control = minpack.lm::nls.lm.control(maxiter = 500)
  )
}

# 4. Standalone function: fit Richards + linear-phase harmonic for one period P_val
fit_rich_harm_single_p <- function(t_vec, y_vec, b_fixed, init_rich, p_val) {
  w <- 2 * pi / p_val
  df_tmp <- data.frame(
    t       = t_vec,
    y       = y_vec,
    b_fixed = b_fixed,
    c_wt    = cos(w * t_vec),
    s_wt    = sin(w * t_vec)
  )

  minpack.lm::nlsLM(
    formula = y ~ A + (K - A) / (1 + nu * exp(-b_fixed * (t - t0)))^(1 / nu) +
      alpha * c_wt + beta * s_wt,
    data    = df_tmp,
    start   = list(
      A     = init_rich[["A"]],
      K     = init_rich[["K"]],
      nu    = init_rich[["nu"]],
      t0    = init_rich[["t0"]],
      alpha = 0.02,
      beta  = 0.02
    ),
    lower   = c(A = -3, K = 0.2, nu = 0.05, t0 = min(t_vec, na.rm = TRUE), alpha = -2, beta = -2),
    upper   = c(A =  1, K = 8.0, nu = 10.0, t0 = max(t_vec, na.rm = TRUE) + 50, alpha = 2, beta = 2),
    control = minpack.lm::nls.lm.control(maxiter = 500, ftol = 1e-8, ptol = 1e-8)
  )
}

# 5. Standalone function: summarize one fitted model into a 1-row tibble
summarize_period_fit <- function(fit_obj, p_val) {
  if (is.null(fit_obj)) {
    return(tibble(
      period_yr = p_val,
      converged = FALSE,
      rss       = NA_real_,
      sigma     = NA_real_,
      amp_C     = NA_real_,
      K_est     = NA_real_,
      t0_est    = NA_real_
    ))
  }

  cf <- stats::coef(fit_obj)
  sm <- summary(fit_obj)

  tibble(
    period_yr = p_val,
    converged = TRUE,
    rss       = sum(stats::residuals(fit_obj)^2),
    sigma     = sm$sigma,
    amp_C     = sqrt(cf[["alpha"]]^2 + cf[["beta"]]^2),
    K_est     = cf[["K"]],
    t0_est    = cf[["t0"]]
  )
}

# --- Step-by-step execution on y_1_2 ---
m_log_1_2  <- fit_logistic_step(df_fit$t, df_fit$y_1_2)
p_log_1_2  <- stats::coef(m_log_1_2)
b_fix_1_2  <- p_log_1_2[["B"]]

m_rich_1_2 <- fit_richards_fixed_b(df_fit$t, df_fit$y_1_2, b_fix_1_2, p_log_1_2)
p_rich_1_2 <- stats::coef(m_rich_1_2)

# Single test at P = 85 years (without tryCatch first, so any message is visible)
m_85_1_2 <- fit_rich_harm_single_p(
  t_vec     = df_fit$t,
  y_vec     = df_fit$y_1_2,
  b_fixed   = b_fix_1_2,
  init_rich = p_rich_1_2,
  p_val     = 85
)
summary(m_85_1_2)

# Sweep periods from 80 to 90 years in 0.5-year steps
p_grid <- seq(from = 85, to = 90, by = 0.1)

scan_85_1_2 <- purrr::map(p_grid, function(p_step) {
  m_step <- tryCatch(
    fit_rich_harm_single_p(
      t_vec     = df_fit$t,
      y_vec     = df_fit$y_1_2,
      b_fixed   = b_fix_1_2,
      init_rich = p_rich_1_2,
      p_val     = p_step
    ),
    error = function(e) NULL
  )
  summarize_period_fit(m_step, p_step)
}) |>
  purrr::list_rbind()

print(scan_85_1_2, n = Inf)

# checking Minimum at 81.5
m_81_1_2 <- fit_rich_harm_single_p(
  t_vec     = df_fit$t,
  y_vec     = df_fit$y_1_2,
  b_fixed   = b_fix_1_2,
  init_rich = p_rich_1_2,
  p_val     = 81.5
)
summary(m_81_1_2)

library(tidyverse)
library(patchwork) # optional; remove if combining via cowplot or separate plots

# Build a clean data frame with fitted values and residuals from m_85_1_2
df_plot <- df_fit |>
  dplyr::select(t, y_1_2) |>
  dplyr::mutate(
    fitted   = stats::fitted(m_85_1_2),
    residual = stats::residuals(m_85_1_2)
  )

# Reshape for clean legend mapping in the upper panel
df_long <- df_plot |>
  tidyr::pivot_longer(
    cols      = c(y_1_2, fitted),
    names_to  = "series",
    values_to = "value"
  ) |>
  dplyr::mutate(
    series = dplyr::recode(
      series,
      y_1_2  = "SSA 1:2 (input)",
      fitted = "Richards + 81.5-yr harmonic"
    )
  )

# Panel 1: Series vs. fitted model
p_fit <- ggplot2::ggplot(df_long, aes(x = t, y = value, color = series, linetype = series)) +
  ggplot2::geom_line(linewidth = 0.9) +
  ggplot2::scale_color_manual(
    values = c(
      "SSA 1:2 (input)"               = "#1B7837",
      "Richards + 81.5-yr harmonic"   = "#D95F02"
    )
  ) +
  ggplot2::scale_linetype_manual(
    values = c(
      "SSA 1:2 (input)"               = "solid",
      "Richards + 81.5-yr harmonic"   = "dashed"
    )
  ) +
  ggplot2::labs(
    title    = "Mediterranean SST Trend (SSA 1:2) with Richards + 81.5-Year Harmonic Fit",
    subtitle = "B fixed from initial logistic; A, K, nu, t0, alpha, beta fitted via nlsLM",
    x        = NULL,
    y        = "Anomaly",
    color    = NULL,
    linetype = NULL
  ) +
  ggplot2::theme_minimal(base_size = 12) +
  ggplot2::theme(legend.position = "top")

# Panel 2: Trend-Residuals over time
p_res <- ggplot2::ggplot(df_plot, ggplot2::aes(x = t, y = residual)) +
  ggplot2::geom_hline(yintercept = 0, linetype = "dotted", color = "grey40") +
  ggplot2::geom_line(color = "#2B5C8F", linewidth = 0.75) +
  ggplot2::labs(
    title = "Trend-Residuals (SSA 1:2 minus Fitted Model)",
    x     = "Year (decimal)",
    y     = "Residual"
  ) +
  ggplot2::theme_minimal(base_size = 12)

# Combine stacked panels (or print p_fit and p_res separately if patchwork is not installed)
p_fit / p_res + patchwork::plot_layout(heights = c(2, 1))
# =========
# RESIDUALS
colnames(df_plot) #  t ; y_1_2; fitted (richards)
colnames(df_fit) # t ; y_1_2; y_1_3 (ssa reconstructed 1:2; 1:3)
colnames(Medi_anomaly)
df_plot%>%ggplot(aes(x=t))+geom_line(aes(y=fitted))
df_full=Medi_anomaly%>% left_join(df_plot,by=c("dt.mnth"="t"))%>%
  dplyr::select(dt.mnth,anomaly,"trd.rich"=fitted)
df_full%>%ggplot(aes(x=dt.mnth))+
  geom_point(aes(y=anomaly),col="grey",size=0.3)+
  geom_line(aes(y=trd.rich,col="trd.rich"))+
  labs(x=NULL,title="Mediterranean Anomaly vs.",
       subtitle="Richards + 81.5-yr harmonic ") #"Richards + 81.5-yr harmonic"
df_full<-df_full%>%mutate(total.resds=anomaly-trd.rich)
df_full%>%ggplot(aes(x=dt.mnth))+
  geom_point(aes(y=anomaly),col="grey",size=0.3)+

  geom_point(aes(y=total.resds,col="tot.res"),
             size = 0.5,shape = 1)+
  geom_line(aes(y=trd.rich,col="trd.rich"),lwd= 1.2)
# ssa decomposition
N=NROW(df_full) # 2122
K= floor(N/3) # 707
resd_vect<-df_full$total.resds
s.resd=ssa(resd_vect,K)
w.resd <-wcor(s.resd, groups = 1:20)
# 2. Extract matrix and convert to long-format tibble
w_mat.resd <- as.matrix(w.resd)
w_df.resd <- expand.grid(F1 = 1:20, F2 = 1:20) %>%
  mutate(value = abs(as.vector(w_mat.resd)))
# plot
# 3. Plot with clear axes
ggplot(w_df.resd, aes(x = F1, y = F2, fill = value)) +
  geom_tile() +
  scale_fill_gradient(low = "white", high = "black", limits = c(0, 1)) +
  scale_x_continuous(breaks = 1:20, expand = c(0, 0)) +
  scale_y_continuous(breaks = 1:20, expand = c(0, 0)) +
  coord_fixed() +
  labs(
    title = "W.resd-Correlation Matrix",
    x = "Eigenvector Index",
    y = "Eigenvector Index",
    fill = "W-Cor"
  ) +
  theme_minimal() +
  theme(
    axis.text = element_text(size = 8),
    panel.grid = element_blank()
  )
# Extract the reconstructed resd component vectors
rc.resds.total <- reconstruct(s.resd, groups = list(Har1 = 1:2,
                                           Har2=3:4,
                                           Har3=5:6,
                                           Har4=7:8,
                                           trd.full=1:40))
Resd.rc=tibble(dt.mnth=Medi_anomaly$dt.mnth,
                Har1=unlist(rc.resds.total$Har1),
                Har2=unlist(rc.resds.total$Har2),
                Har3=unlist(rc.resds.total$Har3),
                Har4=unlist(rc.resds.total$Har4),
                FULL=unlist(rc.resds.total$trd.full)
                )
Resd.rc%>%dplyr::select(-FULL)%>%
                      pivot_longer(cols=-dt.mnth,
                       names_to = "harmon",
                       values_to = "Res.amp")%>%
  ggplot(aes(x=dt.mnth,y=Res.amp,col=harmon))+
  geom_line()+
  labs(x=NULL,title="Mediterranean Residuals Decomposed",
       subtitle="Component Pairs: 1:2; 3:4; 5:6; 7:8")
# pairs list combined
pairs.comb=c(1,2,5,6)
rc.resds.total <- reconstruct(s.resd, groups =list(Har.cmb=pairs.comb))
Resd.comb=tibble(dt.mnth=Medi_anomaly$dt.mnth,
                 Har.cmb=unlist(rc.resds.total$Har.cmb))
Resd.comb%>%ggplot(aes(x=dt.mnth,y=Har.cmb))+geom_line()
dom.pairs=list(Har1=1:2,Har2=3:4,Har3=5:6,Har4=7:8)
p_dom=parestimate(s.res,groups=dom.pairs,method="esprit")
