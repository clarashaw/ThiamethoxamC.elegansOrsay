setwd("C:/R/Timing")

library(readr); library(dplyr); library(ggplot2); library(patchwork)

compute_all <- function(df){
  mean_dCq0 <- df %>% mutate(Delta_Cq = Cq - Cqn) %>%
    filter(Conc == 0) %>% summarise(m = mean(Delta_Cq, na.rm = TRUE)) %>% pull(m)
  df %>%
    mutate(
      Delta_Cq     = Cq - Cqn,             # delta cq
      ddct_norm    = Delta_Cq - mean_dCq0, # delta delta cq
      fold_norm    = 2^(-ddct_norm),       # fold change
      log2FC_norm  = log2(fold_norm)       # log2 fc
    )
}

# p label
p_lab <- function(p){
  if (is.na(p)) "p = NA" else if (p < 0.001) "p < 0.001" else paste0("p = ", sprintf("%.3f", p))}

# standard error
se <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(is.finite(x)))

# plot  
make_plot <- function(data, yvar, title_text, subtitle_text, x_title, y_lab, p_label, reverse_y=FALSE){
  dat <- data %>% select(Conc, y = {{yvar}}) %>% filter(is.finite(Conc), is.finite(y))
  
  # mean ± SE by concentration
  sum_df <- dat %>%
    group_by(Conc) %>%
    summarise(mean = mean(y, na.rm = TRUE),
              se   = se(y),
              .groups = "drop")
  
  xr <- range(dat$Conc, na.rm = TRUE); yr <- range(dat$y, na.rm = TRUE)
  x_pos <- xr[2] - 0.02*diff(xr)
  y_pos <- if (reverse_y) yr[1] + 0.02*diff(yr) else yr[2] - 0.02*diff(yr)
  
  g <- ggplot() +
    geom_jitter(data = dat, aes(x = Conc, y = y), width = 20, size = 3, alpha = 0.8) +
    geom_smooth(data = dat, aes(x = Conc, y = y), method = "lm", se = TRUE, linewidth = 1) +
    geom_point(data = sum_df, aes(x = Conc, y = mean), color = "red", size = 3) +
    geom_errorbar(data = sum_df,
                  aes(x = Conc, ymin = mean - se, ymax = mean + se),
                  color = "red", width = 0.3) +
    annotate("text", x = x_pos, y = y_pos, label = p_label, hjust = 1, vjust = 1, size = 4.5) +
    labs(title = title_text, subtitle = subtitle_text, x = x_title, y = y_lab) +
    scale_x_continuous(breaks = sort(unique(dat$Conc))) +
    theme_bw(base_size = 14) +
    theme(axis.text = element_text(size = 12, color = "black"),
          axis.title.x = element_text(size = 14),
          axis.title.y = element_text(size = 14),
          plot.title = element_text(size = 16),
          plot.subtitle = element_text(size = 12))
  if (reverse_y) g <- g + scale_y_reverse()
  g
}

# labels
ylab_cq   <- expression(C[q])
ylab_norm <- expression(log[2]*"(Fold change, " * Delta*Delta*C[q]*")")
xlab_txt  <- "Thiamethoxam concentration (mg/L)"
seq_top    <- "28 hr OrV - 28 hr TMX"
seq_bottom <- "28 hr TMX - 28 hr OrV"

# top
FBR <- read_csv("FBRamp.csv") %>% compute_all()
p_top_cq   <- coef(summary(lm(Cq          ~ Conc, data = FBR)))["Conc","Pr(>|t|)"]
p_top_cqn  <- coef(summary(lm(Cqn         ~ Conc, data = FBR)))["Conc","Pr(>|t|)"]
p_top_norm <- coef(summary(lm(log2FC_norm ~ Conc, data = FBR)))["Conc","Pr(>|t|)"]

# bottom
FBS <- read_csv("FBSamp.csv") %>% compute_all()
p_bot_cq   <- coef(summary(lm(Cq          ~ Conc, data = FBS)))["Conc","Pr(>|t|)"]
p_bot_cqn  <- coef(summary(lm(Cqn         ~ Conc, data = FBS)))["Conc","Pr(>|t|)"]
p_bot_norm <- coef(summary(lm(log2FC_norm ~ Conc, data = FBS)))["Conc","Pr(>|t|)"]

# make a–f (same annotations, SE bars)
a <- make_plot(FBR, Cq,          seq_top,        "",           xlab_txt, ylab_cq,   p_lab(p_top_cq),   reverse_y=TRUE)
b <- make_plot(FBR, Cqn,         "rps-20 (Cqn)", seq_top,      xlab_txt, ylab_cq,   p_lab(p_top_cqn),  reverse_y=TRUE)
c <- make_plot(FBR, log2FC_norm, "Normalized",   seq_top,      xlab_txt, ylab_norm, p_lab(p_top_norm), reverse_y=FALSE)

d <- make_plot(FBS, Cq,          seq_bottom,     "",           xlab_txt, ylab_cq,   p_lab(p_bot_cq),   reverse_y=TRUE)
e <- make_plot(FBS, Cqn,         "rps-20 (Cqn)", seq_bottom,   xlab_txt, ylab_cq,   p_lab(p_bot_cqn),  reverse_y=TRUE)
f <- make_plot(FBS, log2FC_norm, "Normalized",   seq_bottom,   xlab_txt, ylab_norm, p_lab(p_bot_norm), reverse_y=FALSE)

# save panels
panel_ad   <- (a + d) + plot_annotation(tag_levels = "a")
ggsave("Timing_a_d_panel.png", panel_ad, width = 12, height = 6, dpi = 300)

panel_bcef <- ((b + c) / (e + f)) + plot_annotation(tag_levels = "a")
ggsave("Timing_bcef_2rows.png", panel_bcef, width = 12, height = 10, dpi = 300)

# stats
fit_top_cq   <- lm(Cq          ~ Conc, data = FBR)          # panel a
fit_top_cqn  <- lm(Cqn         ~ Conc, data = FBR)          # panel b
fit_top_norm <- lm(log2FC_norm ~ Conc, data = FBR)          # panel c

fit_bot_cq   <- lm(Cq          ~ Conc, data = FBS)          # panel d
fit_bot_cqn  <- lm(Cqn         ~ Conc, data = FBS)          # panel e
fit_bot_norm <- lm(log2FC_norm ~ Conc, data = FBS)          # panel f

model_stats <- function(fit, panel){
  s  <- summary(fit)
  co <- coef(s)["Conc", ]
  df  <- df.residual(fit); tcv <- qt(0.975, df)
  ci_lo <- unname(co["Estimate"] - tcv * co["Std. Error"])
  ci_hi <- unname(co["Estimate"] + tcv * co["Std. Error"])
  data.frame(
    panel    = panel,
    estimate = unname(co["Estimate"]),
    ci_lo    = ci_lo,
    ci_hi    = ci_hi,
    t        = unname(co["t value"]),
    p        = unname(co["Pr(>|t|)"]),
    N        = nobs(fit),
    R2       = unname(s$r.squared),
    check.names = FALSE
  )
}

stats_tbl <- dplyr::bind_rows(
  model_stats(fit_top_cq,   "a  (Cq)  OrV→TMX"),
  model_stats(fit_top_cqn,  "b  (Cqn) OrV→TMX"),
  model_stats(fit_top_norm, "c  (log2FC) OrV→TMX"),
  model_stats(fit_bot_cq,   "d  (Cq)  TMX→OrV"),
  model_stats(fit_bot_cqn,  "e  (Cqn) TMX→OrV"),
  model_stats(fit_bot_norm, "f  (log2FC) TMX→OrV")
)

print(stats_tbl, row.names = FALSE, digits = 4)
