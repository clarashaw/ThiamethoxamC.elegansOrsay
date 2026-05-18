# Gene expression panels
setwd("C:/R/Gene")

library(dplyr)
library(ggplot2)
library(patchwork)


FBU <- read.csv("FBU.csv") %>%
  filter(!is.na(Sample)) %>%
  group_by(Primer, Sample, Treatment, Virus) %>%
  summarize(Cq_mean = mean(Cq, na.rm = TRUE), .groups = 'drop') %>%
  mutate(
    Virus  = factor(recode(Virus, "n"="no", "y"="yes"), levels = c("no","yes")),
    Primer = recode(Primer, "KC291"="rps-20", "c17"="pals-5", "FSHR"="fshr", "SNB-1"="snb-1", "RAB10"="rab-10")
  )

# ---------- Helpers ----------
fmt_p <- function(p){
  if (length(p) == 0 || is.na(p)) "NA"
  else if (p < 0.001) "<0.001"
  else sprintf("%.3f", p)
}
p_from_drop1 <- function(dd, term){
  pcol <- intersect(colnames(dd), c("Pr(>Chi)", "Pr(Chi)"))
  if (length(pcol) == 0) return(NA_real_)
  i <- match(term, rownames(dd))
  if (is.na(i)) return(NA_real_)
  suppressWarnings(as.numeric(dd[i, pcol[1]]))
}

# Plot
plot_primer <- function(df, primer_name, ylab = NULL, show_xlabel = TRUE){
  df_sub <- df %>%
    filter(Primer == primer_name) %>%
    mutate(Treat_num = suppressWarnings(as.numeric(gsub("[^0-9.]+","", as.character(Treatment)))))
  
  m  <- lm(Cq_mean ~ Treat_num + Virus, data = df_sub)
  dd <- drop1(m, test = "Chisq")
  p_dose  <- p_from_drop1(dd, "Treat_num")
  p_virus <- p_from_drop1(dd, "Virus")
  
  lab_txt <- paste0("dose p=", fmt_p(p_dose), "\nvirus p=", fmt_p(p_virus))
  
  ggplot(df_sub, aes(x = factor(Treatment), y = Cq_mean, color = Virus)) +
    geom_jitter(width = 0.2, size = 2) +
    scale_y_reverse(limits = c(40, 15)) +
    scale_color_manual(values = c("yes" = "red", "no" = "blue")) +
    labs(
      title = primer_name,
      x = if (show_xlabel) "TMX concentration (mg/L)" else NULL,
      y = ylab,
      color = "Virus"
    ) +
    annotate("text", x = Inf, y = 15, label = lab_txt,
             hjust = 1, vjust = 1, size = 4.5, lineheight = 1.05) +
    theme_bw(base_size = 14) +
    theme(
      axis.text = element_text(color = "black"),
      axis.title.y = element_text(color = "black"),
      axis.title.x = element_text(color = "black"),
      plot.title = element_text(color = "black", hjust = 0.5),
      panel.grid.major = element_line(color = "grey80"),
      panel.grid.minor = element_line(color = "grey90"),
      legend.position = "right"
    )
}

# panels
ylab_text <- "Expression (Cq, ↓ = higher expression)"
plot_pals5 <- plot_primer(FBU, "pals-5", ylab = ylab_text)
plot_fshr  <- plot_primer(FBU, "fshr")
plot_snb1  <- plot_primer(FBU, "snb-1", ylab = ylab_text)
plot_rab10 <- plot_primer(FBU, "rab-10")

combined_panel <- (
  plot_pals5 + plot_fshr + plot_snb1 + plot_rab10
) +
  plot_layout(nrow = 2, guides = "collect") +
  plot_annotation(tag_levels = 'a') &
  theme(legend.position = "right")

ggsave("FBU_expression_panel_2x2.png",
       combined_panel,
       width = 10, height = 8, dpi = 300)
