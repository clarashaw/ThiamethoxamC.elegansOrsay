setwd("C:/R/Thrash")

library(ggplot2)
library(dplyr)
library(patchwork)
library(lme4)  # added for LRT p-values

# Load datasets
thrash_W <- read.csv("FBWthrashing.csv") %>% mutate(Trial = "Trial 1")
thrash_Y <- read.csv("FBYthrashing.csv") %>% mutate(Trial = "Trial 2")

# Combine
thrash <- bind_rows(thrash_W, thrash_Y)

# Calculate percent thrashing
thrash <- thrash %>%
  mutate(percent_thrashing = thrash / total * 100)

# p-values
thrash <- thrash %>%
  mutate(Treatment_num = as.numeric(gsub("[^0-9.]+","", as.character(Treatment))))

fmt_p <- function(p) if (is.na(p)) "p = NA" else if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)

# Head thrash rate
full_rate    <- lmer(thrashingR ~ Treatment_num + (1 | Trial), data = thrash, REML = FALSE)
reduced_rate <- lmer(thrashingR ~ 1 + (1 | Trial), data = thrash, REML = FALSE)
p_rate <- anova(reduced_rate, full_rate)$`Pr(>Chisq)`[2]
lab_rate <- fmt_p(p_rate)

# Percent thrashing
full_percent    <- lmer(percent_thrashing ~ Treatment_num + (1 | Trial), data = thrash, REML = FALSE)
reduced_percent <- lmer(percent_thrashing ~ 1 + (1 | Trial), data = thrash, REML = FALSE)
p_percent <- anova(reduced_percent, full_percent)$`Pr(>Chisq)`[2]
lab_percent <- fmt_p(p_percent)

# Common theme for axes and ticks (legend handled separately)
common_theme <- theme_bw() +
  theme(
    axis.ticks.x = element_line(color="black"), 
    axis.text = element_text(size=14, color="black"),
    axis.title = element_text(size=16, color="black"),
    plot.title = element_text(size=18, color="black")
  )

# Thrash rate plot
p1 <- ggplot(thrash, aes(x = factor(Treatment), y = thrashingR, fill = Trial)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8), alpha = 0.6) +
  labs(title = "Head thrash rate", y = "Head thrash rate (per minute)", x = "Thiamethoxam concentration (mg/L)", fill = "Trial") +
  common_theme +
  theme(legend.position = "none") +
  annotate("text", x = Inf, y = Inf, label = lab_rate, hjust = 1, vjust = 1, size = 5)

# Percent thrashing plot
p2 <- ggplot(thrash, aes(x = factor(Treatment), y = percent_thrashing, fill = Trial)) +
  geom_boxplot(position = position_dodge(width = 0.8)) +
  geom_jitter(position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8), alpha = 0.6) +
  labs(title = "Percent thrashing", y = "Percent thrashing (%)", x = "Thiamethoxam concentration (mg/L)") +
  common_theme +
  theme(legend.position = "right") +  # legend here only
  annotate("text", x = Inf, y = Inf, label = lab_percent, hjust = 1, vjust = 1, size = 5)

# Combine
final_plot <- p1 + p2 +
  plot_annotation(
    tag_levels = 'a',
    theme = theme(
      plot.title = element_text(size=18, face="bold", hjust=0.5),
      plot.caption = element_text(size=16, hjust=0.5)))

# Save 
ggsave("Thrashing_panel.png", final_plot, width = 12, height = 6, dpi = 300, units = "in")


#analysis:

library(dplyr)
library(lme4)
library(lmerTest)  

# combine data
thrash <- bind_rows(
  read.csv("FBWthrashing.csv") %>% mutate(Trial = "Trial 1"),
  read.csv("FBYthrashing.csv") %>% mutate(Trial = "Trial 2")
) %>%
  mutate( percent_thrashing = thrash / total * 100,
    Treatment_num = as.numeric(Treatment))

# Head thrash rate 
full_rate <- lmer(thrashingR ~ Treatment_num + (1 | Trial), data = thrash, REML = FALSE)
reduced_rate <- lmer(thrashingR ~ 1 + (1 | Trial), data = thrash, REML = FALSE)

# Lrt
anova(reduced_rate, full_rate)

# Slope estimate
summary(full_rate)$coefficients

# Percent thrashing 
full_percent <- lmer(percent_thrashing ~ Treatment_num + (1 | Trial), data = thrash, REML = FALSE)
reduced_percent <- lmer(percent_thrashing ~ 1 + (1 | Trial), data = thrash, REML = FALSE)

# Lrt
anova(reduced_percent, full_percent)

# Slope estimate
summary(full_percent)$coefficients
