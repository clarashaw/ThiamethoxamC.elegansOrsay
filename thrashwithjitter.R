# wd
setwd("C:/R/Thrash")

library(ggplot2)
library(dplyr)
library(patchwork)
library(lme4)

# helpers
se    <- function(x) sd(x, na.rm=TRUE) / sqrt())
fmt_p <- function(p) if (is.na(p)) "p = NA" else if (p < 0.001) "p < 0.001" else sprintf("p = %.3f", p)

# load + combine
thrash_W <- read.csv("FBWthrashing.csv") %>% mutate(Trial = "Trial 1")
thrash_Y <- read.csv("FBYthrashing.csv") %>% mutate(Trial = "Trial 2")
thrash <- bind_rows(thrash_W, thrash_Y) %>%
  mutate(
    percent_thrashing = thrash / total * 100,
    Treatment_num     = as.numeric(gsub("[^0-9.]+","", as.character(Treatment)))
  )

# LRT p-values (Trial as random intercept)
full_rate    <- glmer(thrashingR ~ Treatment_num + (1|Trial), data=thrash, family=poisson)
reduced_rate <- lmer(thrashingR ~ 1              + (1|Trial), data=thrash, REML=FALSE)
lab_rate     <- fmt_p(anova(reduced_rate, full_rate)$`Pr(>Chisq)`[2])

full_percent    <- lmer(percent_thrashing ~ Treatment_num + (1|Trial), data=thrash, REML=FALSE)
reduced_percent <- lmer(percent_thrashing ~ 1              + (1|Trial), data=thrash, REML=FALSE)
lab_percent     <- fmt_p(anova(reduced_percent, full_percent)$`Pr(>Chisq)`[2])

full_binomial    <- glmer(cbind(thrash, total-thrash) ~ Treatment_num + (1|Trial), data=thrash, family=binomial)

# summaries for mean ± SE (collapsed across trials, matching your other figures)
sum_rate <- thrash %>%
  group_by(Treatment) %>%
  summarise(mean = mean(thrashingR, na.rm=TRUE),
            se   = se(thrashingR), .groups="drop")

sum_percent <- thrash %>%
  group_by(Treatment) %>%
  summarise(mean = mean(percent_thrashing, na.rm=TRUE),
            se   = se(percent_thrashing), .groups="drop")

# theme
common_theme <- theme_bw() +
  theme(axis.text=element_text(size=14, color="black"),
        axis.title=element_text(size=16, color="black"),
        plot.title=element_text(size=18, color="black"))

# jitter + SE error bars (no boxplots), legend only on the second panel
p1 <- ggplot(thrash, aes(x=factor(Treatment), y=thrashingR, color=Trial)) +
  geom_jitter(position=position_jitterdodge(jitter.width=0.15, dodge.width=0.6), size=2, alpha=0.8) +
  geom_point(data=sum_rate, aes(x=factor(Treatment), y=mean), inherit.aes=FALSE, color="red", size=3) +
  geom_errorbar(data=sum_rate, aes(x=factor(Treatment), ymin=mean-se, ymax=mean+se),
                inherit.aes=FALSE, color="red", width=0.25) +
  labs(title="Head thrash rate", y="Head thrash rate (per minute)", x="Thiamethoxam concentration (mg/L)", color="Trial") +
  common_theme +
  theme(legend.position="none") +
  annotate("text", x=Inf, y=Inf, label=lab_rate, hjust=1, vjust=1, size=5)

p2 <- ggplot(thrash, aes(x=factor(Treatment), y=percent_thrashing, color=Trial)) +
  geom_jitter(position=position_jitterdodge(jitter.width=0.15, dodge.width=0.6), size=2, alpha=0.8) +
  geom_point(data=sum_percent, aes(x=factor(Treatment), y=mean), inherit.aes=FALSE, color="red", size=3) +
  geom_errorbar(data=sum_percent, aes(x=factor(Treatment), ymin=mean-se, ymax=mean+se),
                inherit.aes=FALSE, color="red", width=0.25) +
  labs(title="Percent thrashing", y="Percent thrashing (%)", x="Thiamethoxam concentration (mg/L)", color="Trial") +
  common_theme +
  theme(legend.position="right") +
  annotate("text", x=Inf, y=Inf, label=lab_percent, hjust=1, vjust=1, size=5)

# combine with one legend on the right
final_plot <- (p1 + p2) + plot_annotation(tag_levels="a") +
  plot_layout(guides="collect") & theme(legend.position="right")

# save
ggsave("Thrashing_panel.png", final_plot, width=12, height=6, dpi=300, units="in")

# quick stats (one-liners; lmer + drop1)
mod_rate    <- lmer(thrashingR        ~ Treatment_num + (1|Trial), data=thrash, REML=FALSE); drop1(mod_rate,    test="Chisq")
mod_percent <- lmer(percent_thrashing ~ Treatment_num + (1|Trial), data=thrash, REML=FALSE); drop1(mod_percent, test="Chisq")
