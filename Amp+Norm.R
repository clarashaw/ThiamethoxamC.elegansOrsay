# wd
setwd("C:/R/Amplification")

# pkgs
packages <- c("readr","dplyr","ggplot2","lme4","patchwork")
for(p in packages){ if(!require(p, character.only=TRUE)) install.packages(p) }
lapply(packages, library, character.only=TRUE)

# colors
trial_colors <- c("1"="#F0A202","2"="#E377C2","3"="#4DAF4A","4"="#984EA3")
pos_jit <- position_jitter(width = 20, height = 0)

# standard error
se <- function(x) sd(x, na.rm=TRUE) / sqrt(n()) # This function has a sum rather than a count in the denomiator


# PANEL a — Raw Viral Amplification 
amp_raw <- read_csv("simultaneousamp.csv") %>%
  filter(Virus != "n", Trial %in% c(1,2,5,6)) %>%
  mutate(Trial = recode(as.character(Trial), "5"="3", "6"="4")) %>%
  group_by(Sample, Conc, Trial) %>%
  summarise(Cq = mean(Cq, na.rm = TRUE), .groups="drop") %>%
  mutate(Trial = factor(Trial, levels = c("1","2","3","4")))

sum_amp <- amp_raw %>%
  group_by(Conc) %>%
  summarise(mean_cq = mean(Cq, na.rm=TRUE),
            se_cq   = se(Cq),
            .groups="drop")

mod_amp <- lmer(Cq ~ Conc + (1|Trial), data = amp_raw, REML = FALSE)
lrt_amp <- drop1(mod_amp, test = "Chisq")
p_amp_val <- lrt_amp$`Pr(Chi)`[rownames(lrt_amp)=="Conc"]
lab_amp <- ifelse(is.na(p_amp_val), "p = NA",
                  ifelse(p_amp_val < 0.001, "p < 0.001",
                         sprintf("p = %.3f", p_amp_val)))

xpos_a <- max(amp_raw$Conc, na.rm = TRUE)
ypos_a <- min(amp_raw$Cq,   na.rm = TRUE)

p_amp <- ggplot(amp_raw, aes(Conc, Cq, color = Trial)) +
  geom_point(size = 2, position = pos_jit) +
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  geom_point(data = sum_amp, aes(Conc, mean_cq),
             color = "red", size = 3, inherit.aes = FALSE) +
  geom_errorbar(data = sum_amp,
                aes(Conc, ymin = mean_cq - se_cq, ymax = mean_cq + se_cq),
                color = "red", width = 0.3, inherit.aes = FALSE) +
  scale_color_manual(values = trial_colors, name = "Trial") +
  scale_y_reverse() +
  labs(title = "TMX + OrV: Raw Viral Amplification",
       x = "Thiamethoxam concentration (mg/L)",
       y = expression("Mean " * C[q])) +
  annotate("text", x = xpos_a, y = ypos_a, label = lab_amp,
           hjust = 1, vjust = 1, size = 5) +
  theme_bw(base_size = 14) +
  theme(axis.text=element_text(color="black"),
        axis.title=element_text(color="black"),
        title=element_text(color="black"))

ggsave("panel_a_amp_cq.png", p_amp, width = 7, height = 6, dpi = 300)

# PANEL b — Normalized 
norm <- read_csv("simultaneousamp.csv") %>%
  filter(Trial %in% c(1,2,5,6)) %>%
  mutate(Trial = recode(as.character(Trial), "5"="3", "6"="4")) %>%
  group_by(Sample, Conc, Trial) %>%
  summarise(mean_Cq  = mean(Cq,  na.rm = TRUE),
            mean_Cqn = mean(Cqn, na.rm = TRUE),
            .groups  = "drop") %>%
  mutate(Trial = factor(Trial, levels = c("1","2","3","4")),
         Delta_Cq = mean_Cq - mean_Cqn)

ctrl_mean <- mean(norm$Delta_Cq[norm$Conc == 0], na.rm = TRUE)
norm <- norm %>%
  mutate(ddct = Delta_Cq - ctrl_mean,
         log2FC = 2^-(ddct)) #Should this be 2^-ddct (for fold change)

sum_norm <- norm %>%
  group_by(Conc) %>%
  summarise(mean_log2FC = mean(log2FC, na.rm=TRUE),
            se_log2FC   = se(log2FC),
            .groups="drop")

mod_norm <- lmer(log2FC ~ Conc + (1|Trial), data = norm, REML = FALSE)
lrt_norm <- drop1(mod_norm, test = "Chisq")
p_norm_val <- lrt_norm$`Pr(Chi)`[rownames(lrt_norm)=="Conc"]
lab_norm <- ifelse(is.na(p_norm_val), "p = NA",
                   ifelse(p_norm_val < 0.001, "p < 0.001",
                          sprintf("p = %.3f", p_norm_val)))

xpos_b <- max(norm$Conc,   na.rm = TRUE)
ypos_b <- max(norm$log2FC, na.rm = TRUE)

p_norm <- ggplot(norm, aes(Conc, log2FC, color = Trial)) +
  geom_point(size = 2, position = pos_jit) +
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  geom_point(data = sum_norm, aes(Conc, mean_log2FC),
             color = "red", size = 3, inherit.aes = FALSE) +
  geom_errorbar(data = sum_norm,
                aes(Conc, ymin = mean_log2FC - se_log2FC, ymax = mean_log2FC + se_log2FC),
                width = 0.3, color = "red", inherit.aes = FALSE) +
  scale_color_manual(values = trial_colors, name = "Trial") +
  labs(title = "TMX + OrV: Normalized Viral Load",
       x = "Thiamethoxam concentration (mg/L)",
       y = expression(log[2]*"(Fold change, " * Delta*Delta*C[q]*")")) +
  annotate("text", x = xpos_b, y = ypos_b, label = lab_norm,
           hjust = 1, vjust = 1, size = 5) +
  theme_bw(base_size = 14) +
  theme(axis.text=element_text(color="black"),
        axis.title=element_text(color="black"),
        title=element_text(color="black"))

# PANEL c — rps-20
cqn_df <- read_csv("simultaneousamp.csv") %>%
  filter(Trial %in% c(1,2,5,6)) %>%
  mutate(Trial = recode(as.character(Trial), "5"="3", "6"="4")) %>%
  group_by(Sample, Conc, Trial) %>%
  summarise(Cqn = mean(Cqn, na.rm = TRUE), .groups="drop") %>%
  mutate(Trial = factor(Trial, levels = c("1","2","3","4")))

sum_cqn <- cqn_df %>%
  group_by(Conc) %>%
  summarise(mean_Cqn = mean(Cqn, na.rm=TRUE),
            se_Cqn   = se(Cqn),
            .groups="drop")

mod_cqn <- lmer(Cqn ~ Conc + (1|Trial), data = cqn_df, REML = FALSE)
lrt_cqn <- drop1(mod_cqn, test = "Chisq")
p_cqn_val <- lrt_cqn$`Pr(Chi)`[rownames(lrt_cqn)=="Conc"]
lab_cqn <- ifelse(is.na(p_cqn_val), "p = NA",
                  ifelse(p_cqn_val < 0.001, "p < 0.001",
                         sprintf("p = %.3f", p_cqn_val)))

xpos_c <- max(cqn_df$Conc, na.rm = TRUE)
ypos_c <- min(cqn_df$Cqn,  na.rm = TRUE)

p_cqn <- ggplot(cqn_df, aes(Conc, Cqn, color = Trial)) +
  geom_point(size = 2, position = pos_jit) +
  geom_smooth(method = "lm", se = TRUE, color = "blue") +
  geom_point(data = sum_cqn, aes(Conc, mean_Cqn),
             color = "red", size = 3, inherit.aes = FALSE) +
  geom_errorbar(data = sum_cqn,
                aes(Conc, ymin = mean_Cqn - se_Cqn, ymax = mean_Cqn + se_Cqn),
                width = 0.3, color = "red", inherit.aes = FALSE) +
  scale_color_manual(values = trial_colors, name = "Trial") +
  scale_y_reverse() +
  labs(title = "rps-20",
       x = "Thiamethoxam concentration (mg/L)",
       y = expression("Mean " * C[qn])) +
  annotate("text", x = xpos_c, y = ypos_c, label = lab_cqn,
           hjust = 1, vjust = 1, size = 5) +
  theme_bw(base_size = 14) +
  theme(axis.text=element_text(color="black"),
        axis.title=element_text(color="black"),
        title=element_text(color="black"))

# SAVE OUTPUTS
ggsave("panel_a_amp_cq.png", p_amp, width = 7, height = 6, dpi = 300)

panel_bc <- (p_norm + p_cqn + plot_annotation(tag_levels = "a")) +
  plot_layout(guides = "collect") & theme(legend.position = "right")

ggsave("panel_b_c_norm_cqn.png", panel_bc, width = 12, height = 6, dpi = 300)

# Quick stats 
mod_amp <- lmer(Cq ~ Conc + (1|Trial), data=amp_raw, REML=FALSE); drop1(mod_amp, test="Chisq")
mod_norm <- lmer(log2FC ~ Conc + (1|Trial), data=norm, REML=FALSE); drop1(mod_norm, test="Chisq")
mod_cqn <- lmer(Cqn ~ Conc + (1|Trial), data=cqn_df, REML=FALSE); drop1(mod_cqn, test="Chisq")
