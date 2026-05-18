# FBJ growth + egg panel with models
setwd("C:/R/Sublethal")

packages <- c("ggplot2", "dplyr", "tidyr", "lme4", "patchwork")
for (p in packages) {
  if (!require(p, character.only = TRUE)) install.packages(p)
}
lapply(packages, library, character.only = TRUE)

# growth data
growth <- read.csv("FBJ-length.csv", stringsAsFactors = FALSE)
growth[, 3:ncol(growth)] <- lapply(growth[, 3:ncol(growth)], function(x) as.numeric(as.character(x)))

growth_long <- growth %>%
  pivot_longer(cols = -c(Treatment, Plate), names_to = "Replicate", values_to = "Growth") %>%
  na.omit()

growth_long$concentration <- NA
growth_long$concentration[growth_long$Treatment=="800mg/L"] <- 800
growth_long$concentration[growth_long$Treatment=="400mg/L"] <- 400
growth_long$concentration[growth_long$Treatment=="100mg/L"] <- 100
growth_long$concentration[growth_long$Treatment=="0mg/L"] <- 0

# summary stats
growth_summary <- growth_long %>%
  group_by(concentration, Plate) %>% #Need to add in Plate here since Plate is considered the replicate
  summarise(mean_growth = mean(Growth, na.rm=TRUE),
            se_growth = sd(Growth, na.rm=TRUE)/sqrt(n()),
            .groups="drop")

# models for growth
growth_long$Plate<-as.factor(growth_long$Plate)
growth_model <- lmer(Growth ~ concentration + (1|Plate), data=growth_long)
summary(growth_model)
drop1(growth_model, test="Chisq")
growth_null <- lmer(Growth ~ (1|Plate), data=growth_long)
summary(growth_null)

growth_long$Graph[growth_long$Plate=="1"]<-"1"
growth_long$Graph[growth_long$Plate=="2"]<-"2"
growth_long$Graph[growth_long$Plate=="3"]<-"3"
growth_long$Graph[growth_long$Plate=="4"]<-"4"
growth_long$Graph[growth_long$Plate=="5"]<-"1"
growth_long$Graph[growth_long$Plate=="6"]<-"2"
growth_long$Graph[growth_long$Plate=="7"]<-"3"
growth_long$Graph[growth_long$Plate=="8"]<-"4"
growth_long$Graph[growth_long$Plate=="9"]<-"1"
growth_long$Graph[growth_long$Plate=="10"]<-"2"
growth_long$Graph[growth_long$Plate=="11"]<-"3"
growth_long$Graph[growth_long$Plate=="12"]<-"4"
growth_long$Graph[growth_long$Plate=="13"]<-"1"
growth_long$Graph[growth_long$Plate=="14"]<-"2"
growth_long$Graph[growth_long$Plate=="15"]<-"3"
growth_long$Graph[growth_long$Plate=="16"]<-"4"

# --- p-value for growth (from LRT) ---
growth_drop <- drop1(growth_model, test = "Chisq")
p_growth_val <- growth_drop$`Pr(Chi)`[rownames(growth_drop) == "concentration"]
p_growth_lab <- if (is.na(p_growth_val)) "p = NA" else if (p_growth_val < 0.001) "p < 0.001" else sprintf("p = %.3f", p_growth_val)

# plot for growth
#Maybe change to show means for each plate?
p_growth <- ggplot(growth_long, aes(x=concentration, y=Growth)) +
  geom_smooth(data=growth_long, aes(x=concentration, y=Growth),
              method="lm", se=TRUE, color="blue", linewidth=1, alpha=0.2) +
  geom_jitter(width=20, size=2, color="black", aes(shape=Graph)) +
  scale_x_continuous(breaks=c(0,100,400,800), labels=c("0","100","400","800")) +
  labs(title="TMX: Growth", x="Thiamethoxam concentration (mg/L)", y="Length (mm)") +
  theme_bw(base_size=14) +
  theme(axis.text=element_text(color="black"),
        axis.title=element_text(color="black"),
        title=element_text(color="black")) +
  annotate("text",
           x = max(growth_long$concentration, na.rm = TRUE),
           y = max(growth_long$Growth, na.rm = TRUE),
           label = p_growth_lab, hjust = 1, vjust = 1, size = 5)

# egg data
egg_data <- read.csv("FBJ-egg.csv", stringsAsFactors = FALSE) %>%
  filter(Survival=="y")
egg_data$Treatment <- gsub("mg/L","",egg_data$Treatment)
egg_data$Treatment <- factor(egg_data$Treatment, levels=c("0","100","400","800"))
egg_data$concentration <- as.numeric(as.character(egg_data$Treatment))

# summary stats - also group by well here
summary_egg <- egg_data %>%
  group_by(concentration, well) %>%
  summarise(mean_eggs = mean(total), se_eggs = sd(total)/sqrt(n()))

# models for eggs
egg_data$well <- as.factor(egg_data$well)
egg_model <- glmer(total ~ Treatment + (1|well), family=poisson, data=egg_data)
summary(egg_model)
egg_data$treat_numeric <- as.numeric(as.character(egg_data$Treatment))
egg_model_num <- glmer(total ~ treat_numeric + (1|well), family=poisson, data=egg_data)
summary(egg_model_num)
drop1(egg_model_num, test="Chisq")


# --- p-value for eggs (from LRT) ---
egg_drop <- drop1(egg_model_num, test = "Chisq")
p_egg_val <- egg_drop$`Pr(Chi)`[rownames(egg_drop) == "treat_numeric"]
p_egg_lab <- if (is.na(p_egg_val)) "p = NA" else if (p_egg_val < 0.001) "p < 0.001" else sprintf("p = %.3f", p_egg_val)

# plot for eggs
p_egg <- ggplot(egg_data, aes(x=concentration, y=total)) +
  geom_smooth(data=egg_data, aes(x=concentration, y=total),
              method="lm", se=TRUE, color="blue", linewidth=1, alpha=0.2) +
  geom_jitter(width=20, size=2, color="black") +
  geom_point(data=summary_egg, aes(x=concentration, y=mean_eggs),
             color="red", size=3, inherit.aes=FALSE) +
  geom_errorbar(data=summary_egg,
                aes(x=concentration, ymin=mean_eggs-se_eggs, ymax=mean_eggs+se_eggs),
                color="red", width=20, inherit.aes=FALSE) +
  scale_x_continuous(breaks=c(0,100,400,800), labels=c("0","100","400","800")) +
  labs(title="TMX: Fecundity", x="Thiamethoxam concentration (mg/L)", y="Total eggs laid") +
  theme_bw(base_size=14) +
  theme(axis.text=element_text(color="black"),
        axis.title=element_text(color="black"),
        title=element_text(color="black")) +
  annotate("text",
           x = max(egg_data$concentration, na.rm = TRUE),
           y = max(egg_data$total, na.rm = TRUE),
           label = p_egg_lab, hjust = 1, vjust = 1, size = 5)

# combine side by side
combined_panel <- p_growth + p_egg + plot_annotation(tag_levels = 'a')
combined_panel

# save
ggsave("FBJ_growth_egg_panel.png", combined_panel, width=12, height=6, dpi=300)
