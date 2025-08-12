# Import datasets ####
# experiment dataset
pupa<- read.csv("/Users/isabelavargas/Desktop/CURSOS MASTER/Tesis/Galapagos/Data/Pupa.csv",header = T, sep = ";")

# larva dataset for adding larval mass to each individual in the experiment
larva<- read.csv("/Users/isabelavargas/Desktop/CURSOS MASTER/Tesis/Galapagos/Data/Nestlevel_larvalsize.csv",header = T, sep = ";")
larva <- larva %>%
  mutate(
    Size = as.numeric(gsub(",", ".", Size)),
    Mass = as.numeric(gsub(",", ".", Mass)))
larva_mass<- larva %>% 
  select(Larval.ID, Mass) %>% 
  distinct()
View(larva_mass)
colnames(larva_mass)[colnames(larva_mass) == "Larval.ID"] <- "LarvaID"

# full dataset
pupa_full<- pupa %>% left_join(larva_mass, by = "LarvaID")

# Data exploration ####
str(pupa_full)
summary(pupa_full$days_pupation)

# Filtering NAs = dead larvae or other issues
pupa_full<- pupa_full %>%
  filter(!is.na(days_pupation)) %>%
  filter(!is.na(Mass))
fly_full<- pupa_full %>%
  filter(!is.na(days_larva_fly))

# Checking structure of variables
pupa_full$Treatment<- as.factor(pupa_full$Treatment)
pupa_full$Origin_site<- as.factor(pupa_full$Origin_site)
pupa_full$Full_NestID<- as.factor(pupa_full$Full_NestID)
pupa_full$Location<- as.factor(pupa_full$Location)
pupa_full$days_pupation<- as.numeric(pupa_full$days_pupation)
pupa_full$days_larva_fly<- as.numeric(pupa_full$days_larva_fly)

fly_full$Treatment<- as.factor(fly_full$Treatment)
fly_full$Origin_site<- as.factor(fly_full$Origin_site)
fly_full$Full_NestID<- as.factor(fly_full$Full_NestID)
fly_full$Location<- as.factor(fly_full$Location)
fly_full$days_pupation<- as.numeric(fly_full$days_pupation)
fly_full$days_larva_fly<- as.numeric(fly_full$days_larva_fly)
fly_full$logfly<- as.numeric(fly_full$logfly)

# normality
hist(pupa_full$days_pupation)
shapiro.test(pupa_full$days_pupation) # W = 0.73751, p-value = 2.405e-10 => not normal
skewness(pupa_full$days_pupation) # 1.405599 => right skewed
shapiro.test(pupa_full$logpupa)
hist(pupa_full$logpupa)

hist(fly_full$days_larva_fly)
shapiro.test(fly_full$days_larva_fly) # W = 0.81368, p-value = 0.0003879 => not normal
skewness(fly_full$days_larva_fly, na.rm = T) # 0.9099737
skewness(fly_full$logfly, na.rm = T) # 0.7514114
shapiro.test(fly_full$logfly) # W = 0.84247, p-value = 0.001271
hist(fly_full$logfly)

# transformations
pupa_full$logpupa<- log(pupa_full$days_pupation)
pupa_full$logMass<- log(pupa_full$Mass)
fly_full$logfly<- log(fly_full$days_larva_fly)
hist(pupa_full$logpupa)

# exploratory plots
boxplot(days_pupation ~ Treatment, data = pupa_full)
kruskal.test(days_pupation ~ Treatment, data = pupa_full) # Kruskal-Wallis chi-squared = 0.98707, df = 2, p-value = 0.6105

boxplot(days_larva_fly ~ Treatment, data = fly_full)
kruskal.test(days_larva_fly ~ Treatment, data = fly_full) # Kruskal-Wallis chi-squared = 18.803, df = 2, p-value = 8.26e-05

ggplot(pupa_full, aes(x = Treatment, y = Mass, fill = Origin_site)) +
  geom_boxplot()

# checking data balance - sample size
fly_full %>%
  group_by(Location) %>%
  summarise(Unique_Nests = n_distinct(Full_NestID)) # 6 nests in OG and 5 in PB

# Checking the distribution of replicates
table(pupa_full$Treatment) # Control = 23; Non-urban = 24; Urban = 29
table(pupa_full$Location) # 38 for both OG and PB
table(fly_full$Location) # OG = 11; PB = 14

fly_full %>%
  group_by(Treatment) %>%
  summarise(
    n = sum(!is.na(days_larva_fly)))

#   Treatment     n
# 1 Control       6
# 2 Non-urban    11
# 3 Urban         8

# creating models ####

model_pupa<- glmmTMB(logpupa ~ Treatment * Origin_site + (1|Full_NestID), data = pupa_full, family = gaussian())
summary(model_pupa)
simpupa<- simulateResiduals(fittedModel = model_pupa)
plot(simpupa) # model fits well

model_fly<- glmmTMB(logfly ~ Treatment * Location
                    + (1|Full_NestID),
                    data = fly_full, family = gaussian())
summary(model_fly)

# Model diagnosis ####
simfly<- simulateResiduals(fittedModel = model_fly) # model fits well
plot(simfly)

par(mfrow = c(1,2))
plotResiduals(simpupa2, pupa_full$Treatment)
plotResiduals(simpupa2, pupa_full$Origin_site)

# plots ####
# Get predicted marginal means
predsfly <- ggpredict(model_fly, terms = c("Treatment", "Origin_site"))

ggplot(predsfly, aes(x = x, y = predicted, color = group)) +
  geom_point(position = position_dodge(0.3), size = 3) +
  geom_errorbar(aes(ymin = conf.low, ymax = conf.high),
                position = position_dodge(0.3), width = 0.2) +
  labs(
    x = "Treatment",
    y = "Predicted days",
    color = "Origin site"
  ) +
  scale_x_discrete(labels = c(
    "Control" = "Control (25°C)",
    "Non-urban" = "Non-urban (31°C)",
    "Urban" = "Urban (29°C)"
  )) +
  scale_colour_manual(values = c("forestgreen", "grey50"), 
                      labels = c("OG" = "Non-urban", "PB" = "Urban")) +
  scale_fill_manual(values = c("forestgreen", "grey50"), 
                    labels = c("OG" = "Non-urban", "PB" = "Urban")) +
  theme_classic(base_size = 20) + 
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        axis.line = element_line(),
        axis.text.x = element_text(size = 16),
        axis.text.y = element_text(size = 16),
        legend.position = c(0.85, 0.85))

# Post-hoc pairwise comparisons ####
leveneTest(days_larva_fly ~ Treatment, data = fly_full) # p-value = 0.5032 => variances are equal

pairwise.t.test(x = fly_full$days_larva_fly,
                g = fly_full$Treatment,
                p.adjust.method = "holm")

#           Control Non-urban
# Non-urban 1.2e-06 -        
# Urban     0.00082  0.00795   


# export output
tab_model(model_fly, file = "model_fly_output.doc", show.se = T, show.stat = T)
tab_model(model_pupa, file = "model_pupa_output.doc", show.se = T, show.stat = T)

# Descriptive stats ####
PB_pupa<- subset(pupa_full, Location == "PB")
OG_pupa<- subset(pupa_full, Location == "OG")
PB_fly<- subset(fly_full, Location == "PB")
OG_fly<- subset(fly_full, Location == "OG")

mean(PB_pupa$days_pupation, na.rm = T) # 1.5
se(PB_pupa$days_pupation) # 0.08219949
diff(range(PB_pupa$days_pupation)) # 1
sd(PB_pupa$days_pupation) # 0.5

mean(OG_pupa$days_pupation, na.rm = T) # 1.815789
se(OG_pupa$days_pupation) # 0.1453659
diff(range(OG_pupa$days_pupation)) # 4
sd(OG_pupa$days_pupation) # 0.8960955

mean(PB_fly$days_larva_fly, na.rm = T) # 11.5
se(PB_fly$days_larva_fly) # 0.5421771
diff(range(PB_fly$days_larva_fly)) # 6
sd(PB_fly$days_larva_fly) # 2.028641

mean(OG_fly$days_larva_fly, na.rm = T) # 11.36364
se(OG_fly$days_larva_fly) # 0.4723775
diff(range(OG_fly$days_larva_fly)) # 4
sd(OG_fly$days_larva_fly) # 1.566699

PB_pupa %>%
  group_by(Treatment) %>%
  summarise(mean_days = mean(days_pupation, na.rm = TRUE),
            sd_days = sd(days_pupation, na.rm = TRUE),
            n = n())

OG_pupa %>%
  group_by(Treatment) %>%
  summarise(mean_days = mean(days_pupation, na.rm = TRUE),
            sd_days = sd(days_pupation, na.rm = TRUE),
            n = n())

PB_fly %>%
  group_by(Treatment) %>%
  summarise(mean_days = mean(days_larva_fly, na.rm = TRUE),
            sd_days = sd(days_larva_fly, na.rm = TRUE),
            n = n())

OG_fly %>%
  group_by(Treatment) %>%
  summarise(mean_days = mean(days_larva_fly, na.rm = TRUE),
            sd_days = sd(days_larva_fly, na.rm = TRUE),
            n = n())

