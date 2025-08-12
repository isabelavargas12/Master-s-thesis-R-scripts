# Packages ####
# for linear and nonlinear mixed effects models
library(nlme)

# for anovas, etc
library(car)

# for plotting models
library(ggplot2)
citation(package = "ggplot2")

# for general dataframe functions
library(dplyr)
library(lubridate)
library(tidyr)

# for model diagnosis
library(DHARMa)
citation(package = "DHARMa")

# for glmm modeling
library(glmmTMB)
citation(package = "glmmTMB")

# for regression spline functions 
library(splines)

# for predicting values before plotting with ggplot
library(ggeffects)

# for skewness
library(e1071)
citation(package = "e1071")

# for exporting to excel file
library(writexl)
library(openxlsx)

# for zero inflated models
library(pscl)
library(boot)

# for model selection, calculating r-sq conditional
library(MuMIn)

# for exporting files
library(sjPlot)

# Data import ####
larva<- read.csv("/Users/isabelavargas/Desktop/CURSOS MASTER/Tesis/Galapagos/Data/Nestlevel_larvalsize.csv",header = T, sep = ";")
larva <- larva %>%
  mutate(
    Size = as.numeric(gsub(",", ".", Size)),
    Mass = as.numeric(gsub(",", ".", Mass)))

data_2025<- read.csv("/Users/isabelavargas/Desktop/CURSOS MASTER/Tesis/Galapagos/Data/Galapagos2025_iButtonCleanedData.csv",header = T, sep = ";")

# TEMPERATURE preliminary analysis: ####
# effect of nestling age on daily temperature
daily_temp<- data_2025 %>% 
  group_by(Full_NestID, Julianday, Location) %>%
  summarise(
    Mean_Temp = mean(Temperature, na.rm = TRUE),
    Min_Temp = min(Temperature, na.rm = TRUE),
    Max_Temp = max(Temperature, na.rm = TRUE),
    Temp_SD = sd(Temperature, na.rm = TRUE),
    Temp_Range = Max_Temp - Min_Temp)

nestling_info <- data_2025 %>% 
  select(Full_NestID, Julianday, Nestling_age, Location) %>% 
  distinct()

daily_temp<- right_join(daily_temp, nestling_info, by = c("Full_NestID","Julianday", "Location"))
shapiro.test(daily_temp$Mean_Temp) # W = 0.99375, p-value = 0.8179 => normal distribution
model_temp<- glmmTMB(Mean_Temp ~ Nestling_age + (1 | Full_NestID), data = daily_temp)
summary(model_temp)
Anova(model_temp, type = "II")
#              Estimate Std. Error z value Pr(>|z|)    
#(Intercept)  30.34777    0.44232   68.61   <2e-16 ***
#Nestling_age  -0.07792    0.11397   -0.68    0.494

# Temperature range comparison OG vs PB
daily_temp %>%
  group_by(Location) %>%
  summarise(min_temp = min(Mean_Temp), max_temp = max(Mean_Temp), n_nests = n_distinct(Full_NestID))

ggplot(daily_temp, aes(x = Location, y = Mean_Temp)) +
  geom_boxplot() + theme_minimal() + 
  theme (axis.title = element_text(size = 14, face = "bold"),
         plot.title = element_text(size = 16, face = "bold", hjust = 0.5)) +
  labs(x = "Location",
       y = "Temperature") 

# TEMPERATURE METRICS PER NEST -> for models ####
nest_temp_summary <- data_2025 %>%
  group_by(Location, Full_NestID) %>%
  summarise(
    Mean_Temp = mean(Temperature, na.rm = TRUE),
    Min_Temp = min(Temperature, na.rm = TRUE),
    Max_Temp = max(Temperature, na.rm = TRUE),
    Temp_SD = sd(Temperature, na.rm = TRUE),
    Temp_Range = Max_Temp - Min_Temp)

# LARVAL SIZE preliminary analysis: ####
# effect of nestling age at failure on larval size
shapiro.test(larva$Size) # W = 0.94381, p-value = 3.571e-09 => not normal
hist(larva$Size)
larva$logSize<- log(larva$Size)
print(larva)
hist(larva$logSize)
shapiro.test(larva$logSize) # not normal even with log transformation

model_size<- glmmTMB(Size ~ DaysLarvaeAccessNestlings + Total_parasiteabundance + (1|Full_NestID), data = larva, family = Gamma(link = "log"))
summary(model_size) 
simulation_size<- simulateResiduals(fittedModel = model_size)
plot(simulation_size)
#                          Estimate Std. Error z value Pr(>|z|)    
# (Intercept)               2.345450   0.131844  17.790  < 2e-16 ***
# DaysLarvaeAccessNestlings 0.111988   0.014378   7.789 6.75e-15 ***
# Total_parasiteabundance   0.004351   0.003612   1.205    0.228   

# LARVAL MASS preliminary analysis: ####
# effect of nestling age at failure on larval mass
shapiro.test(larva$Mass) # W = 0.88417, p-value = 3.332e-16
hist(larva$Mass)
larva$logMass<- log(larva$Mass)
hist(larva$logMass) # not normal even when log transformation
larva$sqrMass<- sqrt(larva$Mass)
plot(Mass ~ Size, data = larva)
max(larva$Mass, na.rm = TRUE) # seems to be an outlier but it was the real weight for a larva with nestlings of age 13 days

model_mass<- glmmTMB(Mass ~ DaysLarvaeAccessNestlings + Total_parasiteabundance + (1|Full_NestID), family = Gamma ("log"), data = larva)
summary(model_mass) 
simulation_mass<- simulateResiduals(fittedModel = model_mass)
plot(simulation_mass)
#                           Estimate Std. Error z value Pr(>|z|)    
# (Intercept)               -5.019744   0.242993 -20.658  < 2e-16 ***
# DaysLarvaeAccessNestlings  0.207444   0.028697   7.229 4.87e-13 ***
# Total_parasiteabundance    0.011373   0.006778   1.678   0.0934 .

cor.test(larva$Size, larva$Mass) # 0.9747185 

# NEW DATASET PAIRED NESTS ####
larva2<- read.csv("/Users/isabelavargas/Desktop/CURSOS MASTER/Tesis/Galapagos/Data/larvalsize_paired.csv",header = T, sep = ";")
larva2 <- larva2 %>%
  mutate(
    Size = as.numeric(gsub(",", ".", Size)),
    Mass = as.numeric(gsub(",", ".", Mass)))

larval2_data_full <- larva2 %>% 
  right_join(nest_temp_summary, by = "Full_NestID")

larval2_model_data <- larval2_data_full %>%
  filter(!is.na(Mass), !is.na(Location.x))

larval2_model_data$Location<- factor(larval2_model_data$Location.x)
larval2_model_data$Full_NestID<- as.factor(larval2_model_data$Full_NestID)

# Sample size (# nests)
larval2_model_data %>%
  group_by(Location) %>%
  summarise(Unique_Nests = n_distinct(Full_NestID)) # 7 nests in OG and 7 in PB

# Normality tests and transformations ####
hist(larval2_model_data$Mass)
skewness(larval2_model_data$Mass) # 0.417515
shapiro.test(larval2_model_data$Mass) # W = 0.90902, p-value = 3.918e-09
larval2_model_data$logMass<- log(larval2_model_data$Mass)
hist(larval2_model_data$logMass)

larval2_model_data$sqrMass<- sqrt(larval2_model_data$Mass)
hist(larval2_model_data$sqrMass)
skewness(larval2_model_data$sqrMass) # -0.07587383
shapiro.test(larval2_model_data$sqrMass) # W = 0.93778, p-value = 4.738e-07
summary(larval2_model_data)
str(larval2_model_data)

# Final model ####
mass4<- glmmTMB(sqrMass ~ ns(Mean_Temp, df = 3) * Location + Broodsize + 
                  Julianhatchdate +
                  Total_parasiteabundance + 
                  (1|Full_NestID), data = larval2_model_data, family = gaussian())
summary(mass4)

# Model diagnosis ####
sim_mass4 <- simulateResiduals(fittedModel = mass4)
plot(sim_mass4)
testOutliers(mass4)
testUniformity(mass4)
par(mfrow = c(1,1))
plotResiduals(sim_mass4, larval2_model_data$Mean_Temp)
plotResiduals(sim_mass4, larval2_model_data$Location)

# R-squared of the model
r.squaredGLMM(mass4)
#        R2m       R2c
# [1,] 0.3912468 0.3912468

# Multicollinearity 
# Select only the relevant variables
vars <- larval2_model_data[, c("Broodsize", "Total_parasiteabundance", "Julianhatchdate")]
vars <- na.omit(vars)
cor_matrix <- cor(vars)
print(cor_matrix)

# Plots ####
preds <- ggpredict(mass4, terms = c("Mean_Temp [all]", "Location"))
print(preds)
plot(preds)
ggplot(preds, aes(x = x, y = predicted, color = group)) +
  geom_smooth(linewidth = 1.2) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = group),
              alpha = 0.2, color = NA) +
  labs(
    x = "Mean nest temperature (°C)",
    y = "Predicted larval mass",
    color = "Location",
    fill = "Location",
  ) +
  scale_colour_manual(values = c("forestgreen", "grey50"), 
                      labels = c("OG" = "Non-urban", "PB" = "Urban")) +
  scale_fill_manual(values = c("forestgreen", "grey50"),
                    labels = c("OG" = "Non-urban", "PB" = "Urban")) +
  scale_x_continuous(breaks = c(seq(26, 35, 1))) +
  theme_minimal(base_size = 20) +
  theme(legend.position = "right") + 
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_blank(),
        axis.line = element_line(),
  )

# plot with sqr mass scale
print(preds, n = Inf)

ggplot(preds, aes(x = x, y = predicted, color = group)) +
  geom_line(linewidth = 1) +
  geom_ribbon(aes(ymin = conf.low, ymax = conf.high, fill = group),
              alpha = 0.2, color = NA) +
  geom_point(data = larval2_model_data,
             aes(x = Mean_Temp, y = sqrMass, color = Location),
             position = position_jitter(width = 0.2, height = 0),
             alpha = 0.4, size = 3) +
  labs(
    x = "Mean nest temperature (°C)",
    y = "Predicted mass",
    color = "Location",
    fill = "Location"
  ) +
  scale_colour_manual(values = c("forestgreen", "grey50"), 
                      labels = c("OG" = "Non-urban", "PB" = "Urban")) +
  scale_fill_manual(values = c("forestgreen", "grey50"),
                    labels = c("OG" = "Non-urban", "PB" = "Urban")) +
  scale_x_continuous(breaks = c(seq(26, 35, 1))) +
  scale_y_continuous(breaks = c(seq(-0.5, 0.5, 0.1))) +
  theme_minimal(base_size = 20) +
  theme (legend.position = "right",
         panel.grid.major = element_blank(),
         panel.grid.minor = element_blank(),
         panel.border = element_blank(),
         axis.line = element_line()
  )

# export output
tab_model(mass4, file = "model_mass_output.doc", show.se = T, show.stat = T)

# descriptive stats ####
OG_mass<- subset(larval2_model_data, Location.x == "OG")
PB_mass<- subset(larval2_model_data, Location.x == "PB")
mean(OG_mass$Mass) # 0.05387207
se(OG_mass$Mass) # 0.004515839
sd(OG_mass$Mass) # 0.04757731

mean(PB_mass$Mass) # 0.05411143
se(PB_mass$Mass) # 0.004558076
sd(PB_mass$Mass) # 0.0381356
nrow(larval2_model_data) # 181

# temperature summary ####
# Subset
PB_temps <- subset(nest_temp_summary, Location == "PB")
OG_temps <- subset(nest_temp_summary, Location == "OG")

mean(PB_temps$Mean_Temp) # 30.51977
mean(PB_temps$Min_Temp) # 26.68421
mean(PB_temps$Max_Temp) # 34.68421

se(PB_temps$Mean_Temp) # 0.6125477
se(PB_temps$Min_Temp) # 0.42442
se(PB_temps$Max_Temp) # 0.7921495

sd(PB_temps$Mean_Temp) # 2.670034
sd(PB_temps$Min_Temp) # 1.850004
sd(PB_temps$Max_Temp) # 3.452899

mean(OG_temps$Mean_Temp) # 30.17145
mean(OG_temps$Min_Temp) # 26.05882
mean(OG_temps$Max_Temp) # 34.52941

se(OG_temps$Mean_Temp) # 0.4395191
se(OG_temps$Min_Temp) # 0.3660258
se(OG_temps$Max_Temp) # 0.5464972

sd(OG_temps$Mean_Temp) # 1.812184
sd(OG_temps$Min_Temp) # 1.509163
sd(OG_temps$Max_Temp) # 2.253266

table(larval2_model_data$Location.x)
