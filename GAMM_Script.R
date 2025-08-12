library(mgcv)
library(nlme)
library(car)
library(gratia)
library(ggplot2)
library(e1071)
library(dplyr)
library(lubridate)
library(DHARMa)
library(mgcViz)
library(sjPlot)
library(MuMIn)
library(FSSgam)
library(writexl)
library(patchwork)
library(cowplot)

# 2025 data ####
data_2025<- read.csv("/Users/isabelavargas/Desktop/CURSOS MASTER/Tesis/Galapagos/Data/Galapagos2025_iButtonCleanedData.csv",header = T, sep = ";")

# Subsetting OG and PB ####
OG2025<- subset(data_2025,Location == "OG")
PB2025<- subset(data_2025,Location == "PB")
length(unique(OG2025$NestID))
length(unique(PB2025$NestID))

# Data exploration ####
str(data_2025)
summary(data_2025)
hist(data_2025$Temperature)
hist(data_2025$Nestling_age)
hist(data_2025$Brood_size)
skewness(data_2025$Temperature)

# Normality test ####
shapiro.test(data_2025$Temperature) # W = 0.99321, p-value = 2.033e-10 -> not normal distribution
qqnorm(data_2025$Temperature)
qqline(data_2025$Temperature, col = "red",lwd = 2)

# OG outliers ####
ggplot(OG, aes(x = Hour, y = Temperature, color = NestID)) +
  geom_point(aes(group = NestID), alpha = 0.4) +
  theme_minimal()

ggplot(OG, aes(x = factor(Hour), y = Temperature)) +
  geom_boxplot() +
  theme_minimal()

# PB outliers ####
summary(PB$Hour)
ggplot(PB, aes(x = Hour, y = Temperature, color = NestID)) +
  geom_point(aes(group = NestID), alpha = 0.4) +  
  theme_minimal()

ggplot(PB, aes(x = factor(Hour), y = Temperature)) +
  geom_boxplot() +
  theme_minimal()

# Checking variables ####
data_2025$Location <- factor(data_2025$Location)
data_2025$Hour<- as.numeric(data_2025$Hour)
data_2025$Full_NestID<- as.factor(data_2025$Full_NestID)
data_2025$Julianday<- as.numeric(data_2025$Julianday)
data_2025$Nestling_age<- as.numeric(data_2025$Nestling_age)
data_2025$Brood_size<- as.integer(data_2025$Brood_size)
data_2025$Temperature<- as.numeric(data_2025$Temperature)

# Correcting for autocorrelation ####
# To fix autocorrelation I need to define a continuous time variable that uniquely identifies each time point within each nest
data_2025 <- data_2025[order(data_2025$NestID, data_2025$Date, data_2025$Hour), ]
data_2025$time_index <- ave(data_2025$Hour, data_2025$NestID, FUN = seq_along)
any(duplicated(data_2025[, c("NestID", "time_index")])) # FALSE

# Full subset approach for model selection GAMMS ####
install.packages("devtools")
devtools::install_github("beckyfisher/FSSgam_package")

global_model<- uGamm(
  Temperature ~ s(Hour, k = 15, by = Location, bs = "fs") + Location +
    Nestling_age + Brood_size + Julianday,
  random = list(Full_NestID = ~1),
  correlation = corAR1(form = ~ time_index | Full_NestID),
  data = data_2025,
  family = Gamma("log"), method = "ML")
summary(global_model$gam)
appraise(global_model$gam)
gam.check(global_model$gam)
draw(global_model, residuals = T)

results<- full.subsets.gam(use.dat = data_2025, 
                           test.fit = global_model, 
                           pred.vars.cont = c("Hour", "Julianday", "Brood_size", "Nestling_age"),
                           pred.vars.fact = c("Location"),
                           cyclic.vars = c("Hour"),
                           factor.smooth.interactions = c("Location"), k = 5)
results_table<- results$mod.data.out

# export results table
write_xlsx(results_table, "results_modelselectionUGAMM_k5_ML_FINAL.xlsx")

# Run best model
final_model<- gamm(Temperature ~ s(Hour, by = Location, k = 15, bs = "cc") + s(Julianday, by = Location, k = 5, bs = "cr") + Location,
                   random = list(Full_NestID = ~1),
                   correlation = corAR1(form = ~ time_index | Full_NestID),
                   data = data_2025,
                   family = Gamma("log"), method = "ML")
summary(final_model$gam)
appraise(final_model$gam)
gam.check(final_model$gam)
acf(resid(final_model$lme, type = "normalized")) # all good - autocorrelation corrected
con<- concurvity(final_model$gam, full = TRUE) # no multicolinearity
plot_final_model<- draw(final_model, residuals = TRUE)
diff_smooth <- difference_smooths(final_model$gam, smooth = "s(Hour)", by = "Location")
plot_diff<- draw(diff_smooth)
plot.gam(final_model$gam, seWithMean = TRUE, shift = coef(final_model$gam) [1])
tab_model(final_model, file = "GAMM_final_model.doc", show.se = T, show.stat = T)

# other top 5 models
top2<- gamm(Temperature ~ s(Hour, k = 5, bs = "cc") + s(Julianday, by = Location, k = 5, bs = "cr") + Location,
            random = list(Full_NestID = ~1),
            correlation = corAR1(form = ~ time_index | Full_NestID),
            data = data_2025,
            family = Gamma("log"), method = "REML")
summary(top2$gam)
appraise(top2$gam)
gam.check(top2$gam)
# R-sq = 0.262

top3<- gamm(Temperature ~ s(Hour, by = Location, k = 5, bs = "cc") + s(Nestling_age, by = Location, k = 5, bs = "cr") + Location,
            random = list(Full_NestID = ~1),
            correlation = corAR1(form = ~ time_index | Full_NestID),
            data = data_2025,
            family = Gamma("log"), method = "REML")
summary(top3$gam)
appraise(top3$gam)
gam.check(top3$gam)
# R-sq = 0.089

top4<- gamm(Temperature ~ s(Hour, k = 5, bs = "cc") + s(Julianday, k = 5, bs = "cr") + s(Nestling_age, k = 5, bs = "cr"),
            random = list(Full_NestID = ~1),
            correlation = corAR1(form = ~ time_index | Full_NestID),
            data = data_2025,
            family = Gamma("log"), method = "REML")
summary(top4$gam)
appraise(top4$gam)
gam.check(top4$gam)
# R-sq = 0.093

top5<- gamm(Temperature ~ s(Julianday, k = 5, bs = "cr") + s(Hour, by = Location, k = 5, bs = "cc") + Location,
            random = list(Full_NestID = ~1),
            correlation = corAR1(form = ~ time_index | Full_NestID),
            data = data_2025,
            family = Gamma("log"), method = "REML")
summary(top5$gam)
appraise(top5$gam)
gam.check(top5$gam)
# R-sq = 0.139

# final plots ####
sm <- smooth_estimates(final_model$gam) |> 
  add_confint()
print(sm, n = Inf)
sm <- smooth_estimates(final_model$gam) |> 
  add_confint() |> 
  filter(.smooth %in% c("s(Hour):LocationOG", "s(Hour):LocationPB"))

modelplot<- ggplot(sm, aes(x = Hour, y = .estimate, colour = Location)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci, fill = Location), alpha = 0.3, colour = NA) +
  geom_line(size = 1) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  scale_colour_manual(values = c("forestgreen", "grey50"), 
                      labels = c("OG" = "Non-urban", "PB" = "Urban")) +
  scale_fill_manual(values = c("forestgreen", "grey50"),
                    labels = c("OG" = "Non-urban", "PB" = "Urban")) +
  labs(
    x = "Hour of day",
    y = "Partial effect",
    colour = "Location",
    fill = "Location"
  ) + theme_classic(base_size = 18) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    legend.position = "right"
  ) + theme(panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            panel.border = element_blank(),
            axis.line = element_line())
modelplot

# raw temps plot
raw<- ggplot(data_2025, aes(x = Hour, y = Temperature, color = Location)) +
  geom_smooth(size = 1, formula = y ~ s(x, bs = "cc"), se = T) + 
  labs(
    x = "Hour of day",
    y = "Temperature (°C)",
    color = "Location"
  ) +
  theme_classic(base_size = 18) +
  scale_colour_manual(values = c("forestgreen", "grey50"), 
                      labels = c("OG" = "Non-urban", "PB" = "Urban")) +
  scale_fill_manual(values = c("forestgreen", "grey50"),
                    labels = c("OG" = "Non-urban", "PB" = "Urban")) +
  scale_x_continuous(breaks = c(seq(0, 23, 5))) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line())
raw

# Difference in smooths
print(diff_smooth, n = Inf)
p <- ggplot(diff_smooth, aes(x = Hour, y = .diff)) +
  geom_ribbon(aes(ymin = .lower_ci, ymax = .upper_ci), fill = "grey80", alpha = 0.5) +
  geom_line(size = 1, colour = "black") +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "red") +
  labs(
    x = "Hour of day",
    y = "Difference in smooths"
  ) +
  theme_classic(base_size = 18) +
  theme(panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line())
p

# Remove legends from the actual plots
modelplot <- modelplot + theme(legend.position = "none")
raw <- raw + theme(legend.position = "none")
p <- p + theme(legend.position = "none")

# multipanel plot
empty <- ggplot() + theme_void()
(modelplot | raw) / (p | empty)
