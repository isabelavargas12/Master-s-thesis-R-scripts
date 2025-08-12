# Packages ####
library(MASS)
library(pscl)
library(boot)
library(DHARMa)

# Proportion survival ####
nestlevel<- read.csv("/Users/isabelavargas/Desktop/CURSOS MASTER/Tesis/Galapagos/Data/nest_level_final.csv",header = T, sep = ";")
View(nestlevel)

attach(nestlevel)
detach(nestlevel)
nestlevel$Percentsurvival<- Propsurvival*100
nestlevel$juliandayadj<- JulianHatchDay-73

# Subset PB
PB_nestlevel<- subset(nestlevel, Location == "PB")
View(PB_nestlevel)
hist(PB_nestlevel$Percentsurvival)

# Subset OG
OG_nestlevel<- subset(nestlevel, Location == "OG")

# for summary table
# Urban area
mean(PB_nestlevel$Propsurvival, na.rm = T) # 0.45
se(PB_nestlevel$Propsurvival) # 0.10
sd(PB_nestlevel$Propsurvival, na.rm = T) # 0.4750454

# Non-urban area
mean(OG_nestlevel$Propsurvival) # 0

# Parasite abundance ####
# Descriptive stats ####
mean(OG_nestlevel$ParasiteAbundance) # 17.39
se <- function(x) {sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))}
se(OG_nestlevel$ParasiteAbundance) # 4.28
sd(OG_nestlevel$ParasiteAbundance) # 18.18577

mean(PB_nestlevel$ParasiteAbundance, na.rm = T) # 9.10
se(PB_nestlevel$ParasiteAbundance) # 2.62
sd(PB_nestlevel$ParasiteAbundance, na.rm = T) # 11.74689

# zero inflated model ####
nestlevelfinal$Location<- as.factor(nestlevelfinal$Location)
parasite_inf<- zeroinfl(ParasiteAbundance ~ Location + Broodsize + DaysLarvaeAccessNestlings | Location, dist = "negbin", data = nestlevel)
summary(parasite_inf)

# Count model coefficients (negbin with log link):
#                           Estimate Std. Error z value Pr(>|z|)   
# (Intercept)                1.03622    0.51830   1.999  0.04558 * 
# LocationPB                -0.80296    0.39024  -2.058  0.03963 * 
# Broodsize                  0.52440    0.18699   2.804  0.00504 **
# DaysLarvaeAccessNestlings  0.09491    0.05360   1.771  0.07660 . 
# Log(theta)                 0.64065    0.38773   1.652  0.09847 . 

# Zero-inflation model coefficients (binomial with logit link):
#               Estimate Std. Error z value Pr(>|z|)  
# (Intercept)  -1.3347     0.6106  -2.186   0.0288 *
# LocationPB    0.9439     0.7760   1.216   0.2239 

# export output
sink("zeroinfl_output.txt")
summary(parasite_inf)
sink()

