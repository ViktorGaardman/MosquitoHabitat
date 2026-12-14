library(tidyverse)
library(corrplot)
library(glmmTMB)
library(car)
library(DHARMa)
library(performance)
library(emmeans)

set.seed(123)

rm(list=ls())

options(contrasts = c("contr.sum", "contr.poly"))

#Presence absence models all fail to converge
#Switching to abundance conditional on instar instead

vg_df <- read.csv("VGPonds_24-26.csv", sep = ";")
vg_df <- vg_df |> 
  filter(!is.na(PondID))
vg_clean <- vg_df |> 
  select(PondID, Year, DOY, Vegetation_cover, Average_depth,
         Area, Predators, Bottom, Habitat,
         pH, Conductivity, Larval_count,
         Majority_instar
  ) |> 
  mutate(
    Elevation = "NA"
  )

ecomos_df <- read.csv("ECOMOS_VG.csv", sep = ";")
ecomos_clean <- ecomos_df |> 
  select(PondID, Year, DOY, Vegetation_cover, Average_depth,
         Area, Predators, Bottom, Habitat,
         Elevation, pH, Conductivity, Larval_count, 
         Majority_instar)

df <- rbind(ecomos_clean, vg_clean)

#Make predators into pres-abs factors
df$Predators <- as.factor(ifelse(df$Predators > 0, 1, 0))

#Fix Majority_instar
#Setting 4 and P to P makes good model, setting it to 4 makes bad model
df_clean <- df |> 
  mutate(
    Majority_instar = fct_recode(
      Majority_instar,"P" = "4 and P"
    )
  )

#look at data spread
# Select numeric variables
df_numeric <- df |> 
  dplyr::select(where(is.numeric))

# Calculate Pearson correlations
cor_matrix <- cor(df_numeric, 
                  use = "pairwise.complete.obs",
                  method = "pearson")

# Create correlation plot
corrplot(cor_matrix,
         method = "circle",
         type = "upper",
         order = "hclust",
         addCoef.col = "black",
         tl.col = "black",
         tl.srt = 45)

#Median and mean depth are almost identical, choose one

ggplot(df, aes(x = Bottom)) +
  geom_bar()

ggplot(df, aes(x = Habitat)) +
  #  facet_wrap (~ Bottom) +
  geom_bar()



mod1 <- glmmTMB(Larval_count ~ Area + 
                  Average_depth +
                  Predators +
                  Vegetation_cover +
                  pH +
                  log(Conductivity) +
                  Bottom +
                  Majority_instar +  
                  Year +
                  DOY +
                  (1|PondID),
                data = df_clean,
                family = nbinom2(link = 'log')
)

mod2 <- glmmTMB(Larval_count ~ 
                  Area + 
                  Average_depth +
                  Predators +
                  Vegetation_cover +
                  pH +
                  Conductivity +
                  Bottom +
                  Majority_instar +  
                  Year +
                  DOY +
                  (1|PondID),
                data = df_clean,
                family = nbinom2(link = 'log')
)

AIC(mod1, mod2)

car::Anova(mod1, type = '3')

# Simulate residuals
res <- simulateResiduals(mod1, n = 1000)

# Diagnostic plots
plot(res)
testUniformity(res)
testDispersion(res)
testZeroInflation(res)
testOutliers(res)

#Check collinearity
performance::check_collinearity(mod1)

#Plot predictions
pred_veg <- emmeans(
  mod1,
  ~ Vegetation_cover,
  at = list(
    Vegetation_cover = seq(
      min(df_clean$Vegetation_cover, na.rm = TRUE),
      max(df_clean$Vegetation_cover, na.rm = TRUE),
      length.out = 100
    )
  ),
  type = "response",
  weights = "proportional"
)

pred_veg <- as.data.frame(pred_veg)

ggplot(pred_veg,
       aes(x = Vegetation_cover, y = response)) +
  geom_line() +
  geom_jitter(data = df_clean,
              aes(x = Vegetation_cover,
                  y=Larval_count)
  ) +
  geom_ribbon(
    aes(ymin = asymp.LCL, ymax = asymp.UCL),
    alpha = 0.2
  ) +
  theme_classic()

pred_predators <- emmeans(
  mod1,
  ~ Predators,
  type = "response",
  weights = "proportional"
)

plot(pred_predators)

pred_bottom <- emmeans(
  mod1,
  ~ Bottom,
  type = "response",
  weights = "proportional"
)

plot(pred_bottom)

pred_instar <- emmeans(
  mod1,
  ~ Majority_instar,
  type = "response",
  weights = "proportional"
)

plot(pred_instar)

#contrasts

pairs(pred_predators, type = "response")


#Let's see what the beetles like

ggplot(df_pred, aes(x = Bottom, y = Predators)) +
  geom_jitter(width = 0.2,
              height = 0.1)

ggplot(df_pred, aes(x = Average_depth, y = Larval_count, color = Predators)) +
  geom_jitter(width = 0.2,
              height = 0.1)

df_pred <- df_clean |> 
  filter(!is.na(Predators))

mod_pred <- glmmTMB(Predators ~ 
                      log(Area) + 
                      Average_depth +
                      Vegetation_cover +
                      pH +
                      log(Conductivity) +
                      #                Bottom +
                      Year +
                      DOY,
                    data = df_pred,
                    family = binomial(link = 'logit')
)

mod_pred2 <- glmmTMB(Predators ~ 
                       log(Area) + 
                       Average_depth +
                       Vegetation_cover +
                       pH +
                       Conductivity +
                       #                Bottom +
                       Year +
                       DOY,
                     data = df_pred,
                     family = binomial(link = 'logit')
)

AIC(mod_pred, mod_pred2)

car::Anova(mod_pred, type = '3')

# Simulate residuals
res <- simulateResiduals(mod_pred, n = 1000)

# Diagnostic plots
plot(res)
testUniformity(res)
testDispersion(res)
testZeroInflation(res)
testOutliers(res)

#Check collinearity
performance::check_collinearity(mod_pred)

#Plot predictions
pred_DOY <- emmeans(
  mod_pred,
  ~ DOY,
  at = list(
    DOY = seq(
      min(df_pred$DOY, na.rm = TRUE),
      max(df_pred$DOY, na.rm = TRUE),
      length.out = 100
    )
  ),
  type = "response",
  weights = "proportional"
)

pred_DOY <- as.data.frame(pred_DOY)

ggplot(pred_DOY, aes(x = DOY, y = prob)) +
  geom_ribbon(
    aes(ymin = asymp.LCL, ymax = asymp.UCL),
    alpha = 0.2,
    fill = "steelblue"
  ) +
  geom_line(
    color = "steelblue",
    linewidth = 1
  ) +
  labs(
    x = "Day of year",
    y = "Probability of presence"
  ) +
  scale_y_continuous(limits = c(0, 1)) +
  theme_classic()

pred_area <- emmeans(
  mod_pred,
  ~ Area,
  at = list(
    Area = seq(
      min(df_pred$Area, na.rm = TRUE),
      max(df_pred$Area, na.rm = TRUE),
      length.out = 100
    )
  ),
  type = "response",
  weights = "proportional"
)

pred_area <- as.data.frame(pred_area)

ggplot(pred_area, aes(x = Area, y = prob)) +
  geom_ribbon(
    aes(ymin = asymp.LCL, ymax = asymp.UCL),
    alpha = 0.2,
    fill = "steelblue"
  ) +
  geom_line(
    color = "steelblue",
    linewidth = 1
  ) +
  labs(
    x = "Area",
    y = "Probability of presence"
  ) +
  scale_y_continuous(limits = c(0, 1)) +
  theme_classic()

#Do they spread from large to smaller ponds over time?
