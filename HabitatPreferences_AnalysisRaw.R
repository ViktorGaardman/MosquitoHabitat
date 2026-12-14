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

#Total model R2
r2_nakagawa(mod1)

#Relative contribution of each variable

vars <- c(
  "Area",
  "Average_depth",
  "Predators",
  "Vegetation_cover",
  "pH",
  "log(Conductivity)",
  "Bottom",
  "Majority_instar",
  "Year",
  "DOY"
)

r2_full <- r2_nakagawa(mod1)$R2_marginal

r2_results <- map_dfr(vars, function(v) {
  
  mod_reduced <- update(
    mod1,
    formula = as.formula(paste(". ~ . -", v))
  )
  
  r2_reduced <- r2_nakagawa(mod_reduced)$R2_marginal
  
  tibble(
    Variable = v,
    Part_R2 = r2_full - r2_reduced
  )
})

r2_results

#Vegetation cover 5.4%
#Predators 2.3%
#Majority instar 24%
#Bottom 4.2%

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

pred_veg_plot_m <- ggplot(pred_veg,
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

ggsave(pred_veg_plot_m, filename = "mosquito_vegetation.png",
       dpi = 300, height = 6, width = 8)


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
) |> 
  as.data.frame()

pred_bottom_plot <- ggplot(pred_bottom, aes(x = Bottom, y = response)) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = asymp.LCL, ymax = asymp.UCL),
    width = 0.2
  ) +
  labs(
    x = "Bottom type",
    y = "Predicted larval abundance"
  ) +
  theme_classic()

ggsave(pred_bottom_plot, filename = "mosquito_bottom.png",
       dpi = 300, height = 6, width = 8)


pred_instar <- emmeans(
  mod1,
  ~ Majority_instar,
  type = "response",
  weights = "proportional"
) |> 
  as.data.frame()

pred_instar_plot <- ggplot(pred_instar, aes(x = Majority_instar, y = response)) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = asymp.LCL, ymax = asymp.UCL),
    width = 0.2
  ) +
  labs(
    x = "Majority instar level",
    y = "Predicted larval abundance"
  ) +
  theme_classic()

ggsave(pred_instar_plot, filename = "mosquito_instar.png",
       dpi = 300, height = 6, width = 8)


#contrasts

pairs(pred_predators, type = "response")


#Let's see what the beetles like

df_pred <- df_clean |> 
  filter(!is.na(Predators))

ggplot(df_pred, aes(x = Bottom, y = Predators)) +
  geom_jitter(width = 0.2,
              height = 0.1)

ggplot(df_pred, aes(x = Average_depth, y = Larval_count, color = Predators)) +
  geom_jitter(width = 0.2,
              height = 0.1)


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

vars <- c(
  "log(Area)",
  "Average_depth",
  "Vegetation_cover",
  "pH",
  "log(Conductivity)",
  "Year",
  "DOY"
)

# Full model R2
r2_full <- unname(r2_mcfadden(mod_pred)[["R2"]])

# Calculate drop-one R2
r2_results <- map_dfr(vars, function(v) {
  
  mod_reduced <- update(
    mod_pred,
    as.formula(paste(". ~ . -", v))
  )
  
  r2_reduced <- unname(r2_mcfadden(mod_reduced)[["R2"]])
  
  tibble(
    Variable = v,
    Delta_R2 = r2_full - r2_reduced
  )
})

r2_results <- r2_results |>
  arrange(desc(Delta_R2))

r2_results

#Area 13%
#DOY 3%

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

pred_doy_plot <- ggplot(pred_DOY, aes(x = DOY, y = prob)) +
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

ggsave(pred_doy_plot, filename = "predator_doy.png",
       dpi = 300, height = 6, width = 8)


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

pred_area_pred <- ggplot(pred_area, aes(x = log(Area), y = prob)) +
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

ggsave(pred_area_pred, filename = "predator_area.png",
       dpi = 300, height = 6, width = 8)

#Do they spread from large to smaller ponds over time?

df_bin <- df_pred |> 
  filter(!is.na(Area)) |> 
  mutate(
    Area_bin = cut(Area,
                   breaks = c(0, 5, 10, 100, 1000, Inf),
                   labels = c("5", "10", "100", "1000", ">1000"),
                   include.lowest = TRUE
    )
  )

explore_pred <- ggplot(df_bin, aes(x = DOY, y = Predators)) +
  geom_point() +
  facet_grid(Year ~ Area_bin)

ggsave(explore_pred, filename = "explore_pred.png",
       dpi = 300, height = 6, width = 8)
