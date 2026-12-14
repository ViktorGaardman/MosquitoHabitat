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

vg_df <- read.csv("VGPonds_24-26_ALL.csv", sep = ";")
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

#First analysis: How does mosquito density change across the season,
#and how does that relate to the appearance of predators?
#Are the ponds with highest initial densities the ones with highest survival?

#1. Remove 2026 data
#3. Filter out the ones that do not have sampling rounds for both dates
df_change <- vg_clean |> 
  filter(!Year == "2026") |> 
  filter(!is.na(Larval_count))

#3. Make a column for sampling round
df_change <- df_change |> 
  mutate(SamplingRound = case_when(
    row_number() %in% 1:34 ~ 1,
    row_number() %in% 35:68 ~ 2,
    row_number() %in% 69:95 ~ 1,
    row_number() %in% 96:114 ~ 2
  )
  )

#4.Make predators into pres-abs factors
df_change$Predators <- as.factor(ifelse(df_change$Predators > 0, 1, 0))

df_change <- df_change |>
  group_by(Year, PondID) |>
  mutate(Predator_change = case_when(
 #   SamplingRound == 1 ~ NA_character_,
    all(Predators == 0) ~ "Absent",
    all(Predators == 1)  ~ "Present",
    Predators[SamplingRound == 1][1] == 0 &
      Predators[SamplingRound == 2][1] == 1 ~ NA_character_,
    Predators[SamplingRound == 1][1] == 1 &
      Predators[SamplingRound == 2][1] == 0 ~ "Present"
  )) |>
  ungroup()

#4. Repeat for larval count
df_change <- df_change |>
  group_by(Year, PondID) |>
  mutate(
    Larval_change_prop = if_else(
      SamplingRound == 2,
      (Larval_count - Larval_count[SamplingRound == 1][1]) /
        Larval_count[SamplingRound == 1][1],
      NA_real_
    )
  ) |>
  ungroup() 

predplot <- df_change |> 
  filter(!is.na(Predator_change))


predplot_p <- predplot |> 
  filter(!is.na(Larval_change_prop)) 

#5. raw plot of density changes, one plot for with pred constantly, 
#one with pred appeared, one without
ggplot(predplot, aes(
  y = Larval_count,
  x = SamplingRound,
  color = Predator_change,
  group = Predator_change
)) +
  geom_point(alpha = 0.3) +
  stat_summary(fun = mean, geom = "line", linewidth = 1) +
  stat_summary(fun = mean, geom = "point", size = 3) +
  stat_summary(fun.data = mean_cl_normal, geom = "errorbar",
               width = 0.1)

ggplot(predplot_p, aes(y = Larval_change_prop, x = Predator_change)) +
  geom_jitter(height = 0.01, width = 0.1)

#6. Model of change in abundance against environmental factors
#add pupae for now, go back and check for emergence traps to see if
#we always found pupae before things started to fly

df_model <- df_change |>
  group_by(Year, PondID) |>
  filter(
    n() == 2,
    all(c(1, 2) %in% SamplingRound)
  ) |>
  summarise(
    Larval_T1 = Larval_count[SamplingRound == 1],
    Larval_T2 = Larval_count[SamplingRound == 2],
    Predator_change = Predator_change[SamplingRound == 2],
    Area = first(Area),
    Average_depth = first(Average_depth),
    Vegetation_cover = first(Vegetation_cover),
    pH = first(pH),
    Conductivity = first(Conductivity),
    Bottom = first(Bottom),
    .groups = "drop"
  ) |>
  mutate(
    Larval_LRR = log((Larval_T2 + 1) / (Larval_T1 + 1))
  )

ggplot(df_model, aes(x = Larval_T1, y = Larval_LRR)) + 
  geom_point()

mod_LRR <- glmmTMB(
  Larval_LRR ~ Predator_change +
    Larval_T1 + 
    log(Area) +
    Average_depth +
    Vegetation_cover +
    pH +
    Conductivity +
    Bottom,
  data = df_model,
  family = gaussian()
)

mod_LRR2 <- glmmTMB(
  Larval_LRR ~ 
    as.factor(Predator_change) +
    Larval_T1 + 
    Area +
    Average_depth +
    Vegetation_cover +
    pH +
    Conductivity +
    Bottom,
  data = df_model,
  family = gaussian()
)

AIC(mod_LRR, mod_LRR2)

car::Anova(mod_LRR2, type = '2')

# Simulate residuals
res <- simulateResiduals(mod_LRR, n = 1000)

# Diagnostic plots
plot(res)
testUniformity(res)
testDispersion(res)
testZeroInflation(res)
testOutliers(res)

#Check collinearity
performance::check_collinearity(mod_LRR)


#Plot predictions
pred_veg_LRR <- emmeans(
  mod_LRR,
  ~ Vegetation_cover,
  at = list(
    Vegetation_cover = seq(
      min(df_model$Vegetation_cover, na.rm = TRUE),
      max(df_model$Vegetation_cover, na.rm = TRUE),
      length.out = 100
    )
  ),
  type = "response",
  weights = "proportional"
) |> 
  as.data.frame()

ggplot(pred_veg_LRR,
                          aes(x = Vegetation_cover, y = emmean)) +
  geom_line() +
  geom_jitter(data = df_model,
              aes(x = Vegetation_cover,
                  y= Larval_LRR)
  ) +
  geom_ribbon(
    aes(ymin = lower.CL, ymax = upper.CL),
    alpha = 0.2
  ) +
  labs(
    x = "Vegetation cover",
    y = "Predicted change in abundance"
  ) +
  theme_classic()+
  theme(
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 16)
  )

pred_pred_LRR <- emmeans(
  mod_LRR,
  ~ Predator_change,
  type = "response",
  weights = "proportional"
) |> 
  as.data.frame()


ggplot(pred_pred_LRR, aes(x = Predator_change, y = emmean)) +
  geom_point(size = 3) +
  geom_point(
    data = df_model,
    aes(x = Predator_change, y = Larval_LRR),
    inherit.aes = FALSE,
    alpha = 0.4
  ) +
  geom_errorbar(
    aes(ymin = lower.CL, ymax = upper.CL),
    width = 0.2
  ) +
  labs(
    x = "Predator presence",
    y = "Predicted change in abundance"
  ) +
  scale_x_discrete(na.translate = FALSE) +
  theme_classic() +
  theme(
    axis.text = element_text(size =14),
    axis.title = element_text(size = 16)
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
      Majority_instar,
      "P" = "4 and P",
      "2" = "3"
    )
  )

levels(df_clean$Majority_instar)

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
                  Conductivity +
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
  labs(
    x = "Vegetation cover",
    y = "Predicted larval abundance"
  ) +
  theme_classic()+
  theme(
    axis.text = element_text(size = 14),
    axis.title = element_text(size = 16)
  )

ggsave(pred_veg_plot_m, filename = "mosquito_vegetation.png",
       dpi = 300, height = 6, width = 8)


pred_predators <- emmeans(
  mod1,
  ~ Predators,
  type = "response",
  weights = "proportional"
) |> 
  as.data.frame()


pred_predator_plot <- ggplot(pred_predators, aes(x = Predators, y = response)) +
  geom_point(size = 3) +
  geom_errorbar(
    aes(ymin = asymp.LCL, ymax = asymp.UCL),
    width = 0.2
  ) +
  labs(
    x = "Predator presence",
    y = "Predicted larval abundance"
  ) +
  theme_classic() +
  theme(
    axis.text = element_text(size =14),
    axis.title = element_text(size = 16)
  )

ggsave(pred_predator_plot, filename = "mosquito_predator.png",
       dpi = 300, height = 6, width = 8)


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
  theme_classic()+
  theme(
    axis.text = element_text(size =14),
    axis.title = element_text(size = 16)
  )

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
  theme_classic()+
  theme(
    axis.text = element_text(size =14),
    axis.title = element_text(size = 16)
  )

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
  theme_classic()+
  theme(
    axis.text = element_text(size =14),
    axis.title = element_text(size = 16)
  )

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

pred_area_pred <- ggplot(pred_area, aes(x = Area, y = prob)) +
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
  theme_classic() +
  theme(
    axis.text = element_text(size =14),
    axis.title = element_text(size = 16)
  )

ggsave(pred_area_pred, filename = "predator_area_log.png",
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


#If we ever want to go back to calculating pseudo-R2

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