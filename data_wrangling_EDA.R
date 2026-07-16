# WWF Ocean Futures Fisheries Conflicts: A Statistical Analysis
# Sebastian Quirarte-Justo | Summer 2026
# Georgia Institute of Technology | Applied Analytics Practicum
# Data Wrangling and EDA

# This R script contains code to load, clean, transform, and perform EDA of 
# fisheries conflicts data for downstream statistical analysis. 

# Packages ####
library(ggplot2) # data visualization
library(here) # tools for setting proyect directory
library(readxl) # load excel files
library(dplyr) # data wrangling tools
library(tidyr) # tools to create tidy data
library(rstatix) # effect size tools
library(purrr) # tools for vectors and funcitons
library(reshape2) # reshape data between long and wide formats
library(Hmisc) # correlation matrices with p-values
library(zoo) # tools for rolling average
library(MASS) # ordinal logistic regression and other statistical models
library(car) # variance inflation factor (VIF) for multicollinearity checks

# Directory ####
here::i_am("data_wrangling_EDA.R")

# Loading Data #### 
fisheries_data <- read_excel(here::here("data", "Merged_HOA_ARC_ECU_WCP_allViolenceScores.xlsx"))

# Exploratory Data Analysis ####

## Fisheries Conflicts Dataset ####

# Setting correct data types across variables 
fisheries_data <- fisheries_data |> 
  dplyr::select(-IncrPressure) |> # removed per sponsor request
  mutate(
    across(c(region, WeakGov, FishPop, EcoChngeOther, GroundsLim, ForeignFisher,
             IllegalFishing, IncrEfficiency, OpsScales, Markets,
             Poverty, FoodInsecurity, Marginalization, StratLoc, MaritimeCrime,
             Disputed, ForcedLabor),
           as.factor),
    violence_score = factor(violence_score, levels = 1:3, 
                            labels = c("Low", "Medium", "High"), 
                            ordered = TRUE),
    across(c(Disputed, ForcedLabor), ~ na_if(as.character(.x), "NA") |> as.factor())
  )

str(fisheries_data)
summary(fisheries_data)

### Missing data ####
missing_summary <- fisheries_data |> 
  summarise(across(everything(), ~ mean(is.na(.x)))) |> 
  pivot_longer(everything(), names_to = "variable", values_to = "pct_na") |> 
  arrange(desc(pct_na))

missing_summary

# Note: 'ForcedLabor' has 85.3% misisng data and 'Disputed' is missing 20.6% while
# all other variables have no missing data. 

fisheries_data |> 
  group_by(region) |> 
  summarise(pct_missing_disputed = mean(is.na(Disputed)))

# Note: 'Dsiputed' is completely missing from the Arctic and South America regions,
# with no missing values on all regions. 

### Distribution of violence_score ####
fisheries_data |> 
  count(violence_score) |> 
  mutate(pct = n / sum(n) * 100)

# Figure 1: Violence Score Distribution
fisheries_data |> 
  count(violence_score) |> 
  mutate(pct = n / sum(n)) |> 
  ggplot(aes(x = violence_score, y = n, fill = violence_score)) +
  geom_col() +
  geom_text(aes(label = paste0(n, " (", scales::percent(pct, accuracy = 0.1), ")")),
            vjust = -0.5, size = 5) +
  scale_fill_manual(values = c("Low" = "#c5f4c1", "Medium" = "#79e1be", "High" = "#33bfbc")) +
  scale_y_continuous(limits = c(0, 500)) +
  labs(x = NULL, y = "Count") +
  theme_minimal(base_size = 20) +
  theme(legend.position = "none",
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        axis.title.y = element_text(margin = margin(r = 15)))

# Note: Low and Medium are balanced at around 44% each, High is underrepresented at 12.6%

### Distribution of violence_score by region ####
fisheries_data |> 
  count(region, violence_score) |> 
  group_by(region) |> 
  mutate(pct = n / sum(n) * 100)

# Figure 2: Violence Score Distribution by Region
fisheries_data |> 
  count(region, violence_score) |> 
  group_by(region) |> 
  mutate(pct = n / sum(n)) |> 
  ggplot(aes(x = region, y = pct, fill = violence_score)) +
  geom_col(position = 'fill') +
  scale_y_continuous(labels = scales::percent) +
  scale_fill_manual(values = c("Low" = "#c5f4c1", "Medium" = "#79e1be", "High" = "#33bfbc")) +
  labs(x = NULL, y = "Proportion of Events", fill = "Violence Score") +
  theme_minimal(base_size = 20) +
  theme(axis.text.x = element_text(angle = 30, hjust = 0.8),
        legend.title = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank())

# Note: Violence score is not evenly distributed across regions. Horn of Africa has
# the highest proportion of high violence scores (17.5%). Arctic only has low and
# 3 medium violence scores and South Asia has only medium violence scores. 

### Sample sizes by regions ####
fisheries_data |> count(region)
chisq.test(table(fisheries_data$region, fisheries_data$violence_score))

# Note: South Asia only has 2 events. 

# Chi-Squared test of violence scores across regions excluding South Asia
fisheries_data |> 
  filter(region != "South Asia") |> 
  count(region, violence_score) |> 
  tidyr::pivot_wider(names_from = violence_score, values_from = n, values_fill = 0) |> 
  tibble::column_to_rownames("region") |> 
  as.matrix() |> 
  chisq.test()

# Cramér's V of violence scores across regions 
cont_table <- fisheries_data |> 
  filter(region != "South Asia") |> 
  count(region, violence_score) |> 
  tidyr::pivot_wider(names_from = violence_score, values_from = n, values_fill = 0) |> 
  tibble::column_to_rownames("region") |> 
  as.matrix()
rstatix::cramer_v(cont_table)

# Region is significantly associated with violence score (χ² = 139.54, df = 6, 
# p < 0.001, Cramér's V = 0.26)

### Prevalence of conflict drivers ####
driver_vars <- c("WeakGov", "FishPop", "EcoChngeOther", "GroundsLim", "ForeignFisher",
                 "IllegalFishing", "IncrEfficiency", "OpsScales", "Markets",
                 "Poverty", "FoodInsecurity", "Marginalization", "StratLoc", "MaritimeCrime")

driver_prevalence <- fisheries_data |> 
  summarise(across(all_of(driver_vars), ~ mean(.x == "1"))) |> 
  pivot_longer(everything(), names_to = "driver", values_to = "pct_present") |> 
  arrange(desc(pct_present))

driver_prevalence
  
# Figure 3: Prevalence of conflict drivers
fisheries_data |> 
  summarise(across(all_of(driver_vars), ~ mean(.x == "1"))) |> 
  pivot_longer(everything(), names_to = "driver", values_to = "pct_present") |> 
  mutate(pct_group = case_when(
    pct_present < 0.05 ~ "< 5%",
    pct_present < 0.30 ~ "5–30%",
    TRUE ~ "> 30%"
  ),
  pct_group = factor(pct_group, levels = c("< 5%", "5–30%", "> 30%"))) |> 
  ggplot(aes(x = reorder(driver, pct_present), y = pct_present, fill = pct_group)) +
  geom_col() +
  geom_text(aes(label = scales::percent(pct_present, accuracy = 0.1)),
            hjust = -0.1, size = 5) +
  coord_flip() +
  scale_y_continuous(labels = scales::percent, limits = c(0, 0.6), expand = expansion(mult = c(0, 0.05))) +
  scale_x_discrete(expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = c("< 5%" = "#c5f4c1", "5–30%" = "#79e1be", "> 30%" = "#33bfbc")) +
  labs(x = NULL, y = "Proportion of Events", fill = "Prevalence") +
  theme_minimal(base_size = 20)
  
# Note: The drivers most present across this dataset are GroundsLim (55.1%), 
# IllegalFishing (44.8%), ForeignFisher (37.9%), FishPop (33.6%) and WeakGov (30.1%).
# FoodInsecurity (4.2%) and OpsScales (4.9%) are quite rare.

### Drivers association with violence score ####
driver_assoc <- map_dfr(driver_vars, function(var) {
  tbl <- table(fisheries_data[[var]], fisheries_data$violence_score)
  test <- chisq.test(tbl)
  tibble(driver = var, p_value = test$p.value, cramers_v = rstatix::cramer_v(tbl))}) |> 
  mutate(p_adj = p.adjust(p_value, method = "BH")) |> 
  arrange(p_adj)

# Figure 4: Association Between Conflict Drivers and Violence Score
driver_assoc |> 
  mutate(
    effect_size = case_when(
      cramers_v < 0.10 ~ "Negligible",
      cramers_v < 0.30 ~ "Small",
      TRUE ~ "Moderate"
    ),
    effect_size = factor(effect_size, levels = c("Moderate", "Small", "Negligible")),
    driver = reorder(driver, cramers_v)
  ) |> 
  ggplot(aes(x = driver, y = cramers_v, fill = effect_size)) +
  geom_col() +
  geom_text(aes(label = scales::number(cramers_v, accuracy = 0.01)),
            hjust = -0.1, size = 5) +
  coord_flip() +
  scale_y_continuous(limits = c(0, 0.4), expand = expansion(mult = c(0, 0.05))) +
  scale_x_discrete(expand = expansion(mult = c(0, 0.05))) +
  scale_fill_manual(values = c("Negligible" = "#c5f4c1", "Small" = "#79e1be", "Moderate" = "#33bfbc")) +
  labs(x = NULL, y = "Cramér's V", fill = "Effect Size") +
  theme_minimal(base_size = 20)

driver_assoc

# Note: All conflict driver variables showed statistically significant associations 
# with violence score, even after applying a correction for multiple comparisons
# (p < 0.05). Cramér's V ranged from weak (GroundsLim, StratLoc, V ≈ 0.08) to 
# moderate (FishPop, MaritimeCrime, IllegalFishing, V ≈ 0.32–0.33), suggesting 
# that while most drivers carry some signal, a small subset of variables are the
# strongest individual predictors of conflict severity.

### Driver co-occurrence (correlation matrix) ####
cor_test <- fisheries_data |> 
  select(all_of(driver_vars)) |> 
  mutate(across(everything(), ~ as.numeric(as.character(.x)))) |> 
  as.matrix() |> 
  rcorr()

r_vals <- reshape2::melt(cor_test$r, value.name = "r")
p_vals <- reshape2::melt(cor_test$P, value.name = "p")

cor_sig <- r_vals |> 
  left_join(p_vals, by = c("Var1", "Var2")) |> 
  mutate(r_sig = if_else(is.na(p) | p < 0.05, r, NA_real_))

# Figure 5: Correlation Between Conflict Drivers (significant only)
cor_sig |> 
  ggplot(aes(x = Var1, y = Var2, fill = r_sig)) +
  geom_tile() +
  geom_text(aes(label = ifelse(!is.na(r_sig), scales::number(r_sig, accuracy = 0.01), "")), size = 3) +
  scale_fill_gradient2(low = "#c5f4c1", mid = "white", high = "#33bfbc", midpoint = 0, na.value = "white") +
  theme_minimal(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
  labs(x = NULL, y = NULL, fill = "r")

# Most pairwise correlations between conflict drivers were weak (|r| < 0.3),
# supporting the near-independence assumption underlying the BH correction 
# applied earlier. A few moderate correlations emerged: GroundsLim and 
# ForeignFisher (r = 0.49), ForeignFisher and IllegalFishing (r = 0.49), and 
# Poverty and FoodInsecurity (r = 0.50), reflecting plausible conceptual 
# overlap between these drivers. These pairs should be monitored for 
# multicollinearity in subsequent regression modeling.

### Fisheries conflict events and violence score over time ####

# Figure 6: Fisheries Conflict Events Over Time
# Violence score and event frequency over time
fisheries_data |> 
  count(year, violence_score) |> 
  ggplot(aes(x = year, y = n, fill = violence_score)) +
  geom_col(position = "stack") +
  scale_x_continuous(breaks = seq(min(fisheries_data$year), 2024, by = 2), 
                     limits = c(NA, 2025), 
                     expand = expansion(mult = c(0, 0))) +
  scale_fill_manual(values = c("Low" = "#c5f4c1", "Medium" = "#79e1be", "High" = "#33bfbc")) +
  labs(x = NULL, y = "Number of Events", fill = "Violence Score") +
  theme_minimal(base_size = 20) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.y = element_text(margin = margin(r = 15)))

# Figure 7: Average violence score over time
fisheries_data |> 
  group_by(year) |> 
  summarise(mean_violence = mean(as.numeric(violence_score))) |> 
  mutate(rolling_avg = zoo::rollmean(mean_violence, k = 3, fill = NA, align = "center")) |> 
  ggplot(aes(x = year)) +
  geom_line(aes(y = mean_violence), color = "#33bfbc", linewidth = 2) +
  geom_point(aes(y = mean_violence), color = "#33bfbc", size = 3) +
  geom_line(aes(y = rolling_avg), color = "#c5f4c1", linewidth = 2, linetype = "dashed") +
  scale_y_continuous(limits = c(0.5, 2.5)) +
  scale_x_continuous(breaks = seq(min(fisheries_data$year), max(fisheries_data$year), by = 2)) +
  labs(x = NULL, y = "Mean Violence Score") +
  theme_minimal(base_size = 20) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        axis.title.y = element_text(margin = margin(r = 15)))

cor.test(fisheries_data$year, as.numeric(fisheries_data$violence_score), method = "spearman")

# Note: No significant monotonic relationship between year and violence score 
# (Spearman's ρ = -0.045, p = 0.140), suggesting conflict severity has remained
# relatively stable over the study period rather than trending up or down.

### VIF check on the moderately correlated drivers ####        
vif_model <- polr(violence_score ~ GroundsLim + ForeignFisher + IllegalFishing + Poverty + FoodInsecurity, 
                  data = fisheries_data)
car::vif(vif_model)

# Note: Variance inflation factors (VIF) for the five drivers showing moderate 
# pairwise correlations ranged from 1.23 to 1.74, well below common thresholds 
# for concern (VIF > 5), indicating multicollinearity is not a substantial issue for these predictors.

### Region × driver interaction check ####
fisheries_data |> 
  filter(region != "South Asia") |> 
  group_by(region) |> 
  summarise(across(c(FishPop, IllegalFishing, ForeignFisher, MaritimeCrime), ~ mean(.x == "1")))

# The prevalence of top predictive drivers varied substantially by region. Fish 
# population decline was most common in Arctic and Oceania events, while maritime
# crime was disproportionately concentrated in the Horn of Africa. This heterogeneity 
# supports that predictor importance may not generalize uniformly across regions,
# motivating region-stratified or interaction-based modeling approaches.
