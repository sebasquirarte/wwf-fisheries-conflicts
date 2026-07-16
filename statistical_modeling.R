# WWF Ocean Futures Fisheries Conflicts: A Statistical Analysis
# Sebastian Quirarte-Justo | Summer 2026
# Georgia Institute of Technology | Applied Analytics Practicum
# Statistical Modeling and Analysis

# This R script contains code to fit, evaluate, and compare statistical models
# for predicting fisheries conflict violence scores, using variables identified
# during exploratory data analysis.

# Packages ####
library(ggplot2) # data visualization
library(here) # tools for setting project directory
library(readxl) # load excel files
library(dplyr) # data wrangling tools
library(MASS) # ordinal logistic regression
library(ordinal) # cumulative link models, including partial proportional odds
library(nnet) # multinomial logistic regression
if (!requireNamespace("brant", quietly = TRUE)) install.packages("brant")
library(brant) # test proportional odds assumption

# Directory ####
here::i_am("statistical_modeling.R")

# Data Setup ####

fisheries_data <- read_excel(here::here("data", "Merged_HOA_ARC_ECU_WCP_allViolenceScores.xlsx"))

# Setting correct data types across variables 
fisheries_data <- fisheries_data |> 
  dplyr::select(-IncrPressure) |> # removed per sponsor request
  mutate(
    across(c(WeakGov, FishPop, EcoChngeOther, GroundsLim, ForeignFisher,
             IllegalFishing, IncrEfficiency, OpsScales, Markets,
             Poverty, FoodInsecurity, Marginalization, StratLoc, MaritimeCrime,
             Disputed, ForcedLabor),
           as.factor),
    violence_score = factor(violence_score, levels = 1:3, 
                            labels = c("Low", "Medium", "High"), 
                            ordered = TRUE),
    across(c(Disputed, ForcedLabor), ~ na_if(as.character(.x), "NA") |> as.factor())
  )

# Base Ordinal Logistic Regression Model ####

base_model <- polr(
  violence_score ~ WeakGov + FishPop + EcoChngeOther + GroundsLim + ForeignFisher +
    IllegalFishing + IncrEfficiency + OpsScales + Markets + Poverty +
    FoodInsecurity + Marginalization + StratLoc + MaritimeCrime,
  data = fisheries_data,
  Hess = TRUE
)

summary(base_model)

# Coefficient significance (p-values) ####

coef_table <- coef(summary(base_model))
p_values <- pnorm(abs(coef_table[, "t value"]), lower.tail = FALSE) * 2
coef_table <- cbind(coef_table, p_value = p_values)
round(coef_table, 4)

# Proportional Odds Assumption Check ####

brant(base_model)

# Partial Proportional Odds Model ####

partial_model <- clm(
  violence_score ~ EcoChngeOther + FishPop + IncrEfficiency + Markets + Poverty +
    FoodInsecurity + Marginalization + StratLoc,
  nominal = ~ WeakGov + GroundsLim + ForeignFisher + IllegalFishing + OpsScales + MaritimeCrime,
  data = fisheries_data
)

summary(partial_model)

# Multinomial Logistic Regression Model ####

multinom_model <- multinom(
  violence_score ~ WeakGov + FishPop + EcoChngeOther + GroundsLim + ForeignFisher +
    IllegalFishing + IncrEfficiency + OpsScales + Markets + Poverty +
    FoodInsecurity + Marginalization + StratLoc + MaritimeCrime,
  data = fisheries_data
)

summary(multinom_model)

z_values <- summary(multinom_model)$coefficients / summary(multinom_model)$standard.errors
p_values <- (1 - pnorm(abs(z_values), 0, 1)) * 2
round(p_values, 4)

# Odds Ratios ####

odds_ratios <- exp(coef(multinom_model))
round(odds_ratios, 3)

# Model Fit Statistics ####

# Pseudo R-squared (McFadden)
null_model <- multinom(violence_score ~ 1, data = fisheries_data)
mcfadden_r2 <- 1 - (logLik(multinom_model) / logLik(null_model))
mcfadden_r2

# Classification accuracy
predicted_class <- predict(multinom_model, type = "class")
confusion_matrix <- table(Predicted = predicted_class, Actual = fisheries_data$violence_score)
confusion_matrix

accuracy <- sum(diag(confusion_matrix)) / sum(confusion_matrix)
accuracy

# Class-Weighted Model ####

class_weights <- fisheries_data |> 
  count(violence_score) |> 
  mutate(weight = max(n) / n) |> 
  dplyr::select(violence_score, weight)

fisheries_data <- fisheries_data |> 
  left_join(class_weights, by = "violence_score")

weighted_model <- multinom(
  violence_score ~ WeakGov + FishPop + EcoChngeOther + GroundsLim + ForeignFisher +
    IllegalFishing + IncrEfficiency + OpsScales + Markets + Poverty +
    FoodInsecurity + Marginalization + StratLoc + MaritimeCrime,
  data = fisheries_data,
  weights = weight
)

# Classification accuracy with weighted model
predicted_class_weighted <- predict(weighted_model, type = "class")
confusion_matrix_weighted <- table(Predicted = predicted_class_weighted, Actual = fisheries_data$violence_score)
confusion_matrix_weighted

accuracy_weighted <- sum(diag(confusion_matrix_weighted)) / sum(confusion_matrix_weighted)
accuracy_weighted

# Model Comparison Table ####

model_comparison <- tibble::tibble(
  Model = c("Unweighted Multinomial", "Class-Weighted Multinomial"),
  Overall_Accuracy = c(accuracy, accuracy_weighted),
  High_Sensitivity = c(
    confusion_matrix["High", "High"] / sum(confusion_matrix[, "High"]),
    confusion_matrix_weighted["High", "High"] / sum(confusion_matrix_weighted[, "High"])
  ),
  Medium_Sensitivity = c(
    confusion_matrix["Medium", "Medium"] / sum(confusion_matrix[, "Medium"]),
    confusion_matrix_weighted["Medium", "Medium"] / sum(confusion_matrix_weighted[, "Medium"])
  ),
  Low_Sensitivity = c(
    confusion_matrix["Low", "Low"] / sum(confusion_matrix[, "Low"]),
    confusion_matrix_weighted["Low", "Low"] / sum(confusion_matrix_weighted[, "Low"])
  )
) |> 
  dplyr::mutate(across(where(is.numeric), ~ round(.x, 3)))

model_comparison

# Odds Ratio Forest Plot ####

# Figure 8: Odds Ratios for Conflict Drivers by Violence Level

or_data <- broom::tidy(multinom_model, conf.int = TRUE, exponentiate = TRUE) |> 
  filter(term != "(Intercept)")

ggplot(or_data, aes(x = estimate, y = reorder(term, estimate), color = y.level)) +
  geom_point(position = position_dodge(width = 0.6), size = 3) +
  geom_errorbar(aes(xmin = conf.low, xmax = conf.high), 
                position = position_dodge(width = 0.6), width = 0.5, orientation = "y") +
  geom_vline(xintercept = 1, linetype = "dashed", color = "grey40") +
  scale_x_log10() +
  scale_color_manual(values = c("Medium" = "#79e1be", "High" = "#33bfbc")) +
  labs(x = "Odds Ratio (log scale)", y = NULL, color = "Violence Level") +
  theme_minimal(base_size = 20)

# Multinomial Model with Region (Arctic excluded) ####

fisheries_data_regional <- fisheries_data |> 
  filter(!region %in% c("South Asia", "Arctic")) |> 
  mutate(region = droplevels(region))

multinom_region_model <- multinom(
  violence_score ~ FishPop + MaritimeCrime + IllegalFishing + ForeignFisher +
    EcoChngeOther + Poverty + region,
  data = fisheries_data_regional
)

summary(multinom_region_model)

z_values <- summary(multinom_region_model)$coefficients / summary(multinom_region_model)$standard.errors
p_values <- (1 - pnorm(abs(z_values), 0, 1)) * 2
round(p_values, 4)

odds_ratios <- exp(coef(multinom_region_model))
round(odds_ratios, 3)

# Base Model (no region) on Same Subset, for Fair Comparison ####

base_model_subset <- multinom(
  violence_score ~ FishPop + MaritimeCrime + IllegalFishing + ForeignFisher +
    EcoChngeOther + Poverty,
  data = fisheries_data_regional
)

# Likelihood ratio test: does adding region improve fit?
anova(base_model_subset, multinom_region_model2, test = "Chisq")

# AIC comparison
AIC(base_model_subset, multinom_region_model2)

# Accuracy comparison
predicted_class_region <- predict(multinom_region_model2, type = "class")
confusion_matrix_region <- table(Predicted = predicted_class_region, Actual = fisheries_data_regional$violence_score)
accuracy_region <- sum(diag(confusion_matrix_region)) / sum(confusion_matrix_region)
accuracy_region
