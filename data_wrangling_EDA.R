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

# Directory ####
here::i_am("data_wrangling_EDA.R")

# Loading Data #### 
fisheries_data <- read_excel(here::here("data", "Merged_HOA_ARC_ECU_WCP_allViolenceScores.xlsx"))

# 