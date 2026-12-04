# HDS-racewalk-multinomial
# Penalised Multinomial Logistic Regression on Race-Walking Metabolomics

R code for my High-Dimensional Statistics mini-project (Durham University, 2026):
classifying exercise and recovery time points (REST, STAT, REC3, REC22)
from blood metabolites and lipids using ridge, lasso, elastic net and
discriminative power (DP) lasso penalties.

## Data
The `data/` folder contains the six targeted metabolomics/lipidomics
files (analyses AN005485–AN005490) from Metabolomics Workbench study
ST003349 (https://doi.org/10.21228/M8C802), accompanying:

He, Y. et al. (2025). Plasma metabolomics dataset of race-walking athletes
illuminating systemic metabolic reaction of exercise. *Scientific Data*, 12: 448.

## How to run
1. Download or clone this repository.
2. Open `Mini_Project_Code-copy.R` with the working directory set to this folder.
3. Install the required packages if needed:
   `install.packages(c("glmnet", "clusterSim", "reshape2", "ggplot2"))`
4. Run the script from top to bottom. It merges the six files, cleans
   and log-transforms and scales the data, and fits all the models.
