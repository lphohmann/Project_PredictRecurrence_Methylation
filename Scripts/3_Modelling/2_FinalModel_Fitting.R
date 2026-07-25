#!/usr/bin/env Rscript
################################################################################
# Final Fine-Gray Model training
# Author: Lennart Hohmann
################################################################################
# LIBRARIES
################################################################################
setwd("~/PhD_Workspace/Project_PredictRecurrenceGex/")

library(readr)          # fast CSV reading
library(dplyr)          # data manipulation
library(survival)       # Surv objects
library(glmnet)         # elastic net Cox regression
library(cmprsk)         # competing risks
library(caret)          # CV fold creation
library(data.table)     # fast data reading
library(riskRegression) # Score() for competing risks metrics
library(prodlim)        # prodlim::Hist()
library(devtools)
library(fastcmprsk)

source("./Src/utils.R")

################################################################################
# COMMAND LINE ARGUMENTS
################################################################################
args <- commandArgs(trailingOnly = TRUE)

COHORT_NAME <- "TNBC" # 'TNBC', 'ERpHER2n', 'All'
if (length(args) == 1) COHORT_NAME <- args[1]

################################################################################
# INPUT / OUTPUT
################################################################################
SCRIPT_NAME <- "finegray_finalModel"

INFILE_MOLECULAR   <- "./Data/Molecular/train_gex_tpm.csv"
INFILE_CLINICAL    <- "./Data/Clinical/train_clinical.csv"
#FEATURE_SUBSET     <- ""

COHORT_TRAIN_IDS_PATHS <- list(
  TNBC     = "./Data/Set_definitions/Train_subcohorts/TNBC_train_ids.csv",
  ERpHER2n = "./Data/Set_definitions/Train_subcohorts/ERpHER2n_train_ids.csv",
  All      = "./Data/Set_definitions/Train_subcohorts/All_train_ids.csv"
)

current_output_dir <- file.path("./Output", COHORT_NAME)
dir.create(current_output_dir, recursive = TRUE, showWarnings = FALSE)

################################################################################
# LOGGING
################################################################################
# log_path <- file.path(current_output_dir,
#                       sprintf("%s_%s.log", SCRIPT_NAME,
#                               format(Sys.time(), "%Y%m%d_%H%M%S")))
# # comment to switch off logging
# log_con <- file(log_path, open = "wt")
# sink(log_con, type = "output", split = TRUE)
# sink(log_con, type = "message")


################################################################################
# PARAMETERS
################################################################################
# Cross-validation (only used here for the inner tuning loops, since the
# final model is fit on ALL training data - there is no outer CV split)
N_INNER_FOLDS     <- 5
VARIANCE_QUANTILE <- 0.25
ALPHA_GRID        <- c(0.5)#c(0.5, 0.7, 0.9)

# Cohort-specific
ADMIN_CENSORING_CUTOFF <- if (COHORT_NAME == "TNBC") 5.01 else NULL
EVAL_TIMES             <- if (COHORT_NAME == "TNBC") 1:5 else 1:10

# Clinical variables (final combined model only)
CLIN_CONT        <- c("Age", "Size.mm")
CLIN_CATEGORICAL <- if (COHORT_NAME == "All") c("NHG", "LN", "ER", "PR", "HER2") else c("NHG", "LN")
CLINVARS_ALL     <- c(CLIN_CONT, CLIN_CATEGORICAL)

################################################################################
# RUN INFO
################################################################################
start_time <- Sys.time()
cat(paste(rep("=", 80), collapse = ""), "\n")
cat(sprintf("%s\n", toupper(SCRIPT_NAME)))
cat(sprintf("Started:             %s\n", start_time))
cat(sprintf("Cohort:              %s\n", COHORT_NAME))
cat(sprintf("Clinical variables:  %s\n", paste(CLINVARS_ALL, collapse = ", ")))
cat(sprintf("Evaluation times:    %s\n", paste(EVAL_TIMES,   collapse = ", ")))
#cat(sprintf("Log file:            %s\n", log_path))
cat(paste(rep("=", 80), collapse = ""), "\n\n")

################################################################################
# DATA LOADING AND PREPROCESSING
################################################################################

cat(sprintf("\n========== LOADING DATA ==========\n"))

# Load sample IDs
train_ids <- read_csv(
  COHORT_TRAIN_IDS_PATHS[[COHORT_NAME]], 
  col_names = FALSE, 
  show_col_types = FALSE
)[[1]]

clinical_data <- load_clinical_data(train_ids, INFILE_CLINICAL)
tpm_matrix    <- load_expression_data(train_ids, INFILE_MOLECULAR)

# Subset to predefined genes
#if (!is.null(FEATURE_SUBSET)) {
# subset
#}

################################################################################
# clinical matrix 
################################################################################

# Apply administrative censoring if needed
if (!is.null(ADMIN_CENSORING_CUTOFF)) {
  clinical_data <- apply_admin_censoring(
    clinical_data, "RFi_years", "RFi_event", ADMIN_CENSORING_CUTOFF
  )
  clinical_data <- apply_admin_censoring(
    clinical_data, "OS_years", "OS_event", ADMIN_CENSORING_CUTOFF
  )
}

clinical_data$LN <- gsub("N\\+", "Np", clinical_data$LN)
clin <- clinical_data[c(CLIN_CONT, CLIN_CATEGORICAL)]
clin <- clin[rownames(tpm_matrix), , drop = FALSE]
encoded_result <- onehot_encode_clinical(clin, CLIN_CATEGORICAL)

################################################################################
# COMPETING RISKS OUTCOME DEFINITION
################################################################################

cat(sprintf("\n========== DEFINING OUTCOMES ==========\n"))

# Create competing risks coding
# Event = 0: Censored
# Event = 1: Recurrence (outcome of interest)
# Event = 2: Death without recurrence (competing risk)

clinical_data$DeathNoR_event <- as.integer(
  clinical_data$OS_event == 1 & clinical_data$RFi_event == 0
)
clinical_data$DeathNoR_years <- clinical_data$OS_years

clinical_data$CompRisk_event_coded <- 0
clinical_data$CompRisk_event_coded[clinical_data$RFi_event == 1] <- 1
clinical_data$CompRisk_event_coded[clinical_data$DeathNoR_event == 1] <- 2

clinical_data$time_to_CompRisk_event <- pmin(
  clinical_data$RFi_years, 
  clinical_data$DeathNoR_years
)

# Print outcome summary
cat(sprintf("Competing risks summary:\n"))
cat(sprintf("  Censored: %d (%.1f%%)\n", 
            sum(clinical_data$CompRisk_event_coded == 0),
            100 * mean(clinical_data$CompRisk_event_coded == 0)))
cat(sprintf("  RFI events: %d (%.1f%%)\n", 
            sum(clinical_data$CompRisk_event_coded == 1),
            100 * mean(clinical_data$CompRisk_event_coded == 1)))
cat(sprintf("  Death without Recurrence: %d (%.1f%%)\n", 
            sum(clinical_data$CompRisk_event_coded == 2),
            100 * mean(clinical_data$CompRisk_event_coded == 2)))

# Create survival objects for CoxNet
y_rfi <- Surv(clinical_data$RFi_years, clinical_data$RFi_event)
y_death_no_r <- Surv(clinical_data$DeathNoR_years, clinical_data$DeathNoR_event)

################################################################################
# TRAIN FINAL MODEL ON ALL DATA
################################################################################

cat(sprintf("Training data: n=%d (RFi=%d, Death=%d)\n",
            nrow(tpm_matrix), 
            sum(clinical_data$RFi_event), 
            sum(clinical_data$DeathNoR_event)))

# --------------------------------------------------------------------------
# Reduce dimensionality before elastic net (variance filter on the FULL
# training set, same as done per-fold in the nested CV script)

X_filtered <- prepare_filtered_features(
  X = tpm_matrix,
  vars_preserve = NULL,
  variance_quantile = VARIANCE_QUANTILE
)
# bug
X_train_filtered <- prepare_filtered_features(
  X = X_train,
  vars_preserve = NULL,
  variance_quantile = VARIANCE_QUANTILE
)


# --------------------------------------------------------------------------
# CoxNet for RFI
cat(sprintf("\n========== COXNET FOR RFI ==========\n"))
rfi_model <- tune_and_fit_coxnet(
  X_train = X_filtered,
  y_train = y_rfi,
  clinical_train = clinical_data,        # FIX: was undefined `clinical_train`
  event_col = "RFi_event",
  alpha_grid = ALPHA_GRID,
  penalty_factor = rep(1, ncol(X_filtered)),
  n_inner_folds = N_INNER_FOLDS,
  outcome_name = "RFI"
)

# Extract coefficients and features
rfi_coef_res <- extract_nonzero_coefs(rfi_model$final_fit)
coef_rfi_df <- rfi_coef_res$coef_df
features_rfi <- rfi_coef_res$features
cat(sprintf(
  "BEST RFI MODEL: Alpha=%.2f, Lambda=%.6f, Features=%d\n",
  rfi_model$best_alpha, 
  rfi_model$best_lambda, 
  length(features_rfi)
))
cat("Selected:", paste(features_rfi, collapse=", "), "\n")

# --------------------------------------------------------------------------
# CoxNet for Death without Recurrence
cat(sprintf("\n========== COXNET FOR DEATH w/o RECURRENCE ==========\n"))
death_model <- tune_and_fit_coxnet(
  X_train = X_filtered,
  y_train = y_death_no_r,
  clinical_train = clinical_data,
  event_col = "DeathNoR_event",
  alpha_grid = ALPHA_GRID,
  penalty_factor = rep(1, ncol(X_filtered)),
  n_inner_folds = N_INNER_FOLDS,
  outcome_name = "DeathNoR"
)
# Extract coefficients and features
death_coef_res <- extract_nonzero_coefs(death_model$final_fit)
coef_death_df <- death_coef_res$coef_df
features_death <- death_coef_res$features
cat(sprintf(
  "BEST DeathNoR MODEL: Alpha=%.2f, Lambda=%.6f, Features=%d\n",
  death_model$best_alpha, 
  death_model$best_lambda, 
  length(features_death)
))
cat("Selected:", paste(features_death, collapse=", "), "\n")

# --------------------------------------------------------------------------
# Pool Features from Both Models
features_pooled <- union(features_rfi, features_death)
cat(sprintf("\n--- Feature Pooling ---\n"))
cat(sprintf("RFI features: %d\n", length(features_rfi)))
cat(sprintf("Death features: %d\n", length(features_death)))
cat(sprintf("Overlap: %d\n", length(intersect(features_rfi, features_death))))
cat(sprintf("Pooled total: %d\n", length(features_pooled)))

# Prepare Fine-Gray input
# FIX: pooled features are pulled from the FULL (unfiltered) expression
# matrix, matching what the nCV script does with X_train - `X` was never
# defined in the original draft of this script.
X_pooled <- tpm_matrix[, features_pooled, drop = FALSE]

###############################################################################
# Fit Penalized Fine-Gray Model (RS Construction)
###############################################################################
cat(sprintf("\n========== PENALIZED FINE-GRAY (RS CONSTRUCTION) ==========\n"))
pFG_res <- fit_penalized_finegray_cv(
  X_input = X_pooled,
  clinical_input = clinical_data,
  alpha_seq = 0,
  lambda_seq = NULL,
  cr_time = "time_to_CompRisk_event",
  cr_event = "CompRisk_event_coded",
  penalty = "RIDGE",
  n_inner_folds = 3
)
# Extract genes and their coefficients
pFG_selected_genes <- pFG_res$results_table$feature[pFG_res$results_table$selected]
pFG_gene_coefs <- setNames(
  pFG_res$results_table$pFG_coefficient[pFG_res$results_table$selected],
  pFG_selected_genes
)
# Extract scaling parameters (genes were scaled inside pFG model)
pFG_gene_scaling <- list(
  center = setNames(
    pFG_res$results_table$scale_center[pFG_res$results_table$selected],
    pFG_selected_genes
  ),
  scale = setNames(
    pFG_res$results_table$scale_scale[pFG_res$results_table$selected],
    pFG_selected_genes
  )
)
cat(sprintf("BEST PENALIZED FG: Alpha=%.2f, Lambda=%.6f, Genes=%d\n",
            pFG_res$best_alpha,
            pFG_res$best_lambda,
            length(pFG_selected_genes)))
cat("Selected Genes:", paste(pFG_selected_genes, collapse=", "), "\n")

###############################################################################
# Calculate Expression Risk Score (RS)
###############################################################################
rs_res <- calculate_expression_risk_score(
  X_data = X_pooled,
  gene_coefficients = pFG_gene_coefs,
  scaling_params = pFG_gene_scaling,
  verbose = TRUE
)
RS <- rs_res$rs
# scale
rs_scaled <- scale(RS)
rs_scaling <- list(
  center = attr(rs_scaled, "scaled:center"),
  scale = attr(rs_scaled, "scaled:scale")
)
RS <- as.numeric(rs_scaled)
cat("  RS scaled to mean=0, sd=1\n")

###############################################################################
# Prepare Data for Final Unpenalized Fine-Gray Model
###############################################################################
cat(sprintf("\n--- Preparing Final Model Data ---\n"))
# Verify row alignment
if (!identical(rownames(clinical_data), rownames(X_pooled))) {
  stop("Row names don't match between clinical_data and X_pooled")
}
# Build training data
fgr_data <- data.frame(
  time_to_CompRisk_event = clinical_data$time_to_CompRisk_event,
  CompRisk_event_coded = clinical_data$CompRisk_event_coded,
  encoded_result$encoded_df[rownames(X_pooled), , drop = FALSE],
  RS = RS,
  row.names = rownames(clinical_data)
)
# Scale clinical continuous variables
clin_scaled <- scale(fgr_data[, CLIN_CONT, drop = FALSE])
clin_scaling <- list(
  variables = CLIN_CONT,
  center = attr(clin_scaled, "scaled:center"),
  scale = attr(clin_scaled, "scaled:scale")
)
fgr_data[, CLIN_CONT] <- clin_scaled
cat(sprintf("Final model predictors: %s\n", 
            paste(setdiff(colnames(fgr_data), 
                          c("time_to_CompRisk_event", "CompRisk_event_coded")), 
                  collapse=", ")))

###############################################################################
# Fit Unpenalized Fine-Gray Model
###############################################################################
predictor_clin <- colnames(encoded_result$encoded_df)

fgr_RS_data       <- fgr_data[, c("time_to_CompRisk_event", "CompRisk_event_coded", "RS")]
fgr_CLIN_data     <- fgr_data[, c("time_to_CompRisk_event", "CompRisk_event_coded", predictor_clin)]
fgr_COMBINED_data <- fgr_data[, c("time_to_CompRisk_event", "CompRisk_event_coded", predictor_clin, "RS")]

fgr_COMBINED <- fit_fine_gray_model(
  fgr_data = fgr_COMBINED_data,
  cr_time = "time_to_CompRisk_event",
  cr_event = "CompRisk_event_coded",
  cause = 1
)
fgr_COMBINED <- fgr_COMBINED$model

# RS-only model
fgr_RS <- fit_fine_gray_model(
  fgr_data = fgr_RS_data,
  cr_time = "time_to_CompRisk_event",
  cr_event = "CompRisk_event_coded",
  cause = 1
)
fgr_RS <- fgr_RS$model

# clinical-only model
fgr_CLIN <- fit_fine_gray_model(
  fgr_data = fgr_CLIN_data,
  cr_time = "time_to_CompRisk_event",
  cr_event = "CompRisk_event_coded",
  cause = 1
)
fgr_CLIN <- fgr_CLIN$model

###############################################################################
# Variable Importance for Combined model
###############################################################################

# # Calculate Variable Importance
# cat("\n--- Fine-Gray Variable Importance ---\n")
# vimp_fgr_COMBINED <- calculate_fgr_importance(
#   fgr_model = fgr_COMBINED,
#   encoded_cols = encoded_result$encoded_cols,
#   verbose = FALSE
# )
# print(vimp_fgr_COMBINED)

###############################################################################
# CALCULATE RISK SCORE CUTOFF FOR DICHOTOMIZATION
###############################################################################
cat(sprintf("\n--- Timepoint Risk Score Cutoffs ---\n"))

# FIX: rows in fgr_data are already aligned with clinical_data (built directly
# from it above, and we verified identical rownames earlier), so a direct
# assignment is correct and avoids relying on a `Sample` column that may not
# exist in clinical_data.
fgr_data$RFi_event <- clinical_data$RFi_event
fgr_data$RFi_years <- clinical_data$RFi_years

rs_cutoff_res       <- compute_risk_cutoffs(fgr_RS,   fgr_RS_data,   fgr_data, EVAL_TIMES)
clin_cutoff_res     <- compute_risk_cutoffs(fgr_CLIN, fgr_CLIN_data, fgr_data, EVAL_TIMES)
combined_cutoff_res <- compute_risk_cutoffs(fgr_COMBINED, fgr_COMBINED_data, fgr_data, EVAL_TIMES)

# Log diagnostics
# FIX: iterate over names(cutoff_list) so the label actually matches the
# model - the previous version looped over the list *values*, so
# names(res) inside the loop referred to the internal structure of each
# result (e.g. "cutoffs", "diagnostics") rather than "RS"/"Clinical"/"Combined".
cutoff_list <- list(RS = rs_cutoff_res, Clinical = clin_cutoff_res, Combined = combined_cutoff_res)
for (nm in names(cutoff_list)) {
  cat(sprintf("\n%s model cutoffs:\n", nm))
  print(cutoff_list[[nm]]$diagnostics)
}

selected_cutoffs_rs       <- rs_cutoff_res$cutoffs
selected_cutoffs_clin     <- clin_cutoff_res$cutoffs
selected_cutoffs_combined <- combined_cutoff_res$cutoffs

###############################################################################
# SAVE DEPLOYMENT OBJECT (for applying to independent data)
###############################################################################

# Everything here is the minimum needed to go from raw test data -> predictions.
# Step 1 (RS path):   gene_scaling -> gene_coefs -> rs_scaling -> fgr_RS -> cutoff
# Step 2 (Clin path): clinical_scaling + encoded_cols -> fgr_CLIN -> cutoff

deployment_object <- list(
  
  rs_params = list(
    required_genes = pFG_selected_genes,
    gene_coefs     = pFG_gene_coefs,
    gene_scaling   = pFG_gene_scaling,
    rs_scaling     = rs_scaling
  ),
  
  clinical_params = list(
    continuous_vars  = CLIN_CONT,
    categorical_vars = CLIN_CATEGORICAL,
    encoded_cols     = encoded_result$encoded_cols,
    clinical_scaling = clin_scaling
  ),
  
  rs_model = list(
    model      = fgr_RS,
    rs_cutoffs = selected_cutoffs_rs
  ),
  
  clin_model = list(
    model      = fgr_CLIN,
    rs_cutoffs = selected_cutoffs_clin
  ),
  
  combined_model = list(
    model      = fgr_COMBINED,
    rs_cutoffs = selected_cutoffs_combined
  )
)

save(deployment_object, file = file.path(current_output_dir, "deployment_object.RData"))

cat("\nSaved:\n")
cat("  - deployment_object.RData (minimal object for test set predictions)\n")

###############################################################################
# CLEANUP AND FINISH
###############################################################################
total_runtime <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))
cat(paste(rep("=", 80), collapse = ""), "\n")
cat(sprintf("PIPELINE COMPLETED\n"))
cat(sprintf("Finished:      %s\n", Sys.time()))
cat(sprintf("Total runtime: %.1f minutes\n", total_runtime))
cat(paste(rep("=", 80), collapse = ""), "\n")

# uncomment if logging enabled
#sink(type = "message")
#sink(type = "output")
#close(log_con)