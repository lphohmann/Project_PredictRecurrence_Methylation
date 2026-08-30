#!/usr/bin/env Rscript
################################################################################
# Fine-Gray Competing Risks Final model
# Author: Lennart Hohmann
################################################################################
# LIBRARIES
################################################################################
rm(list=ls())
setwd("~/PhD_Workspace/Project_PredictRecurrence_Methylation/")
source("./Src/common_utility_functions.R")
source("./Src/modelling_functions.R")

install_and_load("readr")
install_and_load("dplyr")
install_and_load("survival")
install_and_load("glmnet")
install_and_load("cmprsk")
install_and_load("caret")
install_and_load("data.table")
install_and_load("riskRegression")
install_and_load("prodlim")
install_and_load("devtools")
install_and_load("fastcmprsk")

################################################################################
# COMMAND LINE ARGUMENTS
################################################################################
args <- commandArgs(trailingOnly = TRUE)

COHORT_NAME <- "ERpHER2n" # 'TNBC', 'ERpHER2n', 'All'
if (length(args) == 1) COHORT_NAME <- args[1]

################################################################################
# INPUT / OUTPUT
################################################################################
SCRIPT_NAME <- "2_FinalModel_Fitting"

INFILE_METHYLATION <- "./Data/Molecular/train_methylation.csv"
INFILE_CLINICAL    <- "./Data/Clinical/train_clinical.csv"
TRAIN_CPGS         <- "./Data/Set_definitions/Feature_sets/cpg_ids_atac_overlap.txt"

COHORT_TRAIN_IDS <- list(
  TNBC     = "./Data/Set_definitions/Sample_sets/Train_subcohorts/TNBC_train_ids.csv",
  ERpHER2n = "./Data/Set_definitions/Sample_sets/Train_subcohorts/ERpHER2n_train_ids.csv",
  All      = "./Data/Set_definitions/Sample_sets/Train_subcohorts/All_train_ids.csv"
)

current_output_dir <- file.path("./Output", COHORT_NAME,SCRIPT_NAME)
dir.create(current_output_dir, recursive = TRUE, showWarnings = FALSE)

################################################################################
# LOGGING
################################################################################
LOGGING <- TRUE

if (LOGGING) {
  log_path <- file.path(current_output_dir,"run.log")
  log_con <- file(log_path, open = "wt")
  sink(log_con, type = "output", split = TRUE)
  sink(log_con, type = "message")
}

################################################################################
# PARAMETERS
################################################################################
# Cross-validation
N_INNER_FOLDS     <- 5
VARIANCE_QUANTILE <- 0.75
ALPHA_GRID        <- c(0.5)

# Cohort-specific
ADMIN_CENSORING_CUTOFF <- if (COHORT_NAME == "TNBC") 5.1 else NULL
EVAL_TIMES             <- if (COHORT_NAME == "TNBC") 1:5 else 1:8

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
cat(paste(rep("=", 80), collapse = ""), "\n\n")

################################################################################
# DATA LOADING AND PREPROCESSING
################################################################################

cat(sprintf("\n========== LOADING DATA ==========\n"))

# Load sample IDs and data
train_ids <- read_csv(
  COHORT_TRAIN_IDS[[COHORT_NAME]], 
  col_names = FALSE, 
  show_col_types = FALSE
)[[1]]

clinical_data <- load_clinical_data(train_ids, INFILE_CLINICAL)
beta_matrix <- load_methylation_data(train_ids,INFILE_METHYLATION)

################################################################################
# methylation matrix 
################################################################################

# Subset beta matrix to predefined CpGs first
if (!is.null(TRAIN_CPGS)) {
  cpg_ids <- trimws(readLines(TRAIN_CPGS))
  cpg_ids <- cpg_ids[cpg_ids != ""]
  beta_matrix <- subset_methylation(beta_matrix, cpg_ids)
}

# Convert only the retained CpGs to M-values
mvals <- beta_to_m(beta_matrix, beta_threshold = 0.001)

X <- mvals 

cat(sprintf(
  "CV feature matrix: %d samples × %d CpGs (methylation-only)\n",
  nrow(X),
  ncol(X)
))

################################################################################
# clinical matrix 
################################################################################

# Apply administrative censoring if needed
if (!is.null(ADMIN_CENSORING_CUTOFF)) {
  clinical_data <- apply_admin_censoring(
    clinical_data, "RFi_years", "RFi_event", ADMIN_CENSORING_CUTOFF)
  clinical_data <- apply_admin_censoring(
    clinical_data, "OS_years", "OS_event", ADMIN_CENSORING_CUTOFF)
}

clinical_data$LN <- gsub("N\\+", "Np", clinical_data$LN)
clin <- clinical_data[c(CLIN_CONT, CLIN_CATEGORICAL)]
clin <- clin[rownames(mvals), , drop = FALSE]

encoded_result <- onehot_encode_clinical(clin, CLIN_CATEGORICAL)

clinical_data <- define_competing_risk_outcome(clinical_data)

# Create survival objects for CoxNet
y_rfi <- Surv(clinical_data$RFi_years, clinical_data$RFi_event)
y_death_no_r <- Surv(clinical_data$DeathNoR_years, clinical_data$DeathNoR_event)

################################################################################
# TRAIN FINAL MODEL ON ALL DATA
################################################################################

cat(sprintf("Training data: n=%d (RFi=%d, Death=%d)\n",
            nrow(X), 
            sum(clinical_data$RFi_event), 
            sum(clinical_data$DeathNoR_event)))

# --------------------------------------------------------------------------
X_filtered <- prepare_filtered_features(
  X = X,
  vars_preserve = NULL,
  variance_quantile = VARIANCE_QUANTILE)
filtered_cpgs_finalmodel <- colnames(X_filtered)   # NEW
# --------------------------------------------------------------------------
# CoxNet for RFI
cat(sprintf("\n========== COXNET FOR RFI ==========\n"))
rfi_model <- tune_and_fit_coxnet(
  X_train = X_filtered,
  y_train = y_rfi,
  clinical_train = clinical_data,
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
X_pooled <- X[, features_pooled, drop = FALSE]

###############################################################################
# Fit Penalized Fine-Gray Model (MRS Construction)
###############################################################################

cat(sprintf("\n========== PENALIZED FINE-GRAY (MRS CONSTRUCTION) ==========\n"))

pFG_res <- fit_penalized_finegray_cv(
  X_input = X_pooled,
  clinical_input = clinical_data,
  eval_times = EVAL_TIMES,
  alpha_seq = 0,
  lambda_seq = NULL,
  cr_time = "time_to_CompRisk_event",
  cr_event = "CompRisk_event_coded",
  penalty = "RIDGE",
  n_inner_folds = N_INNER_FOLDS
)

# Extract CpGs and their coefficients
pFG_selected_cpgs <- pFG_res$results_table$feature[pFG_res$results_table$selected]
pFG_cpg_coefs <- setNames(
  pFG_res$results_table$pFG_coefficient[pFG_res$results_table$selected],
  pFG_selected_cpgs
)
# Extract scaling parameters (CpGs were scaled inside pFG model)
pFG_cpg_scaling <- list(
  center = setNames(
    pFG_res$results_table$scale_center[pFG_res$results_table$selected],
    pFG_selected_cpgs
  ),
  scale = setNames(
    pFG_res$results_table$scale_scale[pFG_res$results_table$selected],
    pFG_selected_cpgs
  )
)
cat(sprintf("BEST PENALIZED FG: Alpha=%.2f, Lambda=%.6f, CpGs=%d\n",
            pFG_res$best_alpha,
            pFG_res$best_lambda,
            length(pFG_selected_cpgs)))
cat("Selected CpGs:", paste(pFG_selected_cpgs, collapse=", "), "\n")

###############################################################################
# Calculate Methylation Risk Score (MRS)
###############################################################################
mrs_res <- calculate_methylation_risk_score(
  X_data = X_pooled,
  cpg_coefficients = pFG_cpg_coefs,
  scaling_params = pFG_cpg_scaling,
  verbose = TRUE
)
MRS <- mrs_res$mrs
# scale
mrs_scaled <- scale(MRS)
mrs_scaling <- list(
  center = attr(mrs_scaled, "scaled:center"),
  scale = attr(mrs_scaled, "scaled:scale")
)
MRS <- as.numeric(mrs_scaled)
cat("  MRS scaled to mean=0, sd=1\n")

###############################################################################
# Prepare Data for Final Unpenalized Fine-Gray Model
###############################################################################
cat(sprintf("\n--- Preparing Final Model Data ---\n"))
# Verify row alignment
if (!identical(rownames(clinical_data), rownames(X_pooled))) {
  stop("Row names don't match between clinical_train and X_pooled_train")
}
# Build training data
fgr_data <- data.frame(
  time_to_CompRisk_event = clinical_data$time_to_CompRisk_event,
  CompRisk_event_coded = clinical_data$CompRisk_event_coded,
  encoded_result$encoded_df[rownames(X_pooled), , drop = FALSE],
  MeRS = MRS,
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

fgr_MRS_data <- fgr_data[, c("time_to_CompRisk_event", "CompRisk_event_coded", "MeRS")]
fgr_CLIN_data <- fgr_data[, c("time_to_CompRisk_event", "CompRisk_event_coded", predictor_clin)]
fgr_COMBINED_data <- fgr_data[, c("time_to_CompRisk_event", "CompRisk_event_coded", predictor_clin, "MeRS")]

fgr_COMBINED <- fit_fine_gray_model(
  fgr_data = fgr_COMBINED_data,
  cr_time = "time_to_CompRisk_event",
  cr_event = "CompRisk_event_coded",
  cause = 1
)

fgr_COMBINED <- fgr_COMBINED$model

# mers
fgr_MRS <- fit_fine_gray_model(
  fgr_data = fgr_MRS_data,
  cr_time = "time_to_CompRisk_event",
  cr_event = "CompRisk_event_coded",
  cause = 1
)
fgr_MRS <- fgr_MRS$model

# only clin
fgr_CLIN <- fit_fine_gray_model(
  fgr_data = fgr_CLIN_data,
  cr_time = "time_to_CompRisk_event",
  cr_event = "CompRisk_event_coded",
  cause = 1
)

fgr_CLIN <- fgr_CLIN$model

###############################################################################
# CALCULATE RISK SCORE CUTOFF FOR DICHOTOMIZATION
###############################################################################
cat(sprintf("\n--- Timepoint Risk Score Cutoffs ---\n"))

fgr_data$RFi_event <- clinical_data$RFi_event[match(rownames(fgr_data), clinical_data$Sample)]
fgr_data$RFi_years <- clinical_data$RFi_years[match(rownames(fgr_data), clinical_data$Sample)]

mrs_cutoff_res      <- compute_risk_cutoffs(fgr_MRS,  fgr_MRS_data,  fgr_data, EVAL_TIMES,
                                            model_label = "MRS",      output_dir = current_output_dir)
clin_cutoff_res     <- compute_risk_cutoffs(fgr_CLIN, fgr_CLIN_data, fgr_data, EVAL_TIMES,
                                            model_label = "Clinical", output_dir = current_output_dir)
combined_cutoff_res <- compute_risk_cutoffs(fgr_COMBINED, fgr_COMBINED_data, fgr_data, EVAL_TIMES,
                                            model_label = "Combined", output_dir = current_output_dir)

# Log diagnostics
cutoff_list <- list(MRS = mrs_cutoff_res, Clinical = clin_cutoff_res, Combined = combined_cutoff_res)
for (i in seq_along(cutoff_list)) {
  res <- cutoff_list[i]
  print(names(res))
  print(res[[1]][[2]])
}

selected_cutoffs_mrs      <- mrs_cutoff_res$cutoffs
selected_cutoffs_clin     <- clin_cutoff_res$cutoffs
selected_cutoffs_combined <- combined_cutoff_res$cutoffs

all_cutoff_diagnostics <- rbind(
  mrs_cutoff_res$diagnostics,
  clin_cutoff_res$diagnostics,
  combined_cutoff_res$diagnostics
)
write.csv(all_cutoff_diagnostics,
          file.path(current_output_dir, "risk_cutoffs_all_models.csv"),
          row.names = FALSE)
cat("  Saved: risk_cutoffs_all_models.csv\n")

###############################################################################
# SAVE DEPLOYMENT OBJECT (for applying to independent data)
###############################################################################

# Everything here is the minimum needed to go from raw test data -> predictions.
# Step 1 (MRS path):  cpg_scaling -> cpg_coefs -> mrs_scaling -> fgr_MRS -> cutoff
# Step 2 (Clin path): clinical_scaling + encoded_cols -> fgr_CLIN -> cutoff

deployment_object <- list(
  
  mrs_params = list(
    required_cpgs = pFG_selected_cpgs,
    cpg_coefs     = pFG_cpg_coefs,
    cpg_scaling   = pFG_cpg_scaling,
    mrs_scaling   = mrs_scaling
  ),
  
  clinical_params = list(
    continuous_vars  = CLIN_CONT,
    categorical_vars = CLIN_CATEGORICAL,
    encoded_cols     = encoded_result$encoded_cols,
    factor_levels    = encoded_result$levels_used,   
    clinical_scaling = clin_scaling
  ),
  
  mrs_model = list(
    model      = fgr_MRS,
    rs_cutoffs = selected_cutoffs_mrs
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
save(filtered_cpgs_finalmodel,
     file = file.path(current_output_dir, "filtered_cpgs_finalmodel.RData"))

cat("\nSaved:\n")
cat("  - deployment_object.RData (minimal object for test set predictions)\n")
cat("  - filtered_cpgs_finalmodel.RData (post-variance-filter CpGs, final model)\n")

###############################################################################
# CLEANUP AND FINISH
###############################################################################
total_runtime <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))
cat(paste(rep("=", 80), collapse = ""), "\n")
cat(sprintf("PIPELINE COMPLETED\n"))
cat(sprintf("Finished:      %s\n", Sys.time()))
cat(sprintf("Total runtime: %.1f minutes\n", total_runtime))
cat(paste(rep("=", 80), collapse = ""), "\n")

if (LOGGING) {
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}
