#!/usr/bin/env Rscript
################################################################################
# Applying final model to independent test set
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
install_and_load("data.table")
install_and_load("riskRegression")

################################################################################
# COMMAND LINE ARGUMENTS
################################################################################
args <- commandArgs(trailingOnly = TRUE)

COHORT_NAME <- "ERpHER2n"
if (length(args) == 1) COHORT_NAME <- args[1]

################################################################################
# INPUT / OUTPUT
################################################################################
SCRIPT_NAME <- "4_FinalModel_Testset_Predictions_rel7" 

INFILE_METHYLATION <- "./Data/Molecular/test_methylation.csv" 
INFILE_CLINICAL    <- "./Data/Clinical/test_clinical_rel7.csv" 
INFILE_DEPLOY       <- paste0("./Output/", COHORT_NAME, "/2_FinalModel_Fitting/deployment_object.RData")

COHORT_TEST_IDS <- list(
  TNBC     = "./Data/Set_definitions/Sample_sets/Test_subcohorts/TNBC_test_ids.csv",
  ERpHER2n = "./Data/Set_definitions/Sample_sets/Test_subcohorts/ERpHER2n_test_ids.csv",
  All      = "./Data/Set_definitions/Sample_sets/Test_subcohorts/All_test_ids.csv"
)

current_output_dir <- file.path("./Output", COHORT_NAME, SCRIPT_NAME)
dir.create(current_output_dir, recursive = TRUE, showWarnings = FALSE)

################################################################################
# LOGGING
################################################################################
LOGGING <- FALSE

if (LOGGING) {
  log_path <- file.path(current_output_dir,"run.log")
  log_con <- file(log_path, open = "wt")
  sink(log_con, type = "output", split = TRUE)
  sink(log_con, type = "message")
}

################################################################################
# PARAMETERS
################################################################################
ADMIN_CENSORING_CUTOFF <- if (COHORT_NAME == "TNBC") 5.1 else NULL
EVAL_TIMES             <- if (COHORT_NAME == "TNBC") 1:5 else 1:8

CLIN_CONT        <- c("Age", "Size.mm")
CLIN_CATEGORICAL <- if (COHORT_NAME == "All") c("NHG", "LN", "ER", "PR", "HER2") else c("NHG", "LN")

start_time <- Sys.time()
cat(sprintf("Started: %s | Cohort: %s\n", start_time, COHORT_NAME))

################################################################################
# LOAD DEPLOYMENT OBJECT
################################################################################
deployment_object <- loadRData(INFILE_DEPLOY)

################################################################################
# LOAD DATA
################################################################################

#test_ids <- read_csv(COHORT_TEST_IDS[[COHORT_NAME]], col_names = FALSE, show_col_types = FALSE)[[1]]

test_ids <- loadRData("./Data/Clinical/test_ids_rel7.RData") # REMOVE REL7

clinical_full <- load_clinical_data(test_ids, INFILE_CLINICAL)
beta_matrix   <- load_methylation_data(test_ids, INFILE_METHYLATION)

################################################################################
# METHYLATION MATRIX
################################################################################
model_cpgs  <- deployment_object$mrs_params$required_cpgs
beta_matrix <- subset_methylation(beta_matrix, model_cpgs)
mvals       <- beta_to_m(beta_matrix, beta_threshold = 0.001)

cat(sprintf("Feature matrix: %d samples x %d CpGs\n", nrow(mvals), ncol(mvals)))

################################################################################
# CLINICAL DATA: outcomes + admin censoring (keep the FULL clinical object)
################################################################################
if (!is.null(ADMIN_CENSORING_CUTOFF)) {
  clinical_full <- apply_admin_censoring(clinical_full, "RFi_years", "RFi_event", ADMIN_CENSORING_CUTOFF)
  clinical_full <- apply_admin_censoring(clinical_full, "OS_years",  "OS_event",  ADMIN_CENSORING_CUTOFF)
}

clinical_full$LN <- gsub("N\\+", "Np", clinical_full$LN)
clinical_full <- define_competing_risk_outcome(clinical_full)   # match training script's call signature

# Align clinical rows to the methylation matrix's sample order - do this ONCE, explicitly
stopifnot(all(rownames(mvals) %in% rownames(clinical_full)))
clinical_full <- clinical_full[rownames(mvals), , drop = FALSE]

cat(sprintf("Aligned clinical + methylation: %d samples\n", nrow(clinical_full)))

################################################################################
# METHYLATION RISK SCORE (MRS) - using frozen training parameters
################################################################################
mrs_res <- calculate_methylation_risk_score(
  X_data           = mvals,
  cpg_coefficients = deployment_object$mrs_params$cpg_coefs,
  scaling_params   = deployment_object$mrs_params$cpg_scaling,
  verbose          = TRUE
)

MRS <- (mrs_res$mrs - deployment_object$mrs_params$mrs_scaling$center) /
  deployment_object$mrs_params$mrs_scaling$scale

cat(sprintf("MRS: mean=%.3f, sd=%.3f (training was mean=0, sd=1)\n", mean(MRS), sd(MRS)))

################################################################################
# CLINICAL PREDICTORS - frozen scaling + frozen factor levels
################################################################################
clin_predictors <- clinical_full[, c(CLIN_CONT, CLIN_CATEGORICAL), drop = FALSE]

# Continuous: frozen center/scale from training
clin_scaling <- deployment_object$clinical_params$clinical_scaling
clin_predictors[, CLIN_CONT] <- scale(
  clin_predictors[, CLIN_CONT, drop = FALSE],
  center = clin_scaling$center,
  scale  = clin_scaling$scale
)

# Check for categories unseen at training BEFORE forcing levels (would silently drop rows otherwise)
frozen_levels <- deployment_object$clinical_params$factor_levels
for (var in CLIN_CATEGORICAL) {
  unseen <- setdiff(unique(as.character(clin_predictors[[var]])), frozen_levels[[var]])
  if (length(unseen) > 0) {
    warning(sprintf(
      "%s: test set contains categories not seen in training (%s) - these samples will become NA and be DROPPED by model.matrix.",
      var, paste(unseen, collapse = ", ")
    ))
  }
}

# Categorical: force training-time levels/reference, using the updated function
encoded_result <- onehot_encode_clinical(
  clin_predictors, CLIN_CATEGORICAL,
  fixed_levels = frozen_levels
)

expected_cols <- deployment_object$clinical_params$encoded_cols
encoded_df    <- encoded_result$encoded_df

missing_cols <- setdiff(expected_cols, colnames(encoded_df))
if (length(missing_cols) > 0) {
  cat(sprintf("Filling %d dummy columns absent in test data with 0: %s\n",
              length(missing_cols), paste(missing_cols, collapse = ", ")))
  encoded_df[, missing_cols] <- 0L
}
encoded_df <- encoded_df[, expected_cols, drop = FALSE]

# model.matrix may have dropped rows with unseen-category NAs - realign everything to what's left
kept_samples <- rownames(encoded_df)
if (length(kept_samples) < nrow(clinical_full)) {
  cat(sprintf("NOTE: %d samples dropped due to unseen categorical values.\n",
              nrow(clinical_full) - length(kept_samples)))
}

clinical_full    <- clinical_full[kept_samples, , drop = FALSE]
clin_predictors  <- clin_predictors[kept_samples, , drop = FALSE]
MRS              <- MRS[match(kept_samples, rownames(mvals))]
names(MRS)       <- kept_samples

################################################################################
# BUILD MODEL INPUT DATA FRAME
################################################################################
fgr_data <- data.frame(
  time_to_CompRisk_event = clinical_full$time_to_CompRisk_event,
  CompRisk_event_coded   = clinical_full$CompRisk_event_coded,
  RFi_event              = clinical_full$RFi_event,
  RFi_years              = clinical_full$RFi_years,
  clin_predictors[, CLIN_CONT, drop = FALSE],
  encoded_df,
  MeRS = MRS,
  row.names = kept_samples
)

fgr_MRS_data      <- fgr_data[, c("time_to_CompRisk_event", "CompRisk_event_coded", "MeRS")]
fgr_CLIN_data     <- fgr_data[, c("time_to_CompRisk_event", "CompRisk_event_coded", CLIN_CONT, expected_cols)]
fgr_COMBINED_data <- fgr_data[, c("time_to_CompRisk_event", "CompRisk_event_coded", CLIN_CONT, expected_cols, "MeRS")]

################################################################################
# APPLY MODELS AND COMPUTE PREDICTIONS
################################################################################
mrs_cutoffs      <- deployment_object$mrs_model$rs_cutoffs
clin_cutoffs     <- deployment_object$clin_model$rs_cutoffs
combined_cutoffs <- deployment_object$combined_model$rs_cutoffs
library(riskRegression)
library(prodlim)
for (t in EVAL_TIMES) {
  key <- paste0(t, "_year")
  
  risk_mrs      <- as.numeric(predictRisk(deployment_object$mrs_model$model,      
                                          newdata = fgr_MRS_data,      
                                          times = t, cause = 1)[, 1])
  risk_clin     <- as.numeric(predictRisk(deployment_object$clin_model$model,     
                                          newdata = fgr_CLIN_data,     
                                          times = t, cause = 1)[, 1])
  risk_combined <- as.numeric(predictRisk(deployment_object$combined_model$model, 
                                          newdata = fgr_COMBINED_data, 
                                          times = t, cause = 1)[, 1])
  
  fgr_data[[paste0("risk_mrs_",      t, "y")]] <- risk_mrs
  fgr_data[[paste0("risk_clin_",     t, "y")]] <- risk_clin
  fgr_data[[paste0("risk_combined_", t, "y")]] <- risk_combined
  
  fgr_data[[paste0("group_mrs_",      t, "y")]] <- ifelse(risk_mrs      >= mrs_cutoffs[[key]],      "High risk", "Low risk")
  fgr_data[[paste0("group_clin_",     t, "y")]] <- ifelse(risk_clin     >= clin_cutoffs[[key]],     "High risk", "Low risk")
  fgr_data[[paste0("group_combined_", t, "y")]] <- ifelse(risk_combined >= combined_cutoffs[[key]], "High risk", "Low risk")
  
  cat(sprintf("Year %d | MRS %d/%d | Clin %d/%d | Combined %d/%d (High/Low)\n", t,
              sum(fgr_data[[paste0("group_mrs_", t, "y")]] == "High risk"), sum(fgr_data[[paste0("group_mrs_", t, "y")]] == "Low risk"),
              sum(fgr_data[[paste0("group_clin_", t, "y")]] == "High risk"), sum(fgr_data[[paste0("group_clin_", t, "y")]] == "Low risk"),
              sum(fgr_data[[paste0("group_combined_", t, "y")]] == "High risk"), sum(fgr_data[[paste0("group_combined_", t, "y")]] == "Low risk")))
}

################################################################################
# SAVE
################################################################################
# Only fgr_data is persisted -- clinical_full is cheap to reload directly from
# source (load_clinical_data()) whenever a downstream script needs columns
# that aren't duplicated into fgr_data (e.g. ROR_score/ROR_groups).
save(fgr_data, file = file.path(current_output_dir, "testset_predictions.RData"))
cat("Saved testset_predictions.RData (fgr_data only)\n")

total_runtime <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))
cat(sprintf("Completed in %.1f minutes\n", total_runtime))

if (LOGGING) {
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}
