#!/usr/bin/env Rscript
################################################################################
# Plotting results for the final model of a cohort
# Author: Lennart Hohmann
################################################################################
# LIBRARIES
################################################################################
rm(list=ls())
setwd("~/PhD_Workspace/Project_PredictRecurrence_Methylation/")
source("./Src/common_utility_functions.R")
source("./Src/plotting_functions.R")

install_and_load("readr")          # fast CSV reading
install_and_load("dplyr")          # data manipulation
install_and_load("data.table")     # fast data reading
install_and_load("devtools")
install_and_load("pheatmap")
install_and_load("AnnotationDbi")
install_and_load("org.Hs.eg.db")
install_and_load("clusterProfiler")
install_and_load("openxlsx")

################################################################################
# COMMAND LINE ARGUMENTS
################################################################################
args <- commandArgs(trailingOnly = TRUE)

COHORT_NAME <- "ERpHER2n" # 'TNBC', 'ERpHER2n', 'All'
if (length(args) == 1) COHORT_NAME <- args[1]

################################################################################
# INPUT / OUTPUT
################################################################################
SCRIPT_NAME <- "3_FinalModel_Plots"

INFILE_METHYLATION <- "./Data/Molecular/train_methylation.csv"
INFILE_CLINICAL    <- "./Data/Clinical/train_clinical.csv"
TRAIN_CPGS         <- "./Data/Set_definitions/Feature_sets/cpg_ids_atac_overlap.txt"
INFILE_DEPLOY  <- paste0("./Output/",COHORT_NAME,"/2_FinalModel_Fitting/deployment_object.RData")

COHORT_TRAIN_IDS <- list(
  TNBC     = "./Data/Set_definitions/Sample_sets/Train_subcohorts/TNBC_train_ids.csv",
  ERpHER2n = "./Data/Set_definitions/Sample_sets/Train_subcohorts/ERpHER2n_train_ids.csv",
  All      = "./Data/Set_definitions/Sample_sets/Train_subcohorts/All_train_ids.csv"
)

current_output_dir <- file.path("./Output", COHORT_NAME,SCRIPT_NAME)
dir.create(current_output_dir, recursive = TRUE, showWarnings = FALSE)

################################################################################
# PARAMETERS
################################################################################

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
# deployment object
################################################################################

cat(sprintf("\n========== LOADING DEPLOYMENT OBJECT ==========\n"))

deployment_object <- loadRData(INFILE_DEPLOY)

################################################################################
# DATA LOADING AND PREPROCESSING
################################################################################

cat(sprintf("\n========== LOADING DATA ==========\n"))

# Load sample IDs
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

cat(sprintf(
  "CV feature matrix: %d samples × %d CpGs (methylation-only)\n",
  nrow(mvals),
  ncol(mvals)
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

clinical_data <- define_competing_risk_outcome(clinical_data,
                                               rfi_event_col = "RFi_event",
                                               rfi_time_col  = "RFi_years",
                                               os_event_col  = "OS_event",
                                               os_time_col   = "OS_years")

################################################################################
# plot what?
################################################################################

# Methylation feature stability across cross-validation folds

# numers for each cohort: 

# overlap between cohorts:


################################################################################
# CLEANUP AND FINISH
################################################################################

total_runtime <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))
cat(paste(rep("=", 80), collapse = ""), "\n")
cat(sprintf("COMPLETED\n"))
cat(sprintf("Finished:      %s\n", Sys.time()))
cat(sprintf("Total runtime: %.1f minutes\n", total_runtime))
cat(paste(rep("=", 80), collapse = ""), "\n")

