#!/usr/bin/env Rscript
################################################################################
# Plotting results for a cohort after nested CV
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

COHORT_NAME <- "TNBC" # 'TNBC', 'ERpHER2n', 'All'
if (length(args) == 1) COHORT_NAME <- args[1]

################################################################################
# INPUT / OUTPUT
################################################################################
SCRIPT_NAME <- "1_nestedCV_Plots"

INFILE_METHYLATION <- "./Data/Molecular/train_methylation.csv"
INFILE_CLINICAL    <- "./Data/Clinical/train_clinical.csv"
TRAIN_CPGS         <- "./Data/Set_definitions/Feature_sets/cpg_ids_atac_overlap.txt"
INFILE_CV_RESULTS  <- paste0("./Output/",COHORT_NAME,"/0_nestedCV/outer_fold_results.RData")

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
# CV and final results
################################################################################

outer_fold_results <- loadRData(INFILE_CV_RESULTS)

# stable features from nCV
stability_metrics <- outer_fold_results$stability_results$stability_metrics
stable_features <- stability_metrics[stability_metrics$selection_freq >= 0.2,]$feature
length(stable_features)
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
# plot nCV selection stability heatmap
################################################################################

p1 <- plot_coxnet_stability_heatmap(
  outer_fold_results = outer_fold_results$outer_fold_results,
  feature_field = "input_cpgs",
  feature_label = "CpG",
  min_freq = if (COHORT_NAME == "TNBC") 0.2 else 0.4,
  cohort = COHORT_NAME,
  legend = TRUE,
  plot_dir = current_output_dir
)

# Methylation feature stability across cross-validation folds

# overlap between cohorts:
CV_RESULT_FILES <- c(
  TNBC     = "./Output/TNBC/0_nestedCV/outer_fold_results.RData",
  ERpHER2n = "./Output/ERpHER2n/0_nestedCV/outer_fold_results.RData",
  All      = "./Output/All/0_nestedCV/outer_fold_results.RData"
)

get_stable_cpgs <- function(result_file, min_freq) {
  
  result_object <- loadRData(result_file)
  stability_df  <- result_object$stability_results$stability_metrics
  
  required_cols <- c("feature", "selection_freq")
  missing_cols  <- setdiff(required_cols, colnames(stability_df))
  
  if (length(missing_cols) > 0) {
    stop(
      "Missing columns in stability table from ",
      result_file,
      ": ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  stability_df |>
    dplyr::filter(selection_freq >= min_freq) |>
    dplyr::arrange(dplyr::desc(selection_freq)) |>
    dplyr::pull(feature) |>
    unique()
}

stable_cpg_sets_02 <- lapply(
  CV_RESULT_FILES,
  get_stable_cpgs,
  min_freq = 0.20
)
lapply(
  stable_cpg_sets_02,
  length
)
#$TNBC [1] 10
#$ERpHER2n [1] 224
#$All [1] 263

stable_cpg_sets_04 <- lapply(
  CV_RESULT_FILES,
  get_stable_cpgs,
  min_freq = 0.40
)

lapply(
  stable_cpg_sets_04,
  length
)
#$TNBC [1] 0
#$ERpHER2n [1] 58
#$All [1] 71

length(intersect(stable_cpg_sets_04$All, stable_cpg_sets_04$ERpHER2n)) #17

# for manuscript check overlap erpher2n
#INFILE_DEPLOY  <- paste0("./Output/ERpHER2n/2_FinalModel_Fitting/deployment_object.RData")
#deployment_object <- loadRData(INFILE_DEPLOY)
#length(deployment_object$mrs_params$required_cpgs) 150
#length(intersect(deployment_object$mrs_params$required_cpgs,stable_cpg_sets_04$ERpHER2n)) #50
#length(intersect(deployment_object$mrs_params$required_cpgs,stable_cpg_sets_02$ERpHER2n)) #103


################################################################################
# plot AUC (t) for the three models
################################################################################

AUC_YLIMS   <- c(0, 1.1)

p2 <- plot_time_dependent_auc(
  perf_results = outer_fold_results$aggregated_perf_results,
  cohort       = COHORT_NAME,
  x_max        = 8,
  y_limits     = AUC_YLIMS,
  legend       = "yes",
  plot_dir     = current_output_dir
)

################################################################################
# plot Brier (t) for the three models
################################################################################

BRIER_YLIMS <- c(-0.4, 0.4) #all

p3 <- plot_time_dependent_brier(
  perf_results = outer_fold_results$aggregated_perf_results,
  cohort       = COHORT_NAME,
  x_max        = 8,
  y_limits     = BRIER_YLIMS,
  legend       = "yes",
  plot_dir     = current_output_dir
)

################################################################################
# perf table
################################################################################

performance_table <- make_performance_table(
  aggregated_perf = outer_fold_results$aggregated_perf_results,
  metrics = if(COHORT_NAME == "TNBC") { 
    c(
    "n_fg_features",
    "cindex",
    "scaled_ibs",
    "auc_5yr",
    "scaled_brier_5yr"
    )
    } else {
    c(
    "n_fg_features",
    "cindex",
    "scaled_ibs",
    "auc_5yr",
    "auc_8yr",
    "scaled_brier_5yr",
    "scaled_brier_8yr"
    )
  },
  outfile = file.path(
    current_output_dir,
    "model_performance_summary.xlsx"
  )
)

print(performance_table, row.names = FALSE)

################################################################################
# CLEANUP AND FINISH
################################################################################

total_runtime <- as.numeric(difftime(Sys.time(), start_time, units = "mins"))
cat(paste(rep("=", 80), collapse = ""), "\n")
cat(sprintf("COMPLETED\n"))
cat(sprintf("Finished:      %s\n", Sys.time()))
cat(sprintf("Total runtime: %.1f minutes\n", total_runtime))
cat(paste(rep("=", 80), collapse = ""), "\n")

