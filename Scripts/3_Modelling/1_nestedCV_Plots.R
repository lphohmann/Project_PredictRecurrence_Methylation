#!/usr/bin/env Rscript
################################################################################
# Plotting results for a cohort
# Author: Lennart Hohmann
################################################################################
# LIBRARIES
################################################################################
rm(list=ls())
setwd("~/PhD_Workspace/Project_PredictRecurrence_Methylation/")

library(readr)          # fast CSV reading
library(dplyr)          # data manipulation
library(data.table)     # fast data reading
library(devtools)
library(pheatmap)
library(AnnotationDbi)
library(org.Hs.eg.db)
library(clusterProfiler)

#source("./Src/utils_remove.R")
source("./Src/common_utility_functions.R")
source("./Src/plotting_functions.R")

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
ADMIN_CENSORING_CUTOFF <- if (COHORT_NAME == "TNBC") 5.01 else NULL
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
stable_genes <- stability_metrics[stability_metrics$selection_freq >= 0.2,]$feature
length(stable_genes)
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
  beta_matrix <- subset_methylation(beta_matrix, TRAIN_CPGS)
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
    clinical_data, "RFi_years", "RFi_event", ADMIN_CENSORING_CUTOFF
  )
  clinical_data <- apply_admin_censoring(
    clinical_data, "OS_years", "OS_event", ADMIN_CENSORING_CUTOFF
  )
}

clinical_data$LN <- gsub("N\\+", "Np", clinical_data$LN)
clin <- clinical_data[c(CLIN_CONT, CLIN_CATEGORICAL)]
clin <- clin[rownames(mvals), , drop = FALSE]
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

################################################################################
# plot AUC (t) for the three models
################################################################################

p2 <- plot_time_dependent_auc(
  perf_results = outer_fold_results$aggregated_perf_results,
  cohort       = COHORT_NAME,
  x_max        = 8,
  legend             = "yes",
  plot_dir     = current_output_dir)



################################################################################
# perf table
################################################################################
install_and_load("openxlsx")

make_performance_table <- function(
    aggregated_perf,
    metrics,
    model_order = c("FGR_CLIN", "FGR_MRS", "FGR_COMBINED"),
    digits = 3,
    outfile = NULL
) {
  
  model_labels <- c(
    FGR_CLIN = "Clinical",
    FGR_MRS = "Methylation",
    FGR_COMBINED = "Combined"
  )
  
  format_metric <- function(summary_df, metric_name) {
    
    row <- summary_df[
      summary_df$metric == metric_name,
      ,
      drop = FALSE
    ]
    
    if (nrow(row) == 0 || is.na(row$mean[1])) {
      return("-")
    }
    
    sprintf(
      paste0("%.", digits, "f ± %.", digits, "f"),
      row$mean[1],
      row$se[1]
    )
  }
  
  table_rows <- lapply(model_order, function(model_name) {
    
    summary_df <- aggregated_perf[[model_name]]$summary
    
    metric_values <- setNames(
      lapply(metrics, function(metric_name) {
        format_metric(summary_df, metric_name)
      }),
      metrics
    )
    
    data.frame(
      Model = model_labels[[model_name]],
      metric_values,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
  })
  
  result <- do.call(rbind, table_rows)
  rownames(result) <- NULL
  
  if (!is.null(outfile)) {
    openxlsx::write.xlsx(
      result,
      file = outfile,
      sheetName = "Performance",
      rowNames = FALSE,
      overwrite = TRUE
    )
    
    cat("Performance table saved to:", outfile, "\n")
  }
  
  result
}

performance_table <- make_performance_table(
  aggregated_perf = aggregated_perf,
  metrics = ifc(
    "n_fg_features",
    "cindex",
    "scaled_ibs",
    "auc_5yr",
    "auc_10yr",
    "scaled_brier_5yr",
    "scaled_brier_10yr"
  ),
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
