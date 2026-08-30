#!/usr/bin/env Rscript
################################################################################
# Fine-Gray Model Test Set — Full Analysis
# Author: Lennart Hohmann
#
# Table of contents
#   1.  Test-set performance table
#   2.  Nested CV vs. test-set comparison
#   3.  AUC(t) over time
#   4.  Calibration curves (5y / 8y)
#   5.  CIF by risk group (grid: horizons x models)
#   6.  Sample risk classification overview ("waterfall")
#   7.  Gray's test p-values for risk-group separation
#   8.  Added value vs. Clinical (agreement, CIF, KM by combined groups)
#   9.  Added value vs. ROR (agreement, CIF, KM, multivariable Cox forest plots)
#   10. Correlation of predicted risks across models
#   11. Coefficient plot — combined model (MeRS dominance)
#   12. KM plots by treatment group (vs. Clinical, vs. ROR)
#   13. MeRS x Treatment interaction test
#   14. Forest plot — MeRS + Treatment + Clinical
#   15. MeRS vs. clinical variables — correlation / association
################################################################################
rm(list = ls())
setwd("~/PhD_Workspace/Project_PredictRecurrence_Methylation/")
source("./Src/common_utility_functions.R")
source("./Src/modelling_functions.R")
source("./Src/plotting_functions.R")

install_and_load("readr")
install_and_load("ggplot2")
install_and_load("riskRegression")
install_and_load("pec")
install_and_load("cmprsk")
install_and_load("prodlim")
install_and_load("survival")
install_and_load("survminer")
install_and_load("dplyr")
install_and_load("openxlsx")
install_and_load("patchwork")   # used by sections 10 and 15 (was loaded ad hoc mid-script)

################################################################################
# COMMAND LINE ARGUMENTS
################################################################################
args <- commandArgs(trailingOnly = TRUE)
COHORT_NAME <- "ERpHER2n"
if (length(args) == 1) COHORT_NAME <- args[1]

################################################################################
# INPUT / OUTPUT
################################################################################
SCRIPT_NAME <- "5_FinalModel_Testset_Plots"

INFILE_PREDICTIONS <- paste0("./Output/", COHORT_NAME, "/4_FinalModel_Testset_Predictions/testset_predictions.RData")
INFILE_DEPLOY       <- paste0("./Output/", COHORT_NAME, "/2_FinalModel_Fitting/deployment_object.RData")
INFILE_CV_RESULTS   <- paste0("./Output/", COHORT_NAME, "/0_nestedCV/outer_fold_results.RData")
INFILE_CLINICAL     <- "./Data/Clinical/test_clinical.csv"

COHORT_TEST_IDS <- list(
  TNBC     = "./Data/Set_definitions/Sample_sets/Test_subcohorts/TNBC_test_ids.csv",
  ERpHER2n = "./Data/Set_definitions/Sample_sets/Test_subcohorts/ERpHER2n_test_ids.csv",
  All      = "./Data/Set_definitions/Sample_sets/Test_subcohorts/All_test_ids.csv"
)

current_output_dir <- file.path("./Output", COHORT_NAME, SCRIPT_NAME)
dir.create(current_output_dir, recursive = TRUE, showWarnings = FALSE)

EVAL_TIMES <- if (COHORT_NAME == "TNBC") 1:5 else 1:8
# Risk-group horizons used throughout (CIF/KM/agreement/calibration/classification)
RISK_GROUP_HORIZONS <- if (COHORT_NAME == "TNBC") 5 else c(5, max(EVAL_TIMES))

# NOTE: HORIZON_5 / HORIZON_8 are derived once here (previously they were defined
# partway through the script, which meant an earlier block referenced them before
# they existed). Every section below now uses these two consistently.
HORIZON_5 <- RISK_GROUP_HORIZONS[1]                                               # always 5
HORIZON_8 <- if (length(RISK_GROUP_HORIZONS) > 1) RISK_GROUP_HORIZONS[2] else NA  # NA for TNBC (5y only)

CLIN_CONT <- c("Age", "Size.mm")

# Metrics shown in the main-text performance table -- kept identical across
# steps 1 and 2 so the CV-vs-test comparison matches what the reader sees in Table 2
TABLE_METRICS <- c(
  "cindex",
  "scaled_ibs",
  paste0("auc_", RISK_GROUP_HORIZONS, "yr"),
  paste0("scaled_brier_", RISK_GROUP_HORIZONS, "yr")
)

cat(sprintf("Started | Cohort: %s\n", COHORT_NAME))

################################################################################
# LOAD DATA
################################################################################
load(INFILE_PREDICTIONS)          # -> fgr_data
deployment_object  <- loadRData(INFILE_DEPLOY)
nCV_results        <- loadRData(INFILE_CV_RESULTS)

models <- list(
  FGR_MRS      = deployment_object$mrs_model$model,
  FGR_CLIN     = deployment_object$clin_model$model,
  FGR_COMBINED = deployment_object$combined_model$model
)
# key -> label lookup used by functions that read group_<key>_<t>y columns
# (CIF grid, sample classification) rather than calling the model objects directly
model_labels3 <- c(clin = "Clinical", mrs = "MRS", combined = "Combined")

# Human-readable labels for functions (e.g. calibration, correlation) that call
# Score()/plotting directly on the fitted model objects rather than on group_* columns
models_labeled <- list(
  Clinical = models$FGR_CLIN,
  MRS      = models$FGR_MRS,
  Combined = models$FGR_COMBINED
)

################################################################################
# 1. TEST-SET PERFORMANCE TABLE
################################################################################
cat("\n========== 1. TEST-SET PERFORMANCE TABLE ==========\n")

perf <- compute_testset_performance(models = models, data = fgr_data, eval_times = EVAL_TIMES, n_bootstrap = 200)

performance_table <- make_performance_table(
  aggregated_perf = perf$per_model,
  metrics  = TABLE_METRICS,
  outfile  = file.path(current_output_dir, "testset_performance_summary.xlsx")
)
print(performance_table, row.names = FALSE)

################################################################################
# 1b. COMPLETE PERFORMANCE TABLE (raw + scaled metrics, for reviewers)
################################################################################
cat("\n========== 1b. COMPLETE PERFORMANCE TABLE ==========\n")

# Separate from TABLE_METRICS on purpose -- this is an additional, standalone
# output and must not change what feeds the CV-vs-test comparison in section 2
COMPLETE_METRICS <- c(
  "cindex",
  "mean_auc",
  "final_ibs",
  "scaled_ibs",
  paste0("auc_", RISK_GROUP_HORIZONS, "yr"),
  paste0("brier_", RISK_GROUP_HORIZONS, "yr"),
  paste0("scaled_brier_", RISK_GROUP_HORIZONS, "yr")
)

complete_performance_table <- make_performance_table(
  aggregated_perf = perf$per_model,
  metrics  = COMPLETE_METRICS,
  outfile  = file.path(current_output_dir, "testset_performance_complete.xlsx")
)
print(complete_performance_table, row.names = FALSE)

################################################################################
# 2. NESTED CV vs TEST-SET COMPARISON (same metrics as Table above)
################################################################################
cat("\n========== 2. NESTED CV vs TEST SET COMPARISON ==========\n")

comparison_table <- compare_cv_vs_testset(
  cv_aggregated_perf = nCV_results$aggregated_perf_results,
  testset_perf       = perf$per_model,
  models   = c("FGR_CLIN", "FGR_MRS", "FGR_COMBINED"),
  metrics  = TABLE_METRICS,
  plot_dir = current_output_dir
)
write.csv(comparison_table, file.path(current_output_dir, "cv_vs_test_comparison.csv"), row.names = FALSE)

################################################################################
# 3. AUC(t) OVER TIME
################################################################################
cat("\n========== 3. AUC(t) OVER TIME ==========\n")

plot_time_dependent_auc(perf$per_model, cohort = COHORT_NAME, x_max = max(EVAL_TIMES),
                        legend = "yes", plot_dir = current_output_dir)

################################################################################
# 4. CALIBRATION CURVES AT 5Y AND 8Y
################################################################################
cat("\n========== 4. CALIBRATION CURVES ==========\n")

for (t in RISK_GROUP_HORIZONS) {
  plot_calibration_stratos(
    fgr_data, models = models_labeled, horizon = t,
    cohort = COHORT_NAME, plot_dir = current_output_dir
  )
}

################################################################################
# 5. CIF BY RISK GROUP (grid: rows = horizons, cols = models)
################################################################################
cat("\n========== 5. CIF BY RISK GROUP ==========\n")

plot_cif_grid_with_risktable(
  fgr_data, models = model_labels3, horizons = RISK_GROUP_HORIZONS,
  plot_dir = current_output_dir, y_max = 0.5
)

################################################################################
# 6. SAMPLE RISK CLASSIFICATION OVERVIEW ("waterfall") AT 5Y AND 8Y
################################################################################
cat("\n========== 6. SAMPLE RISK CLASSIFICATION OVERVIEW ==========\n")

for (t in RISK_GROUP_HORIZONS) {
  plot_sample_classification(
    fgr_data, models = models, horizon = t,
    cohort = COHORT_NAME, plot_dir = current_output_dir
  )
}

################################################################################
# 7. GRAY'S TEST P-VALUES FOR RISK-GROUP SEPARATION
################################################################################
cat("\n========== 7. GRAY'S TEST P-VALUES BY RISK GROUP ==========\n")

# Gray's test p-values for each model's own risk-group separation, at every horizon --
# these are the CIF-by-risk-group p-values shown in the Figure 3A-style titles,
# reported here per model so they can go straight into the results text
gray_pvals_by_horizon <- lapply(RISK_GROUP_HORIZONS, function(t) {
  get_gray_pvalues_all(
    fgr_data,
    group_cols = c(
      Clinical = paste0("group_clin_", t, "y"),
      MeRS     = paste0("group_mrs_", t, "y"),
      Combined = paste0("group_combined_", t, "y")
    ),
    time_col  = "RFi_years",
    event_col = "RFi_event"
  )
})
names(gray_pvals_by_horizon) <- paste0(RISK_GROUP_HORIZONS, "y")
print(gray_pvals_by_horizon)

################################################################################
# 8. ADDED VALUE vs CLINICAL
################################################################################
cat("\n========== 8. ADDED VALUE vs CLINICAL ==========\n")

## ============================================================================
## 8.0  Shared preprocessing: attach ROR_score/ROR_groups and build cox_data.
##      Needed by 8d below AND all of section 9 -- built once here so both
##      reuse identical covariates (only the outcome/ROR-term differs).
## ============================================================================
test_ids      <- read_csv(COHORT_TEST_IDS[[COHORT_NAME]], col_names = FALSE, show_col_types = FALSE)[[1]]
clinical_full <- load_clinical_data(test_ids, INFILE_CLINICAL)

HAVE_ROR <- ("ROR_score" %in% colnames(clinical_full)) &&
  all(rownames(fgr_data) %in% rownames(clinical_full))

if (!HAVE_ROR) {
  cat("  'ROR_score'/'ROR_groups' not found or sample IDs don't match -- skipping 8d and section 9.\n")
} else {
  ror_data <- clinical_full[rownames(fgr_data), c("ROR_score", "ROR_groups"), drop = FALSE]
  keep <- !is.na(ror_data$ROR_groups)
  if (sum(!keep) > 0) {
    cat(sprintf("  Note: %d samples with missing ROR_groups excluded from ROR comparisons.\n", sum(!keep)))
  }
  ror_data <- ror_data[keep, , drop = FALSE]
  ror_data$ROR_groups <- factor(ror_data$ROR_groups, levels = c("High risk", "Low risk"))
  
  fgr_data_ror <- fgr_data[rownames(ror_data), , drop = FALSE]
  fgr_data_ror$ROR_score  <- ror_data$ROR_score
  fgr_data_ror$ROR_groups <- ror_data$ROR_groups
  
  # ---------------------------------------------------------------------------
  # Toggle: standardize continuous predictors (MeRS, ROR_score, CLIN_CONT) to
  # z-scores before ANY multivariable model (Cox or Fine-Gray) is fit, so every
  # forest-plot row reads as "HR/sHR per 1 SD" -- comparable across predictors
  # AND across the two model types. Set to FALSE to keep native units.
  # ---------------------------------------------------------------------------
  SCALE_CONTINUOUS_FOR_FOREST <- TRUE
  
  CLIN_CATEGORICAL <- if (COHORT_NAME == "All") c("NHG", "LN", "ER", "PR", "HER2") else c("NHG", "LN")
  clinical_full$LN <- gsub("N\\+", "Np", clinical_full$LN)  # match label convention used elsewhere
  clinical_vars <- c(CLIN_CONT, CLIN_CATEGORICAL)
  
  # Raw clinical variables from clinical_full -- not fgr_data's scaled/one-hot
  # columns built for the deployed Fine-Gray prediction models.
  cox_data <- fgr_data_ror
  cox_data[, clinical_vars] <- clinical_full[rownames(cox_data), clinical_vars]
  
  if (SCALE_CONTINUOUS_FOR_FOREST) {
    vars_to_scale <- c("MeRS", "ROR_score", CLIN_CONT)
    scale_params <- setNames(lapply(vars_to_scale, function(v) {
      c(mean = mean(cox_data[[v]], na.rm = TRUE), sd = sd(cox_data[[v]], na.rm = TRUE))
    }), vars_to_scale)
    cox_data[, vars_to_scale] <- lapply(vars_to_scale, function(v) as.numeric(scale(cox_data[[v]])))
    
    cat("  Standardized for comparability (z-scored within this cohort):\n")
    for (v in vars_to_scale) {
      cat(sprintf("    %-10s mean = %.3f, sd = %.3f\n", v, scale_params[[v]]["mean"], scale_params[[v]]["sd"]))
    }
  }
  
  # Explicit factor coercion -- without this, a numeric-coded categorical
  # (e.g. grade stored as 1/2/3) is silently fit as a single continuous term
  # by BOTH coxph() and FGR() instead of one dummy row per level.
  cox_data$NHG        <- factor(cox_data$NHG)
  cox_data$LN         <- factor(cox_data$LN)
  cox_data$ROR_groups <- relevel(factor(cox_data$ROR_groups), ref = "Low risk")
  if (COHORT_NAME == "All") {
    cox_data$ER   <- factor(cox_data$ER)
    cox_data$PR   <- factor(cox_data$PR)
    cox_data$HER2 <- factor(cox_data$HER2)
  }
  
  # ROR variants looped over by 9c below
  ror_variants <- list(
    score = list(col = "ROR_score",  label = "ROR",       suffix = "_ror"),
    group = list(col = "ROR_groups", label = "ROR group", suffix = "_rorgroup")
  )
  FOREST_SUFFIX <- ""  # if (SCALE_CONTINUOUS_FOR_FOREST) "_scaled" else "_raw"
}

## ============================================================================
## 8a. Agreement: confusion matrices, MRS vs Clinical
## ============================================================================
pdf(file.path(current_output_dir, "confusion_matrices_vs_clinical.pdf"), width = 10, height = 5)
par(mfrow = c(1, length(RISK_GROUP_HORIZONS)))

plot_risk_agreement(
  group_a = fgr_data[[paste0("group_mrs_", HORIZON_5, "y")]],
  group_b = fgr_data[[paste0("group_clin_", HORIZON_5, "y")]],
  label_a = "MRS", label_b = "Clinical",
  title_suffix = paste0("MRS vs Clinical | Year ", HORIZON_5)
)
if (!is.na(HORIZON_8)) {
  plot_risk_agreement(
    group_a = fgr_data[[paste0("group_mrs_", HORIZON_8, "y")]],
    group_b = fgr_data[[paste0("group_clin_", HORIZON_8, "y")]],
    label_a = "MRS", label_b = "Clinical",
    title_suffix = paste0("MRS vs Clinical | Year ", HORIZON_8)
  )
}
dev.off()

## ============================================================================
## 8b. CIF by combined Clinical x MRS groups
## ============================================================================
pdf(file.path(current_output_dir, "cif_vs_clinical_riskgroups_rfi.pdf"), width = 8, height = 7, onefile = TRUE)

plot_cif_combined_groups(
  fgr_data, y_max = 0.5, x_max = 5,
  group_col_a = paste0("group_clin_", HORIZON_5, "y"), group_col_b = paste0("group_mrs_", HORIZON_5, "y"),
  label_a = "Clinical", label_b = "MRS",
  time_col = "RFi_years", event_col = "RFi_event",
  outcome_label = "Recurrence-free interval", title_prefix = paste0(COHORT_NAME, " | Year ", HORIZON_5)
)
if (!is.na(HORIZON_8)) {
  plot_cif_combined_groups(
    fgr_data, y_max = 0.5, x_max = 8,
    group_col_a = paste0("group_clin_", HORIZON_8, "y"), group_col_b = paste0("group_mrs_", HORIZON_8, "y"),
    label_a = "Clinical", label_b = "MRS",
    time_col = "RFi_years", event_col = "RFi_event",
    outcome_label = "Recurrence-free interval", title_prefix = paste0(COHORT_NAME, " | Year ", HORIZON_8)
  )
}
dev.off()

## ============================================================================
## 8c. KM by combined Clinical x MRS groups
## ============================================================================
pdf(file.path(current_output_dir, "km_vs_clinical_riskgroups_rfi.pdf"), width = 8, height = 7, onefile = TRUE)

p5 <- plot_km_combined_groups(
  fgr_data,
  group_col_a = paste0("group_clin_", HORIZON_5, "y"), group_col_b = paste0("group_mrs_", HORIZON_5, "y"),
  label_a = "Clinical", label_b = "MRS",
  outcome_time_col = "RFi_years", outcome_event_col = "RFi_event",
  outcome_label = "Recurrence-free interval", title_prefix = paste0(COHORT_NAME, " | Year ", HORIZON_5)
)
print(p5)
if (!is.na(HORIZON_8)) {
  p8 <- plot_km_combined_groups(
    fgr_data,
    group_col_a = paste0("group_clin_", HORIZON_8, "y"), group_col_b = paste0("group_mrs_", HORIZON_8, "y"),
    label_a = "Clinical", label_b = "MRS",
    outcome_time_col = "RFi_years", outcome_event_col = "RFi_event",
    outcome_label = "Recurrence-free interval", title_prefix = paste0(COHORT_NAME, " | Year ", HORIZON_8)
  )
  print(p8)
}
dev.off()

## ============================================================================
## 8d. Multivariable Cox + Fine-Gray forest plots -- Clinical-only specs
##     ("Clinical only", "MeRS + Clinical") -> one Cox PDF, one FG PDF.
##     Needs cox_data from 8.0, so skipped if ROR data wasn't available.
## ============================================================================
if (HAVE_ROR) {
  
  cox_models_clin <- compute_mvcox_models(
    data = cox_data, mrs_col = "MeRS", ror_col = "ROR_score",
    clinical_vars = clinical_vars, time_col = "RFi_years", event_col = "RFi_event"
  )
  cox_forest_clinical <- list(
    "Clinical only"   = plot_forest_ggforest(cox_models_clin[["Clinical only"]], data = cox_data,
                                             cohort = COHORT_NAME, title = "Clinical only"),
    "MeRS + Clinical" = plot_forest_ggforest(cox_models_clin[["MeRS + Clinical"]], data = cox_data,
                                             cohort = COHORT_NAME, title = "MeRS + Clinical")
  )
  pdf(file.path(current_output_dir, paste0("forest_cox_clinical", FOREST_SUFFIX, ".pdf")),
      width = 8, height = 6, onefile = TRUE)
  for (p in cox_forest_clinical) print(p)
  dev.off()
  cat(sprintf("  Saved: forest_cox_clinical%s.pdf (%d pages)\n", FOREST_SUFFIX, length(cox_forest_clinical)))
  
  fg_models_clin <- compute_mvfg_models(
    data = cox_data, mrs_col = "MeRS", ror_col = "ROR_score",
    clinical_vars = clinical_vars, time_col = "time_to_CompRisk_event",
    event_col = "CompRisk_event_coded", cause = 1
  )
  fg_forest_clinical <- list(
    "Clinical only"   = plot_forest_finegray(fg_models_clin[["Clinical only"]], cohort = COHORT_NAME, title = "Clinical only"),
    "MeRS + Clinical" = plot_forest_finegray(fg_models_clin[["MeRS + Clinical"]], cohort = COHORT_NAME, title = "MeRS + Clinical")
  )
  pdf(file.path(current_output_dir, paste0("forest_fg_clinical", FOREST_SUFFIX, ".pdf")),
      width = 8, height = 6, onefile = TRUE)
  for (p in fg_forest_clinical) print(p)
  dev.off()
  cat(sprintf("  Saved: forest_fg_clinical%s.pdf (%d pages)\n", FOREST_SUFFIX, length(fg_forest_clinical)))
}


################################################################################
# 9. ADDED VALUE vs ROR
################################################################################
cat("\n========== 9. ADDED VALUE vs ROR ==========\n")

if (!HAVE_ROR) {
  cat("  Skipping section 9 -- ROR data unavailable (see 8.0).\n")
} else {
  
  ## ==========================================================================
  ## 9a. Agreement: confusion matrices, MRS vs ROR and Clinical vs ROR
  ## ==========================================================================
  pdf(file.path(current_output_dir, "confusion_matrices_vs_ror.pdf"), width = 10, height = 5)
  par(mfrow = c(1, 2))
  
  plot_risk_agreement(
    group_a = fgr_data_ror[[paste0("group_mrs_", HORIZON_5, "y")]], group_b = fgr_data_ror$ROR_groups,
    label_a = "MRS", label_b = "ROR", title_suffix = paste0("MRS vs ROR | Year ", HORIZON_5)
  )
  plot_risk_agreement(
    group_a = fgr_data_ror[[paste0("group_clin_", HORIZON_5, "y")]], group_b = fgr_data_ror$ROR_groups,
    label_a = "Clinical", label_b = "ROR", title_suffix = paste0("Clinical vs ROR | Year ", HORIZON_5)
  )
  if (!is.na(HORIZON_8)) {
    plot_risk_agreement(
      group_a = fgr_data_ror[[paste0("group_mrs_", HORIZON_8, "y")]], group_b = fgr_data_ror$ROR_groups,
      label_a = "MRS", label_b = "ROR", title_suffix = paste0("MRS vs ROR | Year ", HORIZON_8)
    )
    plot_risk_agreement(
      group_a = fgr_data_ror[[paste0("group_clin_", HORIZON_8, "y")]], group_b = fgr_data_ror$ROR_groups,
      label_a = "Clinical", label_b = "ROR", title_suffix = paste0("Clinical vs ROR | Year ", HORIZON_8)
    )
  }
  dev.off()
  
  ## ==========================================================================
  ## 9b. CIF by combined ROR x MRS groups
  ## ==========================================================================
  pdf(file.path(current_output_dir, "cif_vs_ror_riskgroups_rfi.pdf"), width = 8, height = 7, onefile = TRUE)
  
  plot_cif_combined_groups(
    fgr_data_ror, y_max = 0.5, x_max = 5,
    group_col_a = "ROR_groups", group_col_b = paste0("group_mrs_", HORIZON_5, "y"),
    label_a = "ROR", label_b = "MRS",
    time_col = "RFi_years", event_col = "RFi_event",
    outcome_label = "Recurrence-free interval", title_prefix = paste0(COHORT_NAME, " | Year ", HORIZON_5)
  )
  if (!is.na(HORIZON_8)) {
    plot_cif_combined_groups(
      fgr_data_ror, y_max = 0.5, x_max = 8,
      group_col_a = "ROR_groups", group_col_b = paste0("group_mrs_", HORIZON_8, "y"),
      label_a = "ROR", label_b = "MRS",
      time_col = "RFi_years", event_col = "RFi_event",
      outcome_label = "Recurrence-free interval", title_prefix = paste0(COHORT_NAME, " | Year ", HORIZON_8)
    )
  }
  dev.off()
  
  ## ==========================================================================
  ## 9c. Multivariable Cox + Fine-Gray forest plots -- ROR specs
  ##     ("MeRS + ROR", "MeRS + ROR + Clinical", for both the continuous
  ##     ROR_score and dichotomized ROR_groups variants) -> one Cox PDF,
  ##     one FG PDF, 4 pages each (2 ROR variants x 2 specs).
  ## ==========================================================================
  cox_forest_ror <- list()
  fg_forest_ror  <- list()
  
  for (v in ror_variants) {
    
    cox_models_ror <- compute_mvcox_models(
      data = cox_data, mrs_col = "MeRS", ror_col = v$col,
      clinical_vars = clinical_vars, time_col = "RFi_years", event_col = "RFi_event"
    )
    cox_forest_ror[[paste0("MeRS + ", v$label)]] <- plot_forest_ggforest(
      cox_models_ror[["MeRS + ROR"]], data = cox_data,
      cohort = COHORT_NAME, title = paste0("MeRS + ", v$label)
    )
    cox_forest_ror[[paste0("MeRS + ", v$label, " + Clinical")]] <- plot_forest_ggforest(
      cox_models_ror[["MeRS + ROR + Clinical"]], data = cox_data,
      cohort = COHORT_NAME, title = paste0("MeRS + ", v$label, " + Clinical")
    )
    
    fg_models_ror <- compute_mvfg_models(
      data = cox_data, mrs_col = "MeRS", ror_col = v$col,
      clinical_vars = clinical_vars, time_col = "time_to_CompRisk_event",
      event_col = "CompRisk_event_coded", cause = 1
    )
    fg_forest_ror[[paste0("MeRS + ", v$label)]] <- plot_forest_finegray(
      fg_models_ror[["MeRS + ROR"]], cohort = COHORT_NAME, title = paste0("MeRS + ", v$label)
    )
    fg_forest_ror[[paste0("MeRS + ", v$label, " + Clinical")]] <- plot_forest_finegray(
      fg_models_ror[["MeRS + ROR + Clinical"]], cohort = COHORT_NAME,
      title = paste0("MeRS + ", v$label, " + Clinical")
    )
  }
  
  pdf(file.path(current_output_dir, paste0("forest_cox_ror", FOREST_SUFFIX, ".pdf")),
      width = 8, height = 6, onefile = TRUE)
  for (p in cox_forest_ror) print(p)
  dev.off()
  cat(sprintf("  Saved: forest_cox_ror%s.pdf (%d pages)\n", FOREST_SUFFIX, length(cox_forest_ror)))
  
  pdf(file.path(current_output_dir, paste0("forest_fg_ror", FOREST_SUFFIX, ".pdf")),
      width = 8, height = 6, onefile = TRUE)
  for (p in fg_forest_ror) print(p)
  dev.off()
  cat(sprintf("  Saved: forest_fg_ror%s.pdf (%d pages)\n", FOREST_SUFFIX, length(fg_forest_ror)))
}
################################################################################
# 10. CORRELATION OF PREDICTED RISKS ACROSS MODELS (TEST SET)
################################################################################
cat("\n========== 10. CORRELATION OF PREDICTED RISKS ACROSS MODELS ==========\n")

# build one panel per horizon, combine into a single 1x2 figure, save once
cor_results <- lapply(RISK_GROUP_HORIZONS, function(t) {
  plot_risk_correlation(fgr_data, models_labeled, horizon = t, method = "spearman",
                        cohort = COHORT_NAME)
})

cor_panels <- lapply(cor_results, `[[`, "plot")

combined_cor_plot <- wrap_plots(cor_panels, nrow = 1) +
  plot_annotation(
    title = sprintf("%sPredicted risk correlation across models",
                    if (!is.null(COHORT_NAME)) paste0(COHORT_NAME, ": ") else ""),
    theme = theme(plot.title = element_text(size = 14, face = "bold"))
  ) +
  plot_layout(guides = "collect")

ggsave(file.path(current_output_dir, "risk_correlation_5y_8y.pdf"),
       combined_cor_plot, width = 9, height = 4.5)
print(combined_cor_plot)

# named list of correlation matrices, e.g. cor_matrices[["5"]], cor_matrices[["8"]]
cor_matrices <- setNames(lapply(cor_results, `[[`, "cor_mat"),
                         as.character(RISK_GROUP_HORIZONS))

################################################################################
# 11. COEFFICIENT PLOT -- COMBINED MODEL (to show MeRS dominance)
################################################################################
cat("\n========== 11. COEFFICIENT PLOT — COMBINED MODEL ==========\n")

# NOTE: kept as a reference helper for extracting Fine-Gray coefficients/CIs;
# not currently called since plot_combined_coefficients() does this internally.
extract_fgr_coefs <- function(fgr_model) {
  crr_fit <- fgr_model$crrFit
  est <- crr_fit$coef
  se  <- sqrt(diag(crr_fit$var))
  data.frame(term = names(est), estimate = est, se = se,
             conf.low = est - 1.96 * se, conf.high = est + 1.96 * se,
             row.names = NULL)
}

plot_combined_coefficients(models$FGR_COMBINED, cohort = COHORT_NAME,
                           plot_dir = current_output_dir)

################################################################################
# 12. KM PLOTS BY TREATMENT GROUP (Clinical x MRS, and MRS x ROR)
################################################################################
cat("\n========== 12. KM BY TREATMENT GROUP ==========\n")

### Derive treatment groups
treatgroup <- loadRData("./Data/Clinical/Summarized_SCAN_B_rel4_NPJbreastCancer_with_ExternalReview_Bosch_data.RData")
treatgroup <- treatgroup[which(treatgroup$Sample %in% clinical_full$Sample), c("Sample", "EvalGroup")]
treatgroup$Treatment <- NA_character_
treatgroup$Treatment[grepl("Endo$", treatgroup$EvalGroup)] <- "Endo"           # catches Endo AND ChemoEndo first
treatgroup$Treatment[grepl("ChemoEndo$", treatgroup$EvalGroup)] <- "ChemoEndo" # overwrites the ChemoEndo subset
clinical_full <- merge(clinical_full, treatgroup[, c("Sample", "Treatment")], by = "Sample", all.x = TRUE)

# attach Treatment via match() on Sample (rownames), not merge(), to preserve
# fgr_data's existing row order/alignment with the risk-group columns
fgr_data$Treatment <- treatgroup$Treatment[match(rownames(fgr_data), treatgroup$Sample)]
if (exists("fgr_data_ror")) {
  fgr_data_ror$Treatment <- treatgroup$Treatment[match(rownames(fgr_data_ror), treatgroup$Sample)]
}

treat_groups <- na.omit(unique(treatgroup$Treatment))  # "Endo", "ChemoEndo"

### 12a. vs Clinical, by treatment group
pdf(file.path(current_output_dir, "km_vs_clinical_riskgroups_rfi_bytreatment.pdf"),
    width = 8, height = 7, onefile = TRUE)

for (tg in treat_groups) {
  data_sub <- fgr_data[!is.na(fgr_data$Treatment) & fgr_data$Treatment == tg, ]
  cat(sprintf("  Treatment = %s (n = %d)\n", tg, nrow(data_sub)))
  
  for (t in RISK_GROUP_HORIZONS) {
    p <- plot_km_combined_groups(
      data_sub,
      group_col_a = paste0("group_clin_", t, "y"), group_col_b = paste0("group_mrs_", t, "y"),
      label_a = "Clinical", label_b = "MRS",
      outcome_time_col = "RFi_years", outcome_event_col = "RFi_event",
      outcome_label = "Recurrence-free interval",
      title_prefix = paste0(COHORT_NAME, " | ", tg, " | Year ", t)
    )
    print(p)
  }
}
dev.off()

### 12b. vs ROR, by treatment group
if (exists("fgr_data_ror")) {
  pdf(file.path(current_output_dir, "km_vs_ror_riskgroups_rfi_bytreatment.pdf"),
      width = 8, height = 7, onefile = TRUE)
  
  for (tg in treat_groups) {
    data_sub <- fgr_data_ror[!is.na(fgr_data_ror$Treatment) & fgr_data_ror$Treatment == tg, ]
    
    for (t in RISK_GROUP_HORIZONS) {
      p <- plot_km_combined_groups(
        data_sub,
        group_col_a = paste0("group_mrs_", t, "y"), group_col_b = "ROR_groups",
        label_a = "MRS", label_b = "ROR",
        outcome_time_col = "RFi_years", outcome_event_col = "RFi_event",
        outcome_label = "Recurrence-free interval",
        title_prefix = paste0(COHORT_NAME, " | ", tg, " | Year ", t)
      )
      print(p)
    }
  }
  dev.off()
}

################################################################################
# 12c. CIF BY TREATMENT GROUP
################################################################################
cat("\n========== 12c. CIF BY TREATMENT GROUP ==========\n")

################################################################################
# 12c.1 CLINICAL RISK GROUPS, SPLIT BY TREATMENT
################################################################################
pdf(file.path(current_output_dir, "cif_clinical_riskgroups_bytreatment.pdf"),
    width = 8, height = 7, onefile = TRUE)

for (tg in treat_groups) {
  
  data_sub <- fgr_data[
    !is.na(fgr_data$Treatment) & fgr_data$Treatment == tg,
  ]
  
  cat(sprintf("  Clinical | Treatment = %s (n = %d)\n", tg, nrow(data_sub)))
  
  for (t in RISK_GROUP_HORIZONS) {
    
    plot_cif_grid_with_risktable(
      data_sub,
      models = c(clin = paste0("Clinical | ", tg)),
      horizons = t,
      time_col = "time_to_CompRisk_event",
      event_col = "CompRisk_event_coded",
      plot_dir = NULL,
      y_max = 0.5
    )
  }
}

dev.off()


################################################################################
# 12c.2 MRS RISK GROUPS, SPLIT BY TREATMENT
################################################################################
pdf(file.path(current_output_dir, "cif_mrs_riskgroups_bytreatment.pdf"),
    width = 8, height = 7, onefile = TRUE)

for (tg in treat_groups) {
  
  data_sub <- fgr_data[
    !is.na(fgr_data$Treatment) & fgr_data$Treatment == tg,
  ]
  
  cat(sprintf("  MRS | Treatment = %s (n = %d)\n", tg, nrow(data_sub)))
  
  for (t in RISK_GROUP_HORIZONS) {
    
    plot_cif_grid_with_risktable(
      data_sub,
      models = c(mrs = paste0("MRS | ", tg)),
      horizons = t,
      time_col = "time_to_CompRisk_event",
      event_col = "CompRisk_event_coded",
      plot_dir = NULL,
      y_max = 0.5
    )
  }
}

dev.off()

## ============================================================================
## 12c. CIF by combined Clinical x MRS groups, by treatment
## ============================================================================
pdf(file.path(current_output_dir, "cif_vs_clinical_riskgroups_bytreatment.pdf"),
    width = 8, height = 7, onefile = TRUE)

for (tg in treat_groups) {
  
  data_sub <- fgr_data[
    !is.na(fgr_data$Treatment) & fgr_data$Treatment == tg,
  ]
  
  cat(sprintf("  Treatment = %s (n = %d)\n", tg, nrow(data_sub)))
  
  plot_cif_combined_groups(
    data_sub,
    y_max = 0.5,
    x_max = 5,
    group_col_a = paste0("group_clin_", HORIZON_5, "y"),
    group_col_b = paste0("group_mrs_", HORIZON_5, "y"),
    label_a = "Clinical",
    label_b = "MRS",
    time_col = "time_to_CompRisk_event",
    event_col = "CompRisk_event_coded",
    outcome_label = "Recurrence",
    title_prefix = paste0(COHORT_NAME, " | ", tg, " | Year ", HORIZON_5)
  )
  
  if (!is.na(HORIZON_8)) {
    plot_cif_combined_groups(
      data_sub,
      y_max = 0.5,
      x_max = 8,
      group_col_a = paste0("group_clin_", HORIZON_8, "y"),
      group_col_b = paste0("group_mrs_", HORIZON_8, "y"),
      label_a = "Clinical",
      label_b = "MRS",
      time_col = "time_to_CompRisk_event",
      event_col = "CompRisk_event_coded",
      outcome_label = "Recurrence",
      title_prefix = paste0(COHORT_NAME, " | ", tg, " | Year ", HORIZON_8)
    )
  }
}

dev.off()

## ==========================================================================
## 12d. CIF by combined ROR x MRS groups, by treatment
## ==========================================================================
pdf(file.path(current_output_dir, "cif_vs_ror_riskgroups_bytreatment.pdf"),
    width = 8, height = 7, onefile = TRUE)

for (tg in treat_groups) {
  
  data_sub <- fgr_data_ror[
    !is.na(fgr_data_ror$Treatment) & fgr_data_ror$Treatment == tg,
  ]
  
  cat(sprintf("  Treatment = %s (n = %d)\n", tg, nrow(data_sub)))
  
  plot_cif_combined_groups(
    data_sub,
    y_max = 0.5,
    x_max = 5,
    group_col_a = "ROR_groups",
    group_col_b = paste0("group_mrs_", HORIZON_5, "y"),
    label_a = "ROR",
    label_b = "MRS",
    time_col = "time_to_CompRisk_event",
    event_col = "CompRisk_event_coded",
    outcome_label = "Recurrence",
    title_prefix = paste0(COHORT_NAME, " | ", tg, " | Year ", HORIZON_5)
  )
  
  if (!is.na(HORIZON_8)) {
    plot_cif_combined_groups(
      data_sub,
      y_max = 0.5,
      x_max = 8,
      group_col_a = "ROR_groups",
      group_col_b = paste0("group_mrs_", HORIZON_8, "y"),
      label_a = "ROR",
      label_b = "MRS",
      time_col = "time_to_CompRisk_event",
      event_col = "CompRisk_event_coded",
      outcome_label = "Recurrence",
      title_prefix = paste0(COHORT_NAME, " | ", tg, " | Year ", HORIZON_8)
    )
  }
}

dev.off()

################################################################################
# 14. FOREST PLOT -- MeRS + TREATMENT + CLINICAL
################################################################################
cat("\n========== 14. MeRS + TREATMENT + CLINICAL ==========\n")

if (HAVE_ROR && exists("treatgroup")) {
  
  # cox_data already carries MeRS + clinical_vars (built in section 8.0);
  # attach Treatment the same way section 12 attaches it to fgr_data/fgr_data_ror
  cox_data$Treatment <- treatgroup$Treatment[match(rownames(cox_data), treatgroup$Sample)]
  cox_data$Treatment <- relevel(factor(cox_data$Treatment), ref = "Endo")
  
  keep_treat <- !is.na(cox_data$Treatment)
  if (sum(!keep_treat) > 0) {
    cat(sprintf("  Note: %d samples with missing Treatment excluded.\n", sum(!keep_treat)))
  }
  cox_data_treat <- cox_data[keep_treat, , drop = FALSE]
  
  # -- Cox model: RFI ~ MeRS + clinical_vars + Treatment --
  cox_formula_treat <- as.formula(
    paste("Surv(RFi_years, RFi_event) ~ MeRS +",
          paste(c(clinical_vars, "Treatment"), collapse = " + "))
  )
  cox_model_treat <- coxph(cox_formula_treat, data = cox_data_treat)
  
  cox_forest_treat <- plot_forest_ggforest(
    cox_model_treat, data = cox_data_treat,
    cohort = COHORT_NAME, title = "MeRS + Clinical + Treatment"
  )
  pdf(file.path(current_output_dir, paste0("forest_cox_treatment", FOREST_SUFFIX, ".pdf")),
      width = 8, height = 6)
  print(cox_forest_treat)
  dev.off()
  cat(sprintf("  Saved: forest_cox_treatment%s.pdf\n", FOREST_SUFFIX))
  
  # -- Fine-Gray model: same predictors, competing-risk outcome --
  fgr_treat_data <- cox_data_treat[, c("time_to_CompRisk_event", "CompRisk_event_coded",
                                       "MeRS", clinical_vars, "Treatment")]
  
  fg_model_treat <- fit_fine_gray_model(
    fgr_data = fgr_treat_data,
    cr_time  = "time_to_CompRisk_event",
    cr_event = "CompRisk_event_coded",
    cause    = 1
  )
  fg_model_treat <- fg_model_treat$model
  
  fg_forest_treat <- plot_forest_finegray(
    fg_model_treat, cohort = COHORT_NAME, title = "MeRS + Clinical + Treatment"
  )
  pdf(file.path(current_output_dir, paste0("forest_fg_treatment", FOREST_SUFFIX, ".pdf")),
      width = 8, height = 6)
  print(fg_forest_treat)
  dev.off()
  cat(sprintf("  Saved: forest_fg_treatment%s.pdf\n", FOREST_SUFFIX))
  
} else {
  cat("  Skipping section 14 -- cox_data/treatgroup unavailable.\n")
}

################################################################################
# 15. MeRS vs CLINICAL VARIABLES — CORRELATION / ASSOCIATION
################################################################################
cat("\n========== 15. MeRS vs CLINICAL VARIABLES ==========\n")

# cox_data already has MeRS + raw clinical_vars merged in from section 9d;
# ROR_score is added here too so it gets the same continuous-variable scatter
# treatment as Age/Size.mm (it's already a column in cox_data via fgr_data_ror)
assoc_vars <- c(clinical_vars, "ROR_score")

assoc_results <- lapply(assoc_vars, function(v) {
  x <- cox_data[[v]]
  y <- cox_data$MeRS
  ok <- !is.na(x) & !is.na(y)
  x <- x[ok]; y <- y[ok]
  
  if (is.numeric(x)) {
    ct <- cor.test(x, y, method = "spearman", exact = FALSE)
    data.frame(variable = v, type = "continuous",
               stat = unname(ct$estimate), p_value = ct$p.value)
    
  } else if (v == "NHG") {  # ordinal -> Spearman on numeric grade
    xn <- as.numeric(as.character(x))
    ct <- cor.test(xn, y, method = "spearman", exact = FALSE)
    data.frame(variable = v, type = "ordinal",
               stat = unname(ct$estimate), p_value = ct$p.value)
    
  } else {  # nominal categorical -> Kruskal-Wallis + epsilon-squared effect size
    kt <- kruskal.test(y ~ x)
    n <- length(y)
    eps2 <- unname((kt$statistic - length(levels(factor(x))) + 1) / (n - length(levels(factor(x)))))
    data.frame(variable = v, type = "nominal",
               stat = eps2, p_value = kt$p.value)
  }
})
assoc_table <- do.call(rbind, assoc_results)
assoc_table$stat_label <- ifelse(assoc_table$type == "nominal", "epsilon-sq", "rho")
print(assoc_table, row.names = FALSE)
#write.csv(assoc_table, file.path(current_output_dir, "mers_clinical_association.csv"), row.names = FALSE)

# -- plots: scatter for continuous/ordinal, boxplot for nominal --
make_assoc_plot <- function(v) {
  x <- cox_data[[v]]
  row <- assoc_table[assoc_table$variable == v, ]
  lbl <- sprintf("%s = %.2f, p = %.3g", row$stat_label, row$stat, row$p_value)
  
  if (is.numeric(x)) {
    ggplot(cox_data, aes(x = .data[[v]], y = MeRS)) +
      geom_point(alpha = 0.4, size = 1.2) +
      geom_smooth(method = "loess", se = TRUE, color = "#B2182B", linewidth = 0.8) +
      labs(title = v, subtitle = lbl, x = v, y = "MeRS") +
      theme_minimal(base_size = 11)
  } else {
    ggplot(cox_data, aes(x = factor(.data[[v]]), y = MeRS)) +
      geom_boxplot(outlier.alpha = 0.4, fill = "grey85") +
      labs(title = v, subtitle = lbl, x = v, y = "MeRS") +
      theme_minimal(base_size = 11)
  }
}

assoc_plots <- lapply(assoc_vars, make_assoc_plot)
combined_assoc_plot <- wrap_plots(assoc_plots, ncol = 3) +
  plot_annotation(
    title = sprintf("%sMeRS vs clinical variables", if (!is.null(COHORT_NAME)) paste0(COHORT_NAME, ": ") else ""),
    theme = theme(plot.title = element_text(size = 14, face = "bold"))
  )

ggsave(file.path(current_output_dir, "mers_vs_clinical_association.pdf"),
       combined_assoc_plot, width = 4 * length(assoc_vars) / ceiling(length(assoc_vars)/3) + 2,
       height = 3.2 * ceiling(length(assoc_vars) / 3))
print(combined_assoc_plot)

################################################################################
# 16. MeRS, ROR, AND CLINICAL VARIABLES — CORRELATION MATRIX
################################################################################
cat("\n========== 16. CORRELATION MATRIX: MeRS, ROR, AND CLINICAL VARIABLES ==========\n")

# Simple visual companion to section 15's per-variable tests above -- one
# heatmap showing how MeRS, ROR_score, and all clinical variables correlate
# with each other pairwise, the same style as the model-risk correlation
# matrix in section 10. NHG is ordinal (grade), so it's coerced to numeric;
# any nominal variable with >2 levels (e.g. a 3-level factor) can't be
# reduced to a single correlation coefficient and is dropped automatically --
# see the console note plot_mixed_correlation_matrix() prints if that happens.
corr_vars <- c("MeRS", "ROR_score", clinical_vars)

mers_corr <- plot_mixed_correlation_matrix(
  cox_data, vars = corr_vars, ordinal_vars = "NHG",
  method = "spearman", cohort = COHORT_NAME,
  title = paste0(COHORT_NAME, ": MeRS / ROR / clinical variable correlations")
)
print(mers_corr$cor_mat)

################################################################################
# 17. INTEGRATED TEST-SET SAMPLE ANNOTATION TABLE (for exploratory follow-up)
################################################################################
cat("\n========== 17. INTEGRATED TEST-SET ANNOTATION TABLE ==========\n")

test_ids      <- read_csv(COHORT_TEST_IDS[[COHORT_NAME]], col_names = FALSE, show_col_types = FALSE)[[1]]
annotation_table <- load_clinical_data(test_ids, INFILE_CLINICAL)
cat(sprintf("Step 1: base clinical table -- %d samples\n", nrow(annotation_table)))

# --------------------------------------------------------------------------
# Step: Match all variables from fgr_data by Sample ID (not row order)
# --------------------------------------------------------------------------
idx <- match(annotation_table$Sample, rownames(fgr_data))

cols_to_add <- c(
  "Treatment",
  "time_to_CompRisk_event",
  "CompRisk_event_coded",
  "RFi_event",
  "RFi_years",
  "MeRS",
  "risk_mrs_5y",
  "risk_clin_5y",
  "risk_combined_5y",
  "group_mrs_5y",
  "group_clin_5y",
  "group_combined_5y",
  "risk_mrs_8y",
  "risk_clin_8y",
  "risk_combined_8y",
  "group_mrs_8y",
  "group_clin_8y",
  "group_combined_8y"
)

annotation_table[cols_to_add] <- fgr_data[idx, cols_to_add, drop = FALSE]
cat(sprintf(
  "Step: fgr_data variables matched for %d / %d samples\n",
  sum(!is.na(idx)), nrow(annotation_table)
))

# Save
# --------------------------------------------------------------------------
cat(sprintf("\nFinal integrated annotation table: %d samples, %d columns\n",
            nrow(annotation_table), ncol(annotation_table)))

write.csv(annotation_table,
          file.path(current_output_dir, "testset_integrated_annotation.csv"),
          row.names = FALSE)

cat("  Saved: testset_integrated_annotation.csv\n")
################################################################################
################################################################################
################################################################################
ggsave(file.path(current_output_dir, "mers_ror_clinical_correlation_matrix.pdf"),
       mers_corr$plot, width = 7, height = 6)
print(mers_corr$plot)

cat("\nCompleted full test-set analysis.\n")