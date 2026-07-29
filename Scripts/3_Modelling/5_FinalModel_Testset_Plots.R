#!/usr/bin/env Rscript
################################################################################
# Fine-Gray Model Test Set — Full Analysis
# Author: Lennart Hohmann
################################################################################
rm(list = ls())
setwd("~/PhD_Workspace/Project_PredictRecurrence_Methylation/")
source("./Src/common_utility_functions.R")
source("./Src/modelling_functions.R")
source("./Src/plotting_functions.R")

install_and_load("ggplot2")
install_and_load("riskRegression")
install_and_load("pec")
install_and_load("cmprsk")
install_and_load("prodlim")
install_and_load("survival")
install_and_load("survminer")
install_and_load("dplyr")
install_and_load("openxlsx")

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

current_output_dir <- file.path("./Output", COHORT_NAME, SCRIPT_NAME)
dir.create(current_output_dir, recursive = TRUE, showWarnings = FALSE)

EVAL_TIMES <- if (COHORT_NAME == "TNBC") 1:5 else 1:8
# Risk-group horizons for CIF/KM/agreement/calibration/decision-curve plots
RISK_GROUP_HORIZONS <- if (COHORT_NAME == "TNBC") 5 else c(5, max(EVAL_TIMES))

cat(sprintf("Started | Cohort: %s\n", COHORT_NAME))

################################################################################
# LOAD DATA
################################################################################
load(INFILE_PREDICTIONS)          # -> fgr_data, clinical_full  (ROR already included in clinical_full)
deployment_object  <- loadRData(INFILE_DEPLOY)
nCV_results        <- loadRData(INFILE_CV_RESULTS)

models <- list(
  FGR_MRS      = deployment_object$mrs_model$model,
  FGR_CLIN     = deployment_object$clin_model$model,
  FGR_COMBINED = deployment_object$combined_model$model
)
model_labels3 <- c(clin = "Clinical", mrs = "MRS", combined = "Combined")

################################################################################
# 1. RISK-GROUP AGREEMENT: MRS vs CLINICAL, and vs ROR
################################################################################
cat("\n========== RISK GROUP AGREEMENT ==========\n")

pdf(file.path(current_output_dir, "confusion_matrices.pdf"), width = 10, height = 5)
par(mfrow = c(1, length(RISK_GROUP_HORIZONS)))
for (t in RISK_GROUP_HORIZONS) {
  plot_risk_agreement(
    group_a = fgr_data[[paste0("group_mrs_", t, "y")]],
    group_b = fgr_data[[paste0("group_clin_", t, "y")]],
    label_a = "MRS", label_b = "Clinical",
    title_suffix = paste0("MRS vs Clinical | Year ", t)
  )
}
dev.off()

# vs ROR (now just a clinical_full column, e.g. clinical_full$ROR_groups)
if ("ROR_groups" %in% colnames(clinical_full)) {
  pdf(file.path(current_output_dir, "confusion_matrices_ror.pdf"), width = 10, height = 5)
  par(mfrow = c(1, 2))
  for (t in RISK_GROUP_HORIZONS) {
    shared <- intersect(rownames(fgr_data), rownames(clinical_full)[!is.na(clinical_full$ROR_groups)])
    ror_grp <- factor(clinical_full[shared, "ROR_groups"], levels = c("High risk", "Low risk"))
    
    plot_risk_agreement(
      group_a = fgr_data[shared, paste0("group_mrs_", t, "y")], group_b = ror_grp,
      label_a = "MRS", label_b = "ROR", title_suffix = paste0("MRS vs ROR | Year ", t)
    )
    plot_risk_agreement(
      group_a = fgr_data[shared, paste0("group_clin_", t, "y")], group_b = ror_grp,
      label_a = "Clinical", label_b = "ROR", title_suffix = paste0("Clinical vs ROR | Year ", t)
    )
  }
  dev.off()
}

################################################################################
# 2. TEST-SET PERFORMANCE (AUC/Brier/scaled-Brier/C-index with bootstrap CIs)
################################################################################
cat("\n========== TEST-SET PERFORMANCE ==========\n")

perf <- compute_testset_performance(models = models, data = fgr_data, eval_times = EVAL_TIMES, n_bootstrap = 200)

plot_time_dependent_auc(perf$per_model, cohort = COHORT_NAME, x_max = max(EVAL_TIMES),
                        legend = "yes", plot_dir = current_output_dir)
plot_time_dependent_brier(perf$per_model, cohort = COHORT_NAME, x_max = max(EVAL_TIMES),
                          legend = "yes", plot_dir = current_output_dir)
# 
# performance_table <- make_performance_table(
#   aggregated_perf = perf$per_model,
#   metrics = c("cindex", "scaled_ibs", paste0("auc_", RISK_GROUP_HORIZONS[1], "yr"),
#               paste0("scaled_brier_", RISK_GROUP_HORIZONS[1], "yr")),
#   outfile = file.path(current_output_dir, "testset_performance_summary.xlsx")
# )
# print(performance_table, row.names = FALSE)

performance_table <- make_performance_table(
  aggregated_perf = perf$per_model,
  metrics = c(
    "cindex",
    "scaled_ibs",
    paste0("auc_", RISK_GROUP_HORIZONS, "yr"),
    paste0("scaled_brier_", RISK_GROUP_HORIZONS, "yr")
  ),
  outfile = file.path(
    current_output_dir,
    "testset_performance_summary.xlsx"
  )
)

print(performance_table, row.names = FALSE)

################################################################################
# 3. EVENT COUNTS + AUC(t) WITH CI DIAGNOSTIC
################################################################################
cat("\n========== EVENT COUNT DIAGNOSTICS ==========\n")

event_counts <- compute_event_counts_by_year(fgr_data, EVAL_TIMES)
print(event_counts)

plot_auc_with_events(perf$score_raw$AUC$score, event_counts, cohort = COHORT_NAME,
                     plot_dir = current_output_dir)

################################################################################
# 4. OBSERVED / EXPECTED (O/E) RATIO TABLE
################################################################################
cat("\n========== O/E RATIO TABLE ==========\n")

oe_table <- compute_oe_table(fgr_data, models = models, horizons = RISK_GROUP_HORIZONS)
print(oe_table)
write.csv(oe_table, file.path(current_output_dir, "oe_ratio_table.csv"), row.names = FALSE)

################################################################################
# 5. CALIBRATION PLOT (pseudo-observation smoothed curve; STRATOS/riskRegression method)
################################################################################
cat("\n========== CALIBRATION ==========\n")

plot_calibration_stratos(
  fgr_data, models = models, horizon = RISK_GROUP_HORIZONS[1],
  cohort = COHORT_NAME, plot_dir = current_output_dir
)

################################################################################
# 5b. DECISION CURVE ANALYSIS
################################################################################
# cat("\n========== DECISION CURVE ANALYSIS ==========\n")
# 
# decision_curve_df <- compute_decision_curve(
#   fgr_data, models = models, horizon = RISK_GROUP_HORIZONS[1]
# )
# 
# plot_decision_curve(
#   decision_curve_df, cohort = COHORT_NAME, horizon = RISK_GROUP_HORIZONS[1],
#   plot_dir = current_output_dir
# )
# 
# write.csv(decision_curve_df, file.path(current_output_dir, "decision_curve_values.csv"), row.names = FALSE)

################################################################################
# 6. CIF BY RISK GROUP, GRID WITH AT-RISK TABLE
################################################################################
cat("\n========== CIF BY RISK GROUP ==========\n")

plot_cif_grid_with_risktable(
  fgr_data, models = model_labels3, horizons = RISK_GROUP_HORIZONS,
  plot_dir = current_output_dir
)

################################################################################
# 7. KM BY COMBINED (CLIN x MRS) RISK GROUP -- OS and RFI
################################################################################
cat("\n========== KM BY COMBINED RISK GROUPS ==========\n")

pdf(file.path(current_output_dir, "km_combined_riskgroups_os.pdf"), width = 8, height = 7, onefile = TRUE)
for (t in RISK_GROUP_HORIZONS) {
  p <- plot_km_combined_groups(
    fgr_data, clinical_full,
    group_col_a = paste0("group_clin_", t, "y"), group_col_b = paste0("group_mrs_", t, "y"),
    label_a = "Clinical", label_b = "MRS",
    outcome_time_col = "OS_years", outcome_event_col = "OS_event",
    outcome_label = "Overall survival", title_prefix = paste0(COHORT_NAME, " | Year ", t)
  )
  print(p)
}
dev.off()

pdf(file.path(current_output_dir, "km_combined_riskgroups_rfi.pdf"), width = 8, height = 7, onefile = TRUE)
for (t in RISK_GROUP_HORIZONS) {
  p <- plot_km_combined_groups(
    fgr_data, clinical_full,
    group_col_a = paste0("group_clin_", t, "y"), group_col_b = paste0("group_mrs_", t, "y"),
    label_a = "Clinical", label_b = "MRS",
    outcome_time_col = "RFi_years", outcome_event_col = "RFi_event",
    outcome_label = "Recurrence-free interval", title_prefix = paste0(COHORT_NAME, " | Year ", t)
  )
  print(p)
}
dev.off()

################################################################################
# 8. NESTED CV vs TEST-SET COMPARISON
################################################################################
cat("\n========== NESTED CV vs TEST SET COMPARISON ==========\n")

comparison_table <- compare_cv_vs_testset(
  cv_aggregated_perf = nCV_results$aggregated_perf_results,
  testset_perf       = perf$per_model,
  models  = c("FGR_CLIN", "FGR_MRS", "FGR_COMBINED"),
  metrics = c("mean_auc", "final_ibs", "cindex", paste0("auc_", RISK_GROUP_HORIZONS, "yr")),
  plot_dir = current_output_dir
)
write.csv(comparison_table, file.path(current_output_dir, "cv_vs_test_comparison.csv"), row.names = FALSE)

cat("\nCompleted full test-set analysis.\n")