#!/usr/bin/env Rscript
################################################################################
# Fine-Gray Model Test Set — Full Analysis
# Author: Lennart Hohmann
# Structure follows manuscript Results order:
#   1. Performance table
#   2. Nested CV vs. test-set comparison (same metrics as table 1)
#   3. AUC(t) over time
#   4. Calibration curves at 5y and 8y
#   5. CIF by risk group (grid: horizons x models)
#   6. Sample risk classification overview ("waterfall") at 5y and 8y
#   7. Risk-group agreement vs. Clinical + KM by combined (Clin x MRS) groups
#   8. Risk-group agreement vs. ROR + KM by combined (MRS x ROR) groups
#      + forest plots of adjusted HR (mvCox: MeRS+Clin / MeRS+ROR / MeRS+ROR+Clin)
#
# fgr_data (saved by 4_FinalModel_Testset_Predictions.R) is the primary object
# for steps 1-7: it already carries outcomes (RFi_years/RFi_event), scaled
# clinical predictors, one-hot encoded categoricals, MeRS, and every model's
# risk scores/groups. Step 8 is the only place ROR_score/ROR_groups are
# needed, so clinical_full is reloaded fresh from source right there rather
# than persisted alongside fgr_data.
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

# plot_calibration_stratos() calls Score() directly on the model objects, so it
# needs the fitted models themselves -- relabeled here just for a readable legend.
models_labeled <- list(
  Clinical = models$FGR_CLIN,
  MRS      = models$FGR_MRS,
  Combined = models$FGR_COMBINED
)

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
  plot_dir = current_output_dir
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
# 7. ADDED VALUE vs CLINICAL: RISK-GROUP AGREEMENT + KM BY COMBINED GROUPS
################################################################################
cat("\n========== 7. AGREEMENT + KM vs CLINICAL ==========\n")

HORIZON_5 <- RISK_GROUP_HORIZONS[1]                                          # always 5
HORIZON_8 <- if (length(RISK_GROUP_HORIZONS) > 1) RISK_GROUP_HORIZONS[2] else NA  # NA for TNBC (5y only)

pdf(file.path(current_output_dir, "confusion_matrices_vs_clinical.pdf"), width = 10, height = 5)
par(mfrow = c(1, length(RISK_GROUP_HORIZONS)))

### Year 5
plot_risk_agreement(
  group_a = fgr_data[[paste0("group_mrs_", HORIZON_5, "y")]],
  group_b = fgr_data[[paste0("group_clin_", HORIZON_5, "y")]],
  label_a = "MRS", label_b = "Clinical",
  title_suffix = paste0("MRS vs Clinical | Year ", HORIZON_5)
)

### Year 8
if (!is.na(HORIZON_8)) {
  plot_risk_agreement(
    group_a = fgr_data[[paste0("group_mrs_", HORIZON_8, "y")]],
    group_b = fgr_data[[paste0("group_clin_", HORIZON_8, "y")]],
    label_a = "MRS", label_b = "Clinical",
    title_suffix = paste0("MRS vs Clinical | Year ", HORIZON_8)
  )
}
dev.off()

pdf(file.path(current_output_dir, "km_vs_clinical_riskgroups_rfi.pdf"), width = 8, height = 7, onefile = TRUE)

### Year 5
p5 <- plot_km_combined_groups(
  fgr_data,
  group_col_a = paste0("group_clin_", HORIZON_5, "y"), group_col_b = paste0("group_mrs_", HORIZON_5, "y"),
  label_a = "Clinical", label_b = "MRS",
  outcome_time_col = "RFi_years", outcome_event_col = "RFi_event",
  outcome_label = "Recurrence-free interval", title_prefix = paste0(COHORT_NAME, " | Year ", HORIZON_5)
)
print(p5)

### Year 8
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

################################################################################
# 8. ADDED VALUE vs ROR: AGREEMENT + KM BY COMBINED GROUPS + FOREST PLOTS (mvCox)
################################################################################
cat("\n========== 8. AGREEMENT + KM vs ROR + FOREST PLOTS ==========\n")

# ROR_score/ROR_groups aren't part of fgr_data -- reload the raw clinical file
# here (same source script 4 loads from) and pull just those two columns,
# aligned to fgr_data's samples. No need to redo admin censoring, LN recoding,
# or competing-risk definition: none of those touch ROR_score/ROR_groups.
test_ids      <- read_csv(COHORT_TEST_IDS[[COHORT_NAME]], col_names = FALSE, show_col_types = FALSE)[[1]]
clinical_full <- load_clinical_data(test_ids, INFILE_CLINICAL)

if ("ROR_score" %in% colnames(clinical_full) && all(rownames(fgr_data) %in% rownames(clinical_full))) {
  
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
  
  # -- 8a. Confusion matrices: MRS vs ROR, Clinical vs ROR --
  pdf(file.path(current_output_dir, "confusion_matrices_vs_ror.pdf"), width = 10, height = 5)
  par(mfrow = c(1, 2))
  
  ### Year 5
  plot_risk_agreement(
    group_a = fgr_data_ror[[paste0("group_mrs_", HORIZON_5, "y")]], group_b = fgr_data_ror$ROR_groups,
    label_a = "MRS", label_b = "ROR", title_suffix = paste0("MRS vs ROR | Year ", HORIZON_5)
  )
  plot_risk_agreement(
    group_a = fgr_data_ror[[paste0("group_clin_", HORIZON_5, "y")]], group_b = fgr_data_ror$ROR_groups,
    label_a = "Clinical", label_b = "ROR", title_suffix = paste0("Clinical vs ROR | Year ", HORIZON_5)
  )
  
  ### Year 8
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
  
  # -- 8b. KM by combined MRS x ROR groups --
  # ROR is a single static grouping (not horizon-specific like MRS/clinical),
  # so it's reused as-is for both years below.
  pdf(file.path(current_output_dir, "km_vs_ror_riskgroups_rfi.pdf"), width = 8, height = 7, onefile = TRUE)
  
  ### Year 5
  p5_ror <- plot_km_combined_groups(
    fgr_data_ror,
    group_col_a = paste0("group_mrs_", HORIZON_5, "y"), group_col_b = "ROR_groups",
    label_a = "MRS", label_b = "ROR",
    outcome_time_col = "RFi_years", outcome_event_col = "RFi_event",
    outcome_label = "Recurrence-free interval", title_prefix = paste0(COHORT_NAME, " | Year ", HORIZON_5)
  )
  print(p5_ror)
  
  ### Year 8
  if (!is.na(HORIZON_8)) {
    p8_ror <- plot_km_combined_groups(
      fgr_data_ror,
      group_col_a = paste0("group_mrs_", HORIZON_8, "y"), group_col_b = "ROR_groups",
      label_a = "MRS", label_b = "ROR",
      outcome_time_col = "RFi_years", outcome_event_col = "RFi_event",
      outcome_label = "Recurrence-free interval", title_prefix = paste0(COHORT_NAME, " | Year ", HORIZON_8)
    )
    print(p8_ror)
  }
  dev.off()
  
  # -- 8c. Forest plots: ggforest-style, one plot per specification --
  # Uses RAW (unscaled) clinical variables from clinical_full -- standard
  # practice for a plain descriptive mvCox -- rather than fgr_data's
  # scaled/one-hot columns built for the Fine-Gray models.
  CLIN_CATEGORICAL <- if (COHORT_NAME == "All") c("NHG", "LN", "ER", "PR", "HER2") else c("NHG", "LN")
  clinical_full$LN <- gsub("N\\+", "Np", clinical_full$LN)  # match label convention used elsewhere
  clinical_vars <- c(CLIN_CONT, CLIN_CATEGORICAL)
  
  cox_data <- fgr_data_ror  # keeps MeRS, ROR_score, and admin-censored RFi_years/RFi_event as-is
  cox_data[, clinical_vars] <- clinical_full[rownames(cox_data), clinical_vars]
  
  # Explicit factor coercion -- without this, a numeric-coded categorical
  # (e.g. grade stored as 1/2/3) is silently fit as a single continuous term
  # by coxph instead of one dummy row per level.
  cox_data$NHG <- factor(cox_data$NHG)
  cox_data$LN  <- factor(cox_data$LN)
  if (COHORT_NAME == "All") {
    cox_data$ER   <- factor(cox_data$ER)
    cox_data$PR   <- factor(cox_data$PR)
    cox_data$HER2 <- factor(cox_data$HER2)
  }
  
  mvcox_models <- compute_mvcox_models(
    data          = cox_data,
    mrs_col       = "MeRS",
    ror_col       = "ROR_score",
    clinical_vars = clinical_vars,
    time_col      = "RFi_years",
    event_col     = "RFi_event"
  )
  
  plot_forest_ggforest(mvcox_models[["Clinical only"]], data = cox_data,
                       cohort = COHORT_NAME, title = "Clinical only",
                       plot_dir = current_output_dir, fname = "forest_clinical_only.pdf")
  plot_forest_ggforest(mvcox_models[["MeRS + Clinical"]], data = cox_data,
                       cohort = COHORT_NAME, title = "MeRS + Clinical",
                       plot_dir = current_output_dir, fname = "forest_mers_clinical.pdf")
  plot_forest_ggforest(mvcox_models[["MeRS + ROR + Clinical"]], data = cox_data,
                       cohort = COHORT_NAME, title = "MeRS + ROR + Clinical",
                       plot_dir = current_output_dir, fname = "forest_mers_ror_clinical.pdf")
  plot_forest_ggforest(mvcox_models[["MeRS + ROR"]], data = cox_data,
                       cohort = COHORT_NAME, title = "MeRS + ROR",
                       plot_dir = current_output_dir, fname = "forest_mers_ror.pdf")
  
} else {
  cat("  'ROR_score'/'ROR_groups' not found or sample IDs don't match -- skipping ROR agreement/KM/forest plots.\n")
}



###

################################################################################
# CORRELATION OF PREDICTED RISKS ACROSS MODELS (TEST SET)
################################################################################
library(ggplot2)
library(patchwork)

plot_risk_correlation <- function(data, models, horizon, cause = 1,
                                  method = "pearson", cohort = NULL) {
  risk_mat <- sapply(models, function(m) {
    predictRisk(m, newdata = data, times = horizon, cause = cause)
  })
  colnames(risk_mat) <- names(models)
  
  cor_mat <- cor(risk_mat, method = method, use = "pairwise.complete.obs")
  cor_df <- as.data.frame(as.table(cor_mat))
  names(cor_df) <- c("Model1", "Model2", "Correlation")
  
  p <- ggplot(cor_df, aes(x = Model1, y = Model2, fill = Correlation)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = sprintf("%.2f", Correlation)), size = 5) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0.5, limits = c(0, 1)) +
    coord_fixed() +
    labs(title = sprintf("%d-year", horizon),
         x = NULL, y = NULL, fill = paste0(tools::toTitleCase(method), "\nr")) +
    theme_minimal(base_size = 13) +
    theme(panel.grid = element_blank(), axis.text = element_text(color = "black"))
  
  list(plot = p, cor_mat = cor_mat)
}

# build one panel per horizon, combine into a single 1x2 figure, save once
cor_results <- lapply(RISK_GROUP_HORIZONS, function(t) {
  plot_risk_correlation(fgr_data, models_labeled, horizon = t, method= "spearman",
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

#dir.create(current_output_dir, recursive = TRUE, showWarnings = FALSE)
ggsave(file.path(current_output_dir, "risk_correlation_5y_8y.pdf"),
       combined_cor_plot, width = 9, height = 4.5)
print(combined_cor_plot)

# named list of correlation matrices, e.g. cor_matrices[["5"]], cor_matrices[["8"]]
cor_matrices <- setNames(lapply(cor_results, `[[`, "cor_mat"),
                         as.character(RISK_GROUP_HORIZONS))

################################################################################
# COEFFICIENT PLOT -- COMBINED MODEL (to show MeRS dominance)
################################################################################
extract_fgr_coefs <- function(fgr_model) {
  crr_fit <- fgr_model$crrFit
  est <- crr_fit$coef
  se  <- sqrt(diag(crr_fit$var))
  data.frame(term = names(est), estimate = est, se = se,
             conf.low = est - 1.96 * se, conf.high = est + 1.96 * se,
             row.names = NULL)
}

plot_combined_coefficients <- function(fgr_combined, mers_term = "MeRS",
                                       cohort = NULL,
                                       plot_dir = NULL, fname = NULL) {
  coef_df <- extract_fgr_coefs(fgr_combined)
  coef_df$HR      <- exp(coef_df$estimate)
  coef_df$HR.low  <- exp(coef_df$conf.low)
  coef_df$HR.high <- exp(coef_df$conf.high)
  coef_df$is_mers <- coef_df$term == mers_term
  
  coef_df <- coef_df[order(abs(coef_df$estimate)), ]
  coef_df$term <- factor(coef_df$term, levels = coef_df$term)
  
  p <- ggplot(coef_df, aes(x = HR, y = term, color = is_mers)) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey50") +
    geom_pointrange(aes(xmin = HR.low, xmax = HR.high), linewidth = 0.8, size = 0.7) +
    scale_x_log10() +
    scale_color_manual(values = c(`TRUE` = "#E1A93E", `FALSE` = "black"), guide = "none") +
    labs(title = sprintf("%sCombined model: subdistribution hazard ratios",
                         if (!is.null(cohort)) paste0(cohort, ": ") else ""),
         x = "Subdistribution HR (log scale, 95% CI)", y = NULL) +
    theme_minimal(base_size = 13) +
    theme(panel.grid.minor = element_blank())
  
  if (!is.null(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
    if (is.null(fname)) fname <- "combined_model_coefficients"
    ggsave(file.path(plot_dir, paste0(fname, ".pdf")), p,
           width = 6, height = 0.5 * nrow(coef_df) + 1.5)
  }
  
  print(p)
  invisible(coef_df)
}

plot_combined_coefficients(models$FGR_COMBINED, cohort = COHORT_NAME,
                           plot_dir = current_output_dir)


cat("\nCompleted full test-set analysis.\n")
