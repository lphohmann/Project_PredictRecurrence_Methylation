#!/usr/bin/env Rscript
################################################################################
# Fine-Gray Model Test Set Analysis
# Author: Lennart Hohmann
################################################################################
setwd("~/PhD_Workspace/PredictRecurrence/")

library(cmprsk)
library(riskRegression)
library(prodlim)
library(dplyr)

source("./src/finegray_functions.R")

################################################################################
# INPUT / OUTPUT
################################################################################
SCRIPT_NAME  <- "finegray_TestSet_Analysis"
COHORT_NAME  <- "ERpHER2n"
EVAL_TIMES   <- 1:10

INFILE_PREDICTIONS <- "./output/FineGray/ERpHER2n/TestSet/testset_predictions.RData"
INFILE_DEPLOY      <- "./output/FineGray/ERpHER2n/deployment_object.RData"
current_output_dir <- "./output/FineGray/ERpHER2n/TestSet/"

################################################################################
# RUN INFO
################################################################################
start_time <- Sys.time()
cat(paste(rep("=", 80), collapse = ""), "\n")
cat(sprintf("%s\n", toupper(SCRIPT_NAME)))
cat(sprintf("Started:  %s\n", start_time))
cat(sprintf("Cohort:   %s\n", COHORT_NAME))
cat(paste(rep("=", 80), collapse = ""), "\n\n")

################################################################################
# LOAD
################################################################################
load(INFILE_PREDICTIONS)  # fgr_data_test, clinical_test
load(INFILE_DEPLOY)       # deployment_object — needed for Score() model objects

# then all your downstream sections follow as-is:
# - cross tabulation
# - Score()
# - all plots


################################################################################
# ADD RISK GROUPS TO CLINICAL TEST DATA
################################################################################
cat("\n========== ADDING RISK GROUPS TO CLINICAL DATA ==========\n")

for (t in c(5, 10)) {
  clinical_test[, paste0("group_mrs_",  t, "y")] <- fgr_data_test[clinical_test$Sample, paste0("group_mrs_",  t, "y")]
  clinical_test[, paste0("group_clin_", t, "y")] <- fgr_data_test[clinical_test$Sample, paste0("group_clin_", t, "y")]
}

cat("Added columns:\n")
cat(paste(" ", grep("group_", colnames(clinical_test), value = TRUE), collapse = "\n"), "\n")
save(clinical_test, file = file.path(current_output_dir, "clinical_test_with_riskgroups.RData"))

################################################################################
# CROSS-TABULATION: MRS vs CLINICAL RISK GROUP AGREEMENT
################################################################################
cat("\n========== RISK GROUP CONCORDANCE ==========\n")
pdf(file.path(current_output_dir, "confusion_matrices.pdf"), width = 10, height = 5)
par(mfrow = c(1, 2))

for (t in c(5, 10)) {
  
  mrs_groups  <- factor(fgr_data_test[[paste0("group_mrs_",  t, "y")]], levels = c("High risk", "Low risk"))
  clin_groups <- factor(fgr_data_test[[paste0("group_clin_", t, "y")]], levels = c("High risk", "Low risk"))
  ctab        <- table(MRS = mrs_groups, Clinical = clin_groups)
  n_total     <- sum(ctab)
  n_agree     <- ctab["High risk", "High risk"] + ctab["Low risk", "Low risk"]
  p_chance    <- sum(rowSums(ctab)/n_total * colSums(ctab)/n_total)
  kappa       <- (n_agree/n_total - p_chance) / (1 - p_chance)
  pct_tab     <- prop.table(ctab) * 100
  
  cell_cols <- matrix(nrow = 2, ncol = 2)
  cell_cols[1,1] <- adjustcolor("steelblue", alpha.f = pct_tab[1,1]/100 + 0.15)
  cell_cols[2,2] <- adjustcolor("steelblue", alpha.f = pct_tab[2,2]/100 + 0.15)
  cell_cols[1,2] <- adjustcolor("tomato",    alpha.f = pct_tab[1,2]/100 + 0.15)
  cell_cols[2,1] <- adjustcolor("tomato",    alpha.f = pct_tab[2,1]/100 + 0.15)
  
  plot(NULL, xlim = c(0,1), ylim = c(0,1), xaxt = "n", yaxt = "n",
       xlab = "", ylab = "", bty = "n",
       main = sprintf("Risk group agreement | Year %d\nAgreement = %d/%d | Kappa = %.3f",
                      t, n_agree, n_total, kappa))
  
  for (row in 1:2) {
    for (col in 1:2) {
      x_lo <- if (col == 1) 0.15 else 0.50
      x_hi <- if (col == 1) 0.50 else 0.85
      y_lo <- if (row == 1) 0.50 else 0.15
      y_hi <- if (row == 1) 0.85 else 0.50
      rect(x_lo, y_lo, x_hi, y_hi, col = cell_cols[row, col], border = "white", lwd = 2)
      text((x_lo + x_hi)/2, (y_lo + y_hi)/2,
           labels = ctab[row, col], cex = 1.6, font = 2)
    }
  }
  
  text(c(0.325, 0.675), 0.92, c("High risk", "Low risk"), cex = 0.95, font = 2)
  text(0.5, 0.98, "Clinical model", cex = 1.0, font = 2)
  text(0.08, c(0.675, 0.325), c("High risk", "Low risk"), cex = 0.95, font = 2, srt = 90)
  text(0.02, 0.5, "MRS model", cex = 1.0, font = 2, srt = 90)
}

dev.off()

################################################################################
# EVALUATE MODEL PERFORMANCE ON TEST SET
################################################################################
cat("\n========== MODEL PERFORMANCE EVALUATION ==========\n")

# Score() needs the outcome and predictions on the test set.
# We pass the fitted model objects directly — riskRegression calls predictRisk
# internally using the newdata argument.
score_test <- Score(
  list("MRS"      = deployment_object$mrs_model$model,
       "Clinical" = deployment_object$clin_model$model,
       "Combined" = deployment_object$combined_model$model),
  formula  = Hist(time_to_CompRisk_event, CompRisk_event_coded) ~ 1,
  data     = fgr_data_test,
  cause    = 1,
  times    = EVAL_TIMES,
  metrics  = c("auc", "brier"),
  summary  = "ibs",
  se.fit   = FALSE,
  null.model = TRUE,
  cens.model = "cox"
)

auc_mrs  <- score_test$AUC$score[model == "MRS"]
auc_clin <- score_test$AUC$score[model == "Clinical"]
auc_comb <- score_test$AUC$score[model == "Combined"]

brier_mrs  <- score_test$Brier$score[model == "MRS"]
brier_clin <- score_test$Brier$score[model == "Clinical"]
brier_comb <- score_test$Brier$score[model == "Combined"]

perf_table <- data.frame(
  time       = auc_mrs$times,
  auc_mrs    = round(auc_mrs$AUC,    3),
  auc_clin   = round(auc_clin$AUC,   3),
  auc_comb   = round(auc_comb$AUC,   3),
  brier_mrs  = round(brier_mrs$Brier,  3),
  brier_clin = round(brier_clin$Brier, 3),
  brier_comb = round(brier_comb$Brier, 3)
)
cat("\nPerformance summary across timepoints:\n")
print(perf_table)

ibs_mrs  <- brier_mrs[times  == max(times), IBS]
ibs_clin <- brier_clin[times == max(times), IBS]
ibs_comb <- brier_comb[times == max(times), IBS]
cat(sprintf("\nIBS | MRS: %.3f | Clinical: %.3f | Combined: %.3f\n", ibs_mrs, ibs_clin, ibs_comb))

################################################################################
# PLOT: TEST-SET AUC(t) WITH CV-LIKE AESTHETICS
################################################################################
cat("\n========== PLOTTING AUC(t) ==========\n")

# Collect AUC results into one long data frame
auc_df <- rbind(
  data.frame(model = "MRS",      time = auc_mrs$times,  auc = auc_mrs$AUC),
  data.frame(model = "Clinical", time = auc_clin$times, auc = auc_clin$AUC),
  data.frame(model = "Combined", time = auc_comb$times, auc = auc_comb$AUC)
)

model_colors <- c(
  "MRS"      = "#2166AC",
  "Clinical" = "#B2182B",
  "Combined" = "#1B9E77"
)

model_linetypes <- c(
  "MRS"      = 1,
  "Clinical" = 2,
  "Combined" = 3
)

model_shapes <- c(
  "MRS"      = 16,
  "Clinical" = 17,
  "Combined" = 15
)

p_auc_test <- ggplot(auc_df, aes(x = time, y = auc, color = model)) +
  geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray40", alpha = 0.7) +
  geom_line(linewidth = 1.2) +
  geom_point(size = 2.5) +
  scale_x_continuous(
    breaks = sort(unique(auc_df$time)),
    limits = c(min(auc_df$time), max(auc_df$time))
  ) +
  scale_y_continuous(
    limits = c(0.0, 1.0),
    breaks = seq(0.0, 1.0, 0.1)
  ) +
  scale_color_manual(values = model_colors) +
  labs(
    title    = paste0(COHORT_NAME, ": Time-Dependent Discrimination"),
    subtitle = sprintf("Test set across %d-year follow-up", max(auc_df$time)),
    x        = "Time Since Diagnosis (years)",
    y        = "Time-dependent AUC",
    color    = "Model"
  ) +
  get_publication_theme() +
  theme(
    legend.position = "top"
  )

print(p_auc_test)

ggsave(file.path(current_output_dir, "auc_timepoints_testset.pdf"),
       p_auc_test, width = 8, height = 5)
ggsave(file.path(current_output_dir, "auc_timepoints_testset.png"),
       p_auc_test, width = 8, height = 5, dpi = 300)

cat("  Saved: auc_timepoints_testset.pdf/.png\n")

################################################################################
# OVERALL C-INDEX (Wolbers, evaluated at max follow-up — analogous to IBS)
################################################################################
cat("\n========== OVERALL C-INDEX (WOLBERS, tau = max follow-up) ==========\n")

tau <- max(EVAL_TIMES)   # e.g. 10 — same horizon you use for IBS

cindex_overall <- pec::cindex(
  object   = list("MRS"      = deployment_object$mrs_model$model,
                  "Clinical" = deployment_object$clin_model$model,
                  "Combined" = deployment_object$combined_model$model),
  formula    = Hist(time_to_CompRisk_event, CompRisk_event_coded) ~ 1,
  data       = fgr_data_test,
  cause      = 1,
  cens.model = "cox",
  eval.times = tau,
  pred.times = tau
)

cindex_summary <- data.frame(
  model  = c("MRS", "Clinical", "Combined"),
  cindex = round(c(cindex_overall$AppCindex$MRS,
                   cindex_overall$AppCindex$Clinical,
                   cindex_overall$AppCindex$Combined), 3)
)
cat("\nOverall C-index (tau = %d years):\n")
print(cindex_summary)

################################################################################
# CALIBRATION: OBSERVED vs EXPECTED RISK (O/E RATIO)
################################################################################
cat("\n========== CALIBRATION: O/E RATIO ==========\n")

library(prodlim)

# ---- 1. Observed cumulative incidence (Aalen-Johansen) at each horizon ----
# This is the same estimator you already use for your CIF plots (cuminc()) --
# it's the "ground truth" risk in the test set, correctly accounting for the
# competing event (death without recurrence) instead of just 1-KM.
overall_fit <- prodlim(Hist(time_to_CompRisk_event, CompRisk_event_coded) ~ 1,
                       data = fgr_data_test)

observed_CIF <- setNames(
  sapply(c(5, 10), function(t) predict(overall_fit, cause = 1, times = t, type = "cuminc")),
  paste0("year", c(5, 10))
)
cat("Observed cumulative incidence (Aalen-Johansen):\n")
print(observed_CIF)

# ---- 2. Expected risk = mean model-predicted risk at each horizon ----
# predictRisk() extracts each patient's predicted cumulative incidence from
# the fitted Fine-Gray model -- the same function Score() calls internally,
# so this is guaranteed consistent with your AUC/Brier numbers.
oe_list <- list()

for (t in c(5, 10)) {
  
  pred_mrs  <- predictRisk(deployment_object$mrs_model$model,      newdata = fgr_data_test, times = t, cause = 1)
  pred_clin <- predictRisk(deployment_object$clin_model$model,     newdata = fgr_data_test, times = t, cause = 1)
  pred_comb <- predictRisk(deployment_object$combined_model$model, newdata = fgr_data_test, times = t, cause = 1)
  
  obs_t <- observed_CIF[[paste0("year", t)]]
  
  oe_list[[as.character(t)]] <- data.frame(
    time          = t,
    observed      = round(obs_t, 3),
    expected_mrs  = round(mean(pred_mrs,  na.rm = TRUE), 3),
    expected_clin = round(mean(pred_clin, na.rm = TRUE), 3),
    expected_comb = round(mean(pred_comb, na.rm = TRUE), 3),
    OE_mrs        = round(obs_t / mean(pred_mrs,  na.rm = TRUE), 3),
    OE_clin       = round(obs_t / mean(pred_clin, na.rm = TRUE), 3),
    OE_comb       = round(obs_t / mean(pred_comb, na.rm = TRUE), 3)
  )
}

oe_table <- do.call(rbind, oe_list)
cat("\nObserved/Expected (O/E) ratios -- OE < 1: model overestimates risk | OE > 1: underestimates:\n")
print(oe_table)

################################################################################
# CALIBRATION PLOTS (Aalen-Johansen-based, smoothed)
################################################################################
cat("\n========== CALIBRATION PLOTS ==========\n")

pdf(file.path(current_output_dir, "calibration_plots.pdf"), width = 10, height = 5)

for (t in c(5, 10)) {
  
  score_cal <- Score(
    list("MRS"      = deployment_object$mrs_model$model,
         "Clinical" = deployment_object$clin_model$model,
         "Combined" = deployment_object$combined_model$model),
    formula = Hist(time_to_CompRisk_event, CompRisk_event_coded) ~ 1,
    data    = fgr_data_test,
    cause   = 1,
    times   = t,
    plots   = "calibration",
    metrics = NULL      # skip AUC/Brier here -- you already computed those separately
  )
  
  # plotCalibration(
  #   score_cal,
  #   times       = t,
  #   cens.method = "local",   # Aalen-Johansen-based smoothing -- correct for competing risks
  #   round       = 2,
  #   main        = sprintf("Calibration | Year %d", t)
  # )
  
  plotCalibration(
    score_cal,
    times          = t,
    ylim = c(0,0.5),
    cens.method    = "local",
    round          = 2
    ,rug            = TRUE,             # adds tick marks showing where predictions actually fall
  )
  title(main = sprintf("Calibration | Year %d", t))
}

dev.off()
cat("  Saved: calibration_plots.pdf\n")

# rug looks sparse
# How many test-set patients actually got a usable prediction from each model?
for (model_name in c("mrs", "clin", "comb")) {
  fit_obj <- switch(model_name,
                    mrs  = deployment_object$mrs_model$model,
                    clin = deployment_object$clin_model$model,
                    comb = deployment_object$combined_model$model
  )
  pred_risk <- predictRisk(fit_obj, newdata = fgr_data_test, times = 5, cause = 1)
  cat(sprintf("%s: %d total, %d NA, %d usable\n",
              model_name, length(pred_risk), sum(is.na(pred_risk)), sum(!is.na(pred_risk))))
}
cat(sprintf("Total test set N: %d\n", nrow(fgr_data_test)))

pred_risk_5y <- predictRisk(deployment_object$mrs_model$model, newdata = fgr_data_test, times = 5, cause = 1)
cat(sprintf("N = %d, unique predicted risk values = %d\n",
            length(pred_risk_5y), length(unique(round(pred_risk_5y, 3)))))
hist(pred_risk_5y, breaks = 30, main = "Distribution of predicted 5-year risk", xlab = "Predicted risk")


plotCalibration(
  score_cal,
  models           = "MRS",     # bars only supports one model at a time
  times            = t,
  method           = "quantile",
  bars             = TRUE,
  q                = 10,
  show.frequencies = TRUE
)

################################################################################
# CALIBRATION INTERCEPT AND SLOPE (PSEUDO-OBSERVATIONS)
################################################################################
cat("\n========== CALIBRATION INTERCEPT / SLOPE ==========\n")

library(pseudo)    # pseudoci() -- pseudo-observations for the CIF
library(geepack)    # geese() -- GEE fit with cloglog link

cloglog <- function(p) log(-log(1 - p))   # complementary log-log transform

calib_list <- list()

for (t in c(5, 10)) {
  
  # ---- 1. Pseudo-observations for the cumulative incidence at time t ----
  # For each patient, this is (roughly) "what would the overall Aalen-Johansen
  # CIF at time t look like if this patient were left out" -- it gives every
  # patient a continuous proxy outcome, even the censored ones, so they can
  # be regressed on like an ordinary continuous response.
  pseudo_obj <- pseudoci(
    time  = fgr_data_test$time_to_CompRisk_event,
    event = fgr_data_test$CompRisk_event_coded,
    tmax  = t
  )
  pseudo_vals <- pseudo_obj$pseudo$cause1[, 1]   # cause = 1 (recurrence), single time column
  
  for (model_name in c("mrs", "clin", "comb")) {
    
    fit_obj <- switch(model_name,
                      mrs  = deployment_object$mrs_model$model,
                      clin = deployment_object$clin_model$model,
                      comb = deployment_object$combined_model$model
    )
    
    pred_risk <- predictRisk(fit_obj, newdata = fgr_data_test, times = t, cause = 1)
    cll_pred  <- cloglog(pred_risk)
    
    df_calib <- data.frame(pseudo = pseudo_vals, cll_pred = cll_pred,
                           id = seq_len(nrow(fgr_data_test)))
    
    # ---- 2. Calibration slope: cloglog(observed) = alpha + beta * cloglog(predicted) ----
    slope_fit <- geese(pseudo ~ cll_pred, data = df_calib,
                       family = gaussian, mean.link = "cloglog",
                       corstr = "independence", jack = TRUE, id = id)
    
    # ---- 3. Calibration intercept: beta fixed at 1 via offset ----
    intercept_fit <- geese(pseudo ~ offset(cll_pred), data = df_calib,
                           family = gaussian, mean.link = "cloglog",
                           corstr = "independence", jack = TRUE, id = id)
    
    slope_summary     <- summary(slope_fit)$mean
    intercept_summary <- summary(intercept_fit)$mean
    
    calib_list[[paste(model_name, t, sep = "_")]] <- data.frame(
      model              = model_name,
      time               = t,
      calib_intercept    = round(intercept_summary["offset(cll_pred)" == rownames(intercept_summary) | TRUE, ][1, "estimate"], 3),
      calib_intercept_se = round(intercept_summary[1, "san.se"], 3),
      calib_slope        = round(slope_summary["cll_pred", "estimate"], 3),
      calib_slope_se     = round(slope_summary["cll_pred", "san.se"], 3)
    )
  }
}

calib_table <- do.call(rbind, calib_list)
rownames(calib_table) <- NULL
cat("\nCalibration intercept and slope (pseudo-observations, cloglog scale):\n")
print(calib_table)

cat("\nInterpretation:\n")
cat("  Intercept ~ 0: calibration-in-the-large is good | <0: model over-predicts on average | >0: under-predicts\n")
cat("  Slope ~ 1: appropriate spread | <1: predictions too extreme (overfit) | >1: predictions too homogeneous\n")


# test set vs train

outer_fold_results <- loadRData("./output/FineGray/ERpHER2n/outer_fold_results.RData")
outer_fold_results$aggregated_perf_results$FGR_MRS$summary
outer_fold_results$aggregated_perf_results$FGR_CLIN




################################################################################
# DIAGNOSTIC 1: EVENT COUNTS PER YEAR IN TEST SET
################################################################################
cat("\n========== EVENT COUNTS BY YEAR (TEST SET) ==========\n")

# For each year, how many *cumulative* recurrences (cause 1) and competing
# deaths (cause 2) have occurred by that point, and how many are still at
# risk (neither event yet, not censored earlier)? This tells you exactly how
# much information the AUC(t) estimator has to work with at each timepoint.
event_counts <- data.frame(
  year = EVAL_TIMES,
  cum_recurrences   = sapply(EVAL_TIMES, function(t)
    sum(fgr_data_test$CompRisk_event_coded == 1 & fgr_data_test$time_to_CompRisk_event <= t)),
  cum_competing     = sapply(EVAL_TIMES, function(t)
    sum(fgr_data_test$CompRisk_event_coded == 2 & fgr_data_test$time_to_CompRisk_event <= t)),
  still_at_risk     = sapply(EVAL_TIMES, function(t)
    sum(fgr_data_test$time_to_CompRisk_event > t))
)

# Recurrences occurring specifically WITHIN each year (not cumulative) --
# this is the number that most directly drives AUC(t)'s stability at that year
event_counts$recurrences_in_year <- c(event_counts$cum_recurrences[1],
                                      diff(event_counts$cum_recurrences))

cat("\n")
print(event_counts)
cat("\nNote: AUC(t) at a given year compares patients with a recurrence by that\n")
cat("year against patients recurrence-free/competing-event/still at risk. Years\n")
cat("with very few cumulative recurrences (small 'cum_recurrences' column) will\n")
cat("have a highly unstable AUC(t) estimate regardless of true model quality.\n")

################################################################################
# DIAGNOSTIC 2: AUC(t) WITH CONFIDENCE INTERVALS
################################################################################
cat("\n========== AUC(t) WITH CONFIDENCE BANDS ==========\n")

score_test_ci <- Score(
  list("MRS"      = deployment_object$mrs_model$model,
       "Clinical" = deployment_object$clin_model$model,
       "Combined" = deployment_object$combined_model$model),
  formula    = Hist(time_to_CompRisk_event, CompRisk_event_coded) ~ 1,
  data       = fgr_data_test,
  cause      = 1,
  times      = EVAL_TIMES,
  metrics    = "auc",
  se.fit     = TRUE,        # <-- the key change: get influence-function-based CIs
  null.model = FALSE,
  cens.model = "cox"
)

auc_ci_df <- score_test_ci$AUC$score  # has columns: model, times, AUC, se, lower, upper

# Merge in event counts so the plot can show both together
auc_ci_df <- merge(auc_ci_df, event_counts, by.x = "times", by.y = "year")

pdf(file.path(current_output_dir, "auc_timepoints_with_CI.pdf"), width = 9, height = 7)
par(mfrow = c(2, 1), mar = c(2, 4, 3, 1))

# ---- Top panel: AUC(t) curves with CI ribbons ----
plot(NULL, xlim = c(min(EVAL_TIMES), max(EVAL_TIMES)), ylim = c(0, 1),
     xlab = "", ylab = "AUC", xaxt = "n",
     main = sprintf("Time-dependent AUC with 95%% CI -- %s test set", COHORT_NAME))
axis(1, at = EVAL_TIMES)
abline(h = 0.5, lty = 3, col = "grey50")

model_cols <- c("MRS" = "steelblue", "Clinical" = "tomato", "Combined" = "forestgreen")

for (m in names(model_cols)) {
  sub <- auc_ci_df[auc_ci_df$model == m, ]
  sub <- sub[order(sub$times), ]
  polygon(c(sub$times, rev(sub$times)), c(sub$lower, rev(sub$upper)),
          col = adjustcolor(model_cols[m], alpha.f = 0.15), border = NA)
  lines(sub$times, sub$AUC, col = model_cols[m], lwd = 2)
  points(sub$times, sub$AUC, col = model_cols[m], pch = 16)
}
legend("bottomright", legend = names(model_cols), col = model_cols, lwd = 2, bty = "n")

# ---- Bottom panel: recurrences-in-year, aligned on the same x-axis ----
barplot(event_counts$recurrences_in_year, names.arg = event_counts$year,
        col = "grey70", border = NA,
        xlab = "Time (years)", ylab = "Recurrences within year",
        main = "Number of recurrences occurring in each year (test set)")

dev.off()
cat("  Saved: auc_timepoints_with_CI.pdf\n")

cat("\nAUC(t) with CIs by model:\n")
print(auc_ci_df[, c("times", "model", "AUC", "lower", "upper", "cum_recurrences")])

################################################################################
# PLOT: CUMULATIVE INCIDENCE BY RISK GROUP (year 5 and year 10)
################################################################################
cat("\n========== PLOTTING CIF BY RISK GROUP ==========\n")

pdf(file.path(current_output_dir, "cif_risk_groups.pdf"), width = 10, height = 8)
par(mfrow = c(2, 2))  # 2 models x 2 timepoints
for (model_name in c("mrs", "clin")) {
  for (t in c(5, 10)) {
    
    group_col <- paste0("group_", model_name, "_", t, "y")
    
    # Skip if this timepoint wasn't evaluated (e.g. TNBC only goes to 5 years)
    if (!group_col %in% colnames(fgr_data_test)) {
      cat(sprintf("Skipping %s year %d (not in EVAL_TIMES)\n", model_name, t))
      next
    }
    
    counts <- table(factor(fgr_data_test[[group_col]],
                           levels = c("High risk", "Low risk")))
    
    ci <- cuminc(
      ftime   = fgr_data_test$time_to_CompRisk_event,
      fstatus = fgr_data_test$CompRisk_event_coded,
      group   = fgr_data_test[[group_col]]
    )
    
    # Rename curves to include n per group
    names(ci)[1:2] <- c(
      sprintf("High risk (n=%d)", counts["High risk"]),
      sprintf("Low risk  (n=%d)", counts["Low risk"])
    )
    
    plot(ci[1:2],
         col  = c("red", "steelblue"),
         lty  = 1:2,
         lwd  = 2,
         xlab = "Time (years)",
         ylab = "Cumulative incidence",
         main = sprintf("%s model | Risk groups at year %d",
                        ifelse(model_name == "mrs", "MRS", "Clinical"), t))
    abline(v = t, lty = 3, col = "grey50")  # reference line at cutoff year
  }
}

dev.off()
cat("  Saved: cif_risk_groups.pdf\n")



################################################################################
# PLOT: CUMULATIVE INCIDENCE BY RISK GROUP (year 5 and year 10) -- ALL 3 MODELS
################################################################################
# If you haven't already added combined-model risk groups to fgr_data_test:


cat("\n========== PLOTTING CIF BY RISK GROUP ==========\n")

pdf(file.path(current_output_dir, "cif_risk_groups.pdf"), width = 10, height = 12)
par(mfrow = c(3, 2))  # 3 models x 2 timepoints

model_labels <- c(mrs = "MRS", clin = "Clinical", combined = "Combined")

for (model_name in c("mrs", "clin", "combined")) {
  for (t in c(5, 10)) {
    
    group_col <- paste0("group_", model_name, "_", t, "y")
    
    # Skip if this timepoint/model combination isn't available
    if (!group_col %in% colnames(fgr_data_test)) {
      cat(sprintf("Skipping %s year %d (column %s not found)\n", model_name, t, group_col))
      plot.new()   # keep an empty panel so the grid layout doesn't shift
      next
    }
    
    counts <- table(factor(fgr_data_test[[group_col]],
                           levels = c("High risk", "Low risk")))
    
    ci <- cuminc(
      ftime   = fgr_data_test$time_to_CompRisk_event,
      fstatus = fgr_data_test$CompRisk_event_coded,
      group   = fgr_data_test[[group_col]]
    )
    
    names(ci)[1:2] <- c(
      sprintf("High risk (n=%d)", counts["High risk"]),
      sprintf("Low risk  (n=%d)", counts["Low risk"])
    )
    
    plot(ci[1:2],
         col  = c("red", "steelblue"),
         lty  = 1:2,
         lwd  = 2,
         xlab = "Time (years)",
         ylab = "Cumulative incidence",
         main = sprintf("%s model | Risk groups at year %d",
                        model_labels[model_name], t))
    abline(v = t, lty = 3, col = "grey50")
  }
}

dev.off()
cat("  Saved: cif_risk_groups.pdf\n")


################################################################################
# PLOT: CUMULATIVE INCIDENCE BY RISK GROUP -- ROWS = TIMEPOINTS, COLS = MODELS
################################################################################
cat("\n========== PLOTTING CIF BY RISK GROUP ==========\n")

pdf(file.path(current_output_dir, "cif_risk_groups.pdf"), width = 10, height = 7)
par(mfrow = c(2, 3), mar = c(4, 4, 3, 1), oma = c(0, 0, 2, 0))

model_order  <- c("clin", "mrs", "combined")
model_labels <- c(clin = "Clinical", mrs = "MRS", combined = "Combined")

# ---- Determine a shared y-axis max across all panels first ----
# (so all six panels are on the same scale -- otherwise a visually "flatter"
# curve in one panel might just be a smaller y-axis range, not lower risk)
y_max <- 0
for (t in c(5, 10)) {
  for (model_name in model_order) {
    group_col <- paste0("group_", model_name, "_", t, "y")
    if (!group_col %in% colnames(fgr_data_test)) next
    ci_tmp <- cuminc(ftime = fgr_data_test$time_to_CompRisk_event,
                     fstatus = fgr_data_test$CompRisk_event_coded,
                     group = fgr_data_test[[group_col]])
    y_max <- max(y_max, sapply(ci_tmp[1:2], function(x) max(x$est, na.rm = TRUE)))
  }
}
y_max <- ceiling(y_max * 10) / 10   # round up to nearest 0.1 for a clean axis

# ---- Main plotting loop: timepoint outer, model inner ----
for (t in c(5, 10)) {
  for (model_name in model_order) {
    
    group_col <- paste0("group_", model_name, "_", t, "y")
    
    if (!group_col %in% colnames(fgr_data_test)) {
      cat(sprintf("Skipping %s year %d (column %s not found)\n", model_name, t, group_col))
      plot.new()
      next
    }
    
    counts <- table(factor(fgr_data_test[[group_col]],
                           levels = c("High risk", "Low risk")))
    
    ci <- cuminc(
      ftime   = fgr_data_test$time_to_CompRisk_event,
      fstatus = fgr_data_test$CompRisk_event_coded,
      group   = fgr_data_test[[group_col]]
    )
    
    names(ci)[1:2] <- c(
      sprintf("High (n=%d)", counts["High risk"]),
      sprintf("Low  (n=%d)", counts["Low risk"])
    )
    
    plot(ci[1:2],
         col   = c("#B2182B", "#2166AC"),
         lty   = 1:2,
         lwd   = 2,
         xlab  = "Time (years)",
         ylab  = if (model_name == model_order[1]) "Cumulative incidence" else "",
         ylim  = c(0, y_max),
         main  = model_labels[model_name],
         cex.main = 1.1)
    abline(v = t, lty = 3, col = "grey50")
    #legend("topleft", legend = names(ci)[1:2], col = c("#B2182B", "#2166AC"),
    #       lty = 1:2, lwd = 2, bty = "n", cex = 0.75)
  }
}

mtext("Cumulative incidence of recurrence by risk group",
      outer = TRUE, cex = 1.1, font = 2)

dev.off()
cat("  Saved: cif_risk_groups.pdf\n")


################################################################################
# PLOT: CUMULATIVE INCIDENCE BY RISK GROUP + AT-RISK TABLE
# Rows = timepoints (5y, 10y), Columns = models (Clinical, MRS, Combined)
################################################################################
cat("\n========== PLOTTING CIF BY RISK GROUP (WITH AT-RISK TABLE) ==========\n")

pdf(file.path(current_output_dir, "cif_risk_groups.pdf"), width = 10, height = 9)

# 4 "row bands": [plots @5y] [risk table @5y] [plots @10y] [risk table @10y]
# each band has 3 columns (one per model) -- heights give plots more room than tables
layout(matrix(1:12, nrow = 4, byrow = TRUE), heights = c(3, 1, 3, 1))

model_order  <- c("clin", "mrs", "combined")
model_labels <- c(clin = "Clinical", mrs = "MRS", combined = "Combined")

# ---- Shared y-axis max across all panels (computed once, as before) ----
y_max <- 0
for (t in c(5, 10)) {
  for (model_name in model_order) {
    group_col <- paste0("group_", model_name, "_", t, "y")
    if (!group_col %in% colnames(fgr_data_test)) next
    ci_tmp <- cuminc(ftime = fgr_data_test$time_to_CompRisk_event,
                     fstatus = fgr_data_test$CompRisk_event_coded,
                     group = fgr_data_test[[group_col]])
    y_max <- max(y_max, sapply(ci_tmp[1:2], function(x) max(x$est, na.rm = TRUE)))
  }
}
y_max <- ceiling(y_max * 10) / 10

# ---- Helper: at-risk counts at each integer year for one group ----
# "At risk at year y" = number of patients whose follow-up time is still >= y
# (i.e. haven't yet had the primary event, competing event, or been censored)
at_risk_counts <- function(times, at_years) {
  sapply(at_years, function(y) sum(times >= y))
}

# ---- Main loop: for each timepoint, first draw the 3 CIF plots, then the 3 risk tables ----
for (t in c(5, 10)) {
  
  year_ticks <- 0:t   # 1-year steps instead of the previous 2-year default
  
  # -- Row of CIF plots --
  for (model_name in model_order) {
    
    group_col <- paste0("group_", model_name, "_", t, "y")
    
    par(mar = c(1, 4, 3, 1))
    
    if (!group_col %in% colnames(fgr_data_test)) {
      cat(sprintf("Skipping %s year %d (column %s not found)\n", model_name, t, group_col))
      plot.new()
      next
    }
    
    counts <- table(factor(fgr_data_test[[group_col]],
                           levels = c("High risk", "Low risk")))
    
    ci <- cuminc(
      ftime   = fgr_data_test$time_to_CompRisk_event,
      fstatus = fgr_data_test$CompRisk_event_coded,
      group   = fgr_data_test[[group_col]]
    )
    names(ci)[1:2] <- c(
      sprintf("High (n=%d)", counts["High risk"]),
      sprintf("Low  (n=%d)", counts["Low risk"])
    )
    
    plot(ci[1:2],
         col   = c("#B2182B", "#2166AC"),
         lty   = 1:2,
         lwd   = 2,
         xlim  = c(0, t),
         ylim  = c(0, y_max),
         xaxt  = "n",
         xlab  = "",
         ylab  = if (model_name == model_order[1]) "Cumulative incidence" else "",
         main  = sprintf("%s | Year %d", model_labels[model_name], t),
         cex.main = 1.05,
         wh    = c(0, -1))
    axis(1, at = year_ticks)
    #abline(v = t, lty = 3, col = "grey50")
    legend("topleft", legend = names(ci)[1:2], col = c("#B2182B", "#2166AC"),
           lty = 1:2, lwd = 2, bty = "n", cex = 0.75)
  }
  
  # -- Row of at-risk tables (same x-scale as the plots directly above) --
  for (model_name in model_order) {
    
    group_col <- paste0("group_", model_name, "_", t, "y")
    par(mar = c(2, 4, 0.5, 1))
    
    if (!group_col %in% colnames(fgr_data_test)) {
      plot.new()
      next
    }
    
    high_times <- fgr_data_test$time_to_CompRisk_event[fgr_data_test[[group_col]] == "High risk"]
    low_times  <- fgr_data_test$time_to_CompRisk_event[fgr_data_test[[group_col]] == "Low risk"]
    
    high_n <- at_risk_counts(high_times, year_ticks)
    low_n  <- at_risk_counts(low_times,  year_ticks)
    
    plot(0, type = "n", xlim = c(0, t), ylim = c(0, 1),
         axes = FALSE, xlab = "", ylab = "")
    text(year_ticks, rep(0.75, length(year_ticks)), labels = high_n,
         cex = 0.7, col = "#B2182B")
    text(year_ticks, rep(0.25, length(year_ticks)), labels = low_n,
         cex = 0.7, col = "#2166AC")
    text(-0.15 * t, 0.75, "High", cex = 0.7, col = "#B2182B", adj = 1, xpd = TRUE)
    text(-0.15 * t, 0.25, "Low",  cex = 0.7, col = "#2166AC", adj = 1, xpd = TRUE)
  }
}

dev.off()
cat("  Saved: cif_risk_groups.pdf\n")
################################################################################
# PLOT: KM BY COMBINED RISK GROUP OVERLAP
################################################################################

cat("\n========== PLOTTING KM BY COMBINED RISK GROUPS ==========\n")

library(survminer)

pdf(file.path(current_output_dir, "km_combined_riskgroups.pdf"), width = 8, height = 7, onefile = TRUE)

for (t in c(5, 10)) {
  
  clin_grp <- fgr_data_test[[paste0("group_clin_", t, "y")]]
  mrs_grp  <- fgr_data_test[[paste0("group_mrs_",  t, "y")]]
  
  # Clinical first, MRS second
  combined_group <- dplyr::case_when(
    clin_grp == "High risk" & mrs_grp == "High risk" ~ "High-High",
    clin_grp == "High risk" & mrs_grp == "Low risk"  ~ "High-Low",
    clin_grp == "Low risk"  & mrs_grp == "High risk" ~ "Low-High",
    clin_grp == "Low risk"  & mrs_grp == "Low risk"  ~ "Low-Low"
  )
  combined_group <- factor(combined_group,
                           levels = c("High-High", "High-Low", "Low-High", "Low-Low"))
  counts <- table(combined_group)
  
  km_df <- data.frame(
    os_time  = clinical_test[rownames(fgr_data_test), "OS_years"],
    os_event = clinical_test[rownames(fgr_data_test), "OS_event"],
    group    = combined_group
  )
  
  km_fit <- survfit(Surv(os_time, os_event) ~ group, data = km_df)
  
  p <- ggsurvplot(
    km_fit,
    data              = km_df,
    palette           = c("#b2182b", "#f4a582", "#92c5de", "#2166ac"),
    legend.labs       = sprintf("%s (n=%d)", names(counts), counts),
    legend.title      = "Clinical — MRS",
    title             = sprintf("KM — Clinical/MRS risk groups at year %d", t),
    xlab              = "Time (years)",
    ylab              = "Overall survival",
    conf.int          = FALSE,
    risk.table        = TRUE,
    risk.table.height = 0.25,
    ggtheme           = theme_classic()
  )
  
  print(p)
}

dev.off()
cat("  Saved: km_combined_riskgroups.pdf\n")

################################################################################
# COMPARE MODELS TO PROSIGNA ROR
################################################################################
cat("\n========== PROSIGNA ROR COMPARISON ==========\n")

ror.dat <- loadRData("./data/raw/SSP_ROR_data.RData")
ror.dat <- ror.dat[ror.dat$Follow.up.cohort == TRUE &
                     ror.dat$Sample %in% clinical_test$Sample,
                   c("Sample", "NCN.ROR.risk.cat",
                     "NCN.ROR.binary.risk.cat", "Size.mm",
                     "NCN.ROR.asT0", "NCN.ROR.asT1")]
ror.dat$NCN.ROR.comb <- ifelse(ror.dat$Size.mm <= 20,
                               ror.dat$NCN.ROR.asT0,
                               ror.dat$NCN.ROR.asT1)
ror.dat$ROR_group <- ifelse(ror.dat$NCN.ROR.binary.risk.cat == "High",
                            "High risk", "Low risk")
cat(sprintf("ROR samples available: %d\n", nrow(ror.dat)))

cat(sprintf("ROR high/low: %d/%d (NA: %d)\n",
            sum(ror.dat$ROR_group == "High risk", na.rm = TRUE),
            sum(ror.dat$ROR_group == "Low risk",  na.rm = TRUE),
            sum(is.na(ror.dat$ROR_group))))

pdf(file.path(current_output_dir, "confusion_matrices_ror.pdf"), width = 10, height = 5, onefile = TRUE)

for (t in c(5, 10)) {
  par(mfrow = c(1, 2))
  
  for (model_name in c("clin", "mrs")) {
    
    group_col  <- paste0("group_", model_name, "_", t, "y")
    
    # Align on shared samples
    shared <- intersect(ror.dat$Sample[!is.na(ror.dat$ROR_group)], rownames(fgr_data_test))
    cat(sprintf("\nYear %d | %s | shared samples with ROR: %d\n", t, model_name, length(shared)))
    
    model_groups <- factor(fgr_data_test[shared, group_col],
                           levels = c("High risk", "Low risk"))
    ror_groups   <- factor(ror.dat$ROR_group[match(shared, ror.dat$Sample)],
                           levels = c("High risk", "Low risk"))
    
    ctab     <- table(Model = model_groups, ROR = ror_groups)
    n_total  <- sum(ctab)
    n_agree  <- ctab["High risk", "High risk"] + ctab["Low risk", "Low risk"]
    
    p_chance <- sum(rowSums(ctab)/n_total * colSums(ctab)/n_total)
    kappa    <- (n_agree/n_total - p_chance) / (1 - p_chance)
    pct_tab  <- prop.table(ctab) * 100
    
    cell_cols <- matrix(nrow = 2, ncol = 2)
    cell_cols[1,1] <- adjustcolor("steelblue", alpha.f = pct_tab[1,1]/100 + 0.15)
    cell_cols[2,2] <- adjustcolor("steelblue", alpha.f = pct_tab[2,2]/100 + 0.15)
    cell_cols[1,2] <- adjustcolor("tomato",    alpha.f = pct_tab[1,2]/100 + 0.15)
    cell_cols[2,1] <- adjustcolor("tomato",    alpha.f = pct_tab[2,1]/100 + 0.15)
    
    plot(NULL, xlim = c(0,1), ylim = c(0,1), xaxt = "n", yaxt = "n",
         xlab = "", ylab = "", bty = "n",
         main = sprintf("%s vs ROR | Year %d\nAgreement = %d/%d | Kappa = %.3f",
                        ifelse(model_name == "mrs", "MRS", "Clinical"),
                        t, n_agree, n_total, kappa))
    
    for (row in 1:2) {
      for (col in 1:2) {
        x_lo <- if (col == 1) 0.15 else 0.50
        x_hi <- if (col == 1) 0.50 else 0.85
        y_lo <- if (row == 1) 0.50 else 0.15
        y_hi <- if (row == 1) 0.85 else 0.50
        rect(x_lo, y_lo, x_hi, y_hi, col = cell_cols[row, col], border = "white", lwd = 2)
        text((x_lo + x_hi)/2, (y_lo + y_hi)/2,
             labels = ctab[row, col], cex = 1.6, font = 2)
      }
    }
    
    text(c(0.325, 0.675), 0.92, c("High risk", "Low risk"), cex = 0.95, font = 2)
    text(0.5, 0.98, "ROR", cex = 1.0, font = 2)
    text(0.08, c(0.675, 0.325), c("High risk", "Low risk"), cex = 0.95, font = 2, srt = 90)
    text(0.02, 0.5, ifelse(model_name == "mrs", "MRS", "Clinical"),
         cex = 1.0, font = 2, srt = 90)
  }
}

dev.off()
cat("  Saved: confusion_matrices_ror.pdf\n")

################################################################################
# EVALUATE MODEL PERFORMANCE ON TEST SET
################################################################################
cat("\n========== MODEL PERFORMANCE EVALUATION ==========\n")

score_test <- Score(
  list("FGR_MRS"  = deployment_object$mrs_model$model,
       "FGR_CLIN" = deployment_object$clin_model$model,
       "FGR_COMBINED" = deployment_object$combined_model$model),
  formula    = Hist(time_to_CompRisk_event, CompRisk_event_coded) ~ 1,
  data       = fgr_data_test,
  cause      = 1,
  times      = EVAL_TIMES,
  metrics    = c("auc", "brier"),
  summary    = "ibs",
  null.model = FALSE,
  cens.model = "cox"
)

# Build performance table in exact same structure as fgr_performances in nCV
# so results are directly comparable
testset_performances <- list()

for (fgmodel in c("FGR_CLIN", "FGR_MRS","FGR_COMBINED")) {
  
  auc_model   <- score_test$AUC$score[model == fgmodel]
  brier_model <- score_test$Brier$score[model == fgmodel]
  eval_times  <- auc_model$times
  
  auc_cols   <- setNames(auc_model$AUC,     paste0("auc_",   eval_times, "yr"))
  brier_cols <- setNames(brier_model$Brier, paste0("brier_", eval_times, "yr"))
  
  fgr_perf <- data.frame(
    model      = fgmodel,
    mean_auc   = mean(auc_model$AUC, na.rm = TRUE),
    final_ibs  = brier_model[times == max(times), IBS],
    as.list(auc_cols),
    as.list(brier_cols)
  )
  fgr_perf[, -1] <- round(fgr_perf[, -1], 3)
  testset_performances <- append(testset_performances, list(fgr_perf))
}

testset_performances <- do.call(rbind, testset_performances)

cat("\nTest set performance (mirrors nCV fgr_performances structure):\n")
print(testset_performances)

# Print in same style as aggregate_cv_performance_threefg console output
# so you can visually compare side by side
cat("\n--- Per-timepoint AUC ---\n")
auc_cols <- grep("^auc_[0-9]", colnames(testset_performances), value = TRUE)
for (fgmodel in c("FGR_CLIN", "FGR_MRS","FGR_COMBINED")) {
  row <- testset_performances[testset_performances$model == fgmodel, ]
  cat(sprintf("\n%s\n", fgmodel))
  cat(sprintf("  mean_auc:  %.3f\n", row$mean_auc))
  cat(sprintf("  final_ibs: %.3f\n", row$final_ibs))
  cat("  AUC per timepoint:\n")
  for (col in auc_cols) {
    t <- gsub("auc_|yr", "", col)
    cat(sprintf("    Year %2s: %.3f\n", t, row[[col]]))
  }
}

################################################################################
# COMPARE TEST SET vs CV PERFORMANCE
################################################################################
cat("\n========== TEST SET vs CV COMPARISON ==========\n")

# Load CV results for comparison
load(file.path("./output/FineGray", COHORT_NAME, "outer_fold_results.RData"))

for (fgmodel in c("FGR_CLIN", "FGR_MRS","FGR_COMBINED")) {
  
  cv_perf <- aggregate_cv_performance_threefg(
    nCV_results$outer_fold_results,
    model_name = fgmodel,
    verbose    = FALSE
  )
  
  test_row <- testset_performances[testset_performances$model == fgmodel, ]
  cv_mean_auc <- cv_perf$summary[cv_perf$summary$metric == "mean_auc", ]
  cv_ibs      <- cv_perf$summary[cv_perf$summary$metric == "final_ibs", ]
  
  cat(sprintf("\n%s\n", fgmodel))
  cat(sprintf("  %-12s  CV: %.3f (95%% CI: %.3f-%.3f)  |  Test: %.3f\n",
              "mean_auc",
              cv_mean_auc$mean, cv_mean_auc$ci_lower, cv_mean_auc$ci_upper,
              test_row$mean_auc))
  cat(sprintf("  %-12s  CV: %.3f (95%% CI: %.3f-%.3f)  |  Test: %.3f\n",
              "final_ibs",
              cv_ibs$mean, cv_ibs$ci_lower, cv_ibs$ci_upper,
              test_row$final_ibs))
}


################################################################################
# SECTION: NESTED CV vs. INDEPENDENT TEST SET -- METRIC COMPARISON
################################################################################
cat("\n========== NESTED CV vs TEST SET COMPARISON ==========\n")

models_to_compare <- c("FGR_CLIN", "FGR_MRS", "FGR_COMBINED")
metrics_to_compare <- c("mean_auc", "final_ibs", "auc_5yr", "auc_10yr", "brier_5yr", "brier_10yr")

comparison_list <- list()

for (m in models_to_compare) {
  
  cv_summary <- outer_fold_results$aggregated_perf_results[[m]]$summary
  
  for (metric_name in metrics_to_compare) {
    
    cv_row <- cv_summary[cv_summary$metric == metric_name, ]
    if (nrow(cv_row) == 0) {
      cat(sprintf("Metric '%s' not found in CV summary for %s -- skipping\n", metric_name, m))
      next
    }
    
    # Extract matching test-set value from testset_performances
    test_row <- testset_performances[testset_performances$model == m, ]
    test_col <- switch(metric_name,
                       mean_auc  = "mean_auc",
                       final_ibs = "final_ibs",
                       auc_5yr   = "auc_5yr",
                       auc_10yr  = "auc_10yr",
                       brier_5yr = "brier_5yr",
                       brier_10yr= "brier_10yr")
    
    if (!test_col %in% colnames(test_row)) {
      cat(sprintf("Column '%s' not found in testset_performances -- skipping\n", test_col))
      next
    }
    
    test_val <- test_row[[test_col]]
    
    comparison_list[[paste(m, metric_name, sep = "_")]] <- data.frame(
      model         = m,
      metric        = metric_name,
      cv_mean       = round(cv_row$mean, 3),
      cv_ci_lower   = round(cv_row$ci_lower, 3),
      cv_ci_upper   = round(cv_row$ci_upper, 3),
      test_value    = round(test_val, 3),
      within_cv_ci  = test_val >= cv_row$ci_lower & test_val <= cv_row$ci_upper
    )
  }
}

comparison_table <- do.call(rbind, comparison_list)
rownames(comparison_table) <- NULL

cat("\nCV vs test-set comparison:\n")
print(comparison_table)

cat(sprintf("\n%d/%d test-set estimates fall within their CV 95%% CI\n",
            sum(comparison_table$within_cv_ci), nrow(comparison_table)))

################################################################################
# PLOT: CV CONFIDENCE INTERVALS WITH TEST-SET VALUE OVERLAID
################################################################################
cat("\n========== PLOTTING CV vs TEST COMPARISON ==========\n")

pdf(file.path(current_output_dir, "cv_vs_test_comparison.pdf"), width = 8, height = 10)

comparison_table$label <- paste(comparison_table$model, comparison_table$metric, sep = " | ")
comparison_table <- comparison_table[order(comparison_table$metric, comparison_table$model), ]
y_pos <- nrow(comparison_table):1

par(mar = c(4, 12, 3, 1))
plot(NULL, xlim = range(c(comparison_table$cv_ci_lower, comparison_table$cv_ci_upper, comparison_table$test_value)),
     ylim = c(0.5, nrow(comparison_table) + 0.5),
     yaxt = "n", ylab = "", xlab = "Metric value",
     main = "Nested CV (95% CI) vs. Test Set")
axis(2, at = y_pos, labels = comparison_table$label, las = 2, cex.axis = 0.7)

segments(comparison_table$cv_ci_lower, y_pos, comparison_table$cv_ci_upper, y_pos,
         col = "grey50", lwd = 2)
points(comparison_table$cv_mean, y_pos, pch = 16, col = "grey50", cex = 1.1)   # CV point estimate
points(comparison_table$test_value, y_pos, pch = 18, col = "tomato", cex = 1.4) # test-set value

legend("bottomright", legend = c("CV mean (95% CI)", "Test-set value"),
       pch = c(16, 18), col = c("grey50", "tomato"), bty = "n", cex = 0.8)

dev.off()
cat("  Saved: cv_vs_test_comparison.pdf\n")

################################################################################
# METAGENES FO BIOL ANNOTATION
################################################################################

### metagenes
mg.scores <- loadRData("./data/raw/Metagene_scores_All.RData")

clinical_test$R


###

################################################################################
# PLOT: KM (RFI) BY COMBINED RISK GROUP OVERLAP
################################################################################
cat("\n========== PLOTTING KM (RFI) BY COMBINED RISK GROUPS ==========\n")

pdf(file.path(current_output_dir, "km_combined_riskgroups_rfi.pdf"), width = 8, height = 7, onefile = TRUE)

for (t in c(5, 10)) {
  
  clin_grp <- fgr_data_test[[paste0("group_clin_", t, "y")]]
  mrs_grp  <- fgr_data_test[[paste0("group_mrs_",  t, "y")]]
  
  combined_group <- dplyr::case_when(
    clin_grp == "High risk" & mrs_grp == "High risk" ~ "High-High",
    clin_grp == "High risk" & mrs_grp == "Low risk"  ~ "High-Low",
    clin_grp == "Low risk"  & mrs_grp == "High risk" ~ "Low-High",
    clin_grp == "Low risk"  & mrs_grp == "Low risk"  ~ "Low-Low"
  )
  combined_group <- factor(combined_group,
                           levels = c("High-High", "High-Low", "Low-High", "Low-Low"))
  counts <- table(combined_group)
  
  km_df <- data.frame(
    rfi_time  = clinical_test[rownames(fgr_data_test), "RFi_years"],
    rfi_event = clinical_test[rownames(fgr_data_test), "RFi_event"],
    group     = combined_group
  )
  
  km_fit <- survfit(Surv(rfi_time, rfi_event) ~ group, data = km_df)
  
  p <- ggsurvplot(
    km_fit,
    data              = km_df,
    palette           = c("#b2182b", "#f4a582", "#92c5de", "#2166ac"),
    legend.labs       = sprintf("%s (n=%d)", names(counts), counts),
    legend.title      = "Clinical — MRS",
    title             = sprintf("KM (RFI) — Clinical/MRS risk groups at year %d", t),
    xlab              = "Time (years)",
    ylab              = "Recurrence-free interval",
    conf.int          = FALSE,
    risk.table        = TRUE,
    risk.table.height = 0.25,
    ggtheme           = theme_classic()
  )
  
  print(p)
}

dev.off()
cat("  Saved: km_combined_riskgroups_rfi.pdf\n")
