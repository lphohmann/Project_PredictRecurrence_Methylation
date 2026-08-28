################################################################################
#
# FINE-GRAY COMPETING RISKS ANALYSIS - PLOTTING & EVALUATION FUNCTIONS
#
# Purpose: Plotting and performance-evaluation helpers for the Fine-Gray
#          competing-risks pipeline -- test-set performance metrics,
#          calibration, cumulative-incidence and Kaplan-Meier plots, risk-group
#          agreement/classification, correlation, and multivariable Cox forest
#          plots. Sourced by 5_FinalModel_Testset_Plots.R (and by the nested-CV
#          summary script, for the CoxNet stability heatmap).
#
# NOTE: this file previously carried a table of contents for a *different*
# script (data loading, feature selection, elastic net, penalized Fine-Gray
# model fitting) -- none of those functions are actually defined here. The
# TOC below has been corrected to match what this file contains.
#
################################################################################

################################################################################
# TABLE OF CONTENTS
################################################################################
#
# 1.  SHARED PLOTTING THEME
#     - get_publication_theme()
#
# 2.  FEATURE-SELECTION STABILITY (nested CV diagnostic)
#     - plot_coxnet_stability_heatmap()
#
# 3.  TEST-SET PERFORMANCE: COMPUTATION AND TABLES
#     - quiet_cindex()
#     - compute_testset_performance()
#     - make_performance_table()
#     - compare_cv_vs_testset()
#
# 4.  TIME-DEPENDENT PERFORMANCE CURVES
#     - plot_time_dependent_auc()
#     - plot_time_dependent_brier()
#     - compute_event_counts_by_year()
#     - plot_auc_with_events()
#
# 5.  CALIBRATION
#     - plot_calibration_stratos()
#
# 6.  CUMULATIVE INCIDENCE (CIF) PLOTS
#     - plot_risk_group_cif()
#     - plot_cif_grid_with_risktable()
#     - plot_cif_combined_groups()
#
# 7.  GRAY'S TEST P-VALUES
#     - get_gray_pvalue()
#     - get_gray_pvalues_all()
#
# 8.  KAPLAN-MEIER BY COMBINED RISK GROUPS
#     - plot_km_combined_groups()
#
# 9.  RISK-GROUP AGREEMENT AND CLASSIFICATION
#     - plot_risk_agreement()
#     - plot_sample_classification()
#
# 10. RISK CORRELATION ACROSS MODELS
#     - plot_risk_correlation()
#     - plot_mixed_correlation_matrix()
#
# 11. COEFFICIENT AND FOREST PLOTS
#     - plot_combined_coefficients()
#     - compute_mvcox_models()
#     - plot_forest_ggforest()
#
# 12. OBSERVED vs EXPECTED (O/E) TABLE
#     - compute_oe_table()
#
# 13. DECISION CURVE ANALYSIS
#     - compute_net_benefit_single()
#     - compute_decision_curve()
#     - plot_decision_curve()
#
################################################################################


################################################################################
# 1. SHARED PLOTTING THEME
################################################################################

################################################################################
#
# FINE-GRAY COMPETING RISKS ANALYSIS - HELPER FUNCTIONS
#
# Purpose: Core functions for Fine-Gray competing risks modeling pipeline
#          including data loading, preprocessing, feature selection, model
#          fitting, and performance evaluation
#
################################################################################

################################################################################
# TABLE OF CONTENTS
################################################################################
#
# 1. DATA LOADING AND PREPARATION
#    - load_training_data()
#    - beta_to_m()
#    - apply_admin_censoring()
#    - subset_methylation()
#    - onehot_encode_clinical()
#
# 2. FEATURE SELECTION AND PREPROCESSING
#    - filter_by_variance()
#    - filter_by_univariate_cox()
#    - prepare_filtered_features()
#    - cv_data_prep()
#    - scale_continuous_features()
#
# 3. ELASTIC NET COX REGRESSION
#    - cv_glmnet_alpha_grid()
#    - tune_and_fit_coxnet()
#    - extract_nonzero_coefs()
#
# 4. PENALIZED FINE-GRAY MODELING
#    - evaluate_alpha_lambda_cv()
#    - fit_penalized_finegray_cv()
#    - calculate_methylation_risk_score()
#
# 5. FINE-GRAY MODEL FITTING AND EVALUATION
#    - fit_fine_gray_model()
#    - calculate_fgr_importance()
#
# 6. PERFORMANCE AGGREGATION AND STABILITY
#    - aggregate_cv_performance()
#    - assess_finegray_stability()
#
# 7. TEST-SET EVALUATION (performance, calibration, agreement, decision curve)
#
################################################################################


get_publication_theme <- function() {
  theme_bw(base_size = 11) +
    theme(
      panel.grid.minor  = element_blank(),
      strip.background  = element_rect(fill = "white"),
      legend.position   = "right",
      plot.title        = element_text(face = "bold", size = 13),
      plot.subtitle     = element_text(size = 9.5, color = "gray30")
    )
}

################################################################################
# 2. FEATURE-SELECTION STABILITY (nested CV diagnostic)
################################################################################

plot_coxnet_stability_heatmap <- function(
    outer_fold_results,
    feature_field,
    feature_label = "Feature",
    min_freq = 0.2,
    cohort = NULL,
    legend = FALSE,
    plot_dir = NULL
) {
  
  cat("Creating CoxNet feature stability heatmap...\n")
  
  # Keep completed, non-skipped folds
  folds <- Filter(
    function(x) !is.null(x) && !isTRUE(x$metadata$skipped),
    outer_fold_results
  )
  
  if (length(folds) == 0) {
    warning("No completed folds found.")
    return(invisible(NULL))
  }
  
  # Extract selected features from each fold
  features_by_fold <- lapply(
    folds,
    function(x) x$penalized_fg[[feature_field]]
  )
  
  all_features <- unique(unlist(features_by_fold))
  
  if (length(all_features) == 0) {
    warning("No selected features found in field: ", feature_field)
    return(invisible(NULL))
  }
  
  # Build selection matrix
  sel_mat <- sapply(
    features_by_fold,
    function(x) as.integer(all_features %in% x)
  )
  
  rownames(sel_mat) <- all_features
  colnames(sel_mat) <- paste0("Fold", seq_along(folds))
  
  # Keep features selected frequently enough
  sel_freq <- rowMeans(sel_mat)
  keep <- sel_freq >= min_freq
  
  if (!any(keep)) {
    warning("No features meet the minimum selection frequency.")
    return(invisible(NULL))
  }
  
  sel_mat <- sel_mat[keep, , drop = FALSE]
  sel_freq <- sel_freq[keep]
  
  # Determine whether features came from RFI, death, or both CoxNet models
  rfi_features <- unique(unlist(lapply(
    folds,
    function(x) x$coxnet$features_rfi
  )))
  
  death_features <- unique(unlist(lapply(
    folds,
    function(x) x$coxnet$features_death
  )))
  
  feature_source <- ifelse(
    rownames(sel_mat) %in% rfi_features &
      rownames(sel_mat) %in% death_features,
    "Both",
    ifelse(
      rownames(sel_mat) %in% death_features,
      "DWR CoxNet",
      "RFI CoxNet"
    )
  )
  
  source_lookup <- setNames(feature_source, rownames(sel_mat))
  feature_order <- names(sort(sel_freq, decreasing = TRUE))
  
  plot_data <- reshape2::melt(sel_mat)
  colnames(plot_data) <- c("Feature", "Fold", "Selected")
  
  plot_data$source <- source_lookup[as.character(plot_data$Feature)]
  plot_data$fill_value <- ifelse(
    plot_data$Selected == 0,
    "Not selected",
    plot_data$source
  )
  
  plot_data$Feature <- factor(
    plot_data$Feature,
    levels = rev(feature_order)
  )
  
  plot_data$fill_value <- factor(
    plot_data$fill_value,
    levels = c("Not selected", "RFI CoxNet", "DWR CoxNet", "Both")
  )
  
  p <- ggplot(
    plot_data,
    aes(x = Fold, y = Feature, fill = fill_value)
  ) +
    geom_tile(color = "white", linewidth = 0.5) +
    scale_fill_manual(
      values = c(
        "Not selected" = "gray95",
        "RFI CoxNet" = "#D73027",
        "DWR CoxNet" = "#4575B4",
        "Both" = "#7B3294"
      ),
      name = "CoxNet selection"
    ) +
    labs(
      title = paste0(cohort, ": nCV ", feature_label, " Selection Stability"),
      subtitle = sprintf(
        "%s selected in at least %.0f%% of folds (n = %d)",
        feature_label,
        min_freq * 100,
        sum(keep)
      ),
      x = "Cross-validation fold",
      y = NULL
    ) +
    get_publication_theme() +
    theme(
      panel.grid = element_blank(),
      legend.position = if (legend) "bottom" else "none",
      axis.text.y = element_text(size = 8)
    )
  
  if (!is.null(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
    
    height <- max(6, sum(keep) * 0.2)
    
    ggsave(
      file.path(plot_dir, "coxnet_stability.pdf"),
      p,
      width = 10,
      height = height
    )
    
  }
  
  invisible(p)
}

################################################################################
# 3. TEST-SET PERFORMANCE: COMPUTATION AND TABLES
################################################################################

################################################################################
# TEST-SET PERFORMANCE EVALUATION
################################################################################

# Compute AUC/Brier/scaled-Brier/C-index for a single test-set evaluation,
# shaped identically to aggregate_cv_performance_threefg()'s $summary output
# so plot_time_dependent_auc(), plot_time_dependent_brier(), and
# make_performance_table() all work unchanged on the result.
#
# Returns a list with:
#   $per_model  -- named list (one per model) of list(summary = data.frame(...)),
#                  same shape as aggregate_cv_performance_threefg() output
#   $score_raw  -- the raw riskRegression::Score() object (used for AUC(t)+CI plots)
# pec::cindex() prints "Cindex for competing risks / No covariates specified:
# cens.model coerced to 'marginal'" via cat(), so suppressMessages() alone won't
# catch it -- capture.output() silences stdout, suppressMessages/Warnings handle
# the rest. Used for both the point estimate and every bootstrap replicate below.
quiet_cindex <- function(...) {
  result <- NULL
  invisible(utils::capture.output({
    result <- suppressMessages(suppressWarnings(pec::cindex(...)))
  }))
  result
}


compute_testset_performance <- function(models,               # named list of fitted FGR models
                                        data,                  # single df: cr_time/cr_event + all predictors
                                        eval_times,
                                        cr_time = "time_to_CompRisk_event",
                                        cr_event = "CompRisk_event_coded",
                                        n_bootstrap = 200,
                                        seed = 123,
                                        verbose = TRUE) {
  
  model_names <- names(models)
  hist_formula <- as.formula(paste0("Hist(", cr_time, ",", cr_event, ") ~ 1"))
  
  cat(sprintf("\n=== Test-Set Performance (%d bootstrap reps for scaled Brier / C-index CIs) ===\n",
              n_bootstrap))
  
  # ---- Point estimates: AUC + Brier with analytic (delta-method) CIs ----
  score_fg <- Score(
    models,
    formula = hist_formula,
    data = data,
    cause = 1,
    times = eval_times,
    metrics = c("auc", "brier"),
    summary = c("ibs"),
    se.fit = TRUE,
    conf.int = 0.95,
    null.model = TRUE,
    cens.model = "cox"
  )
  brier_null <- score_fg$Brier$score[model == "Null model"]
  
  tau <- max(eval_times)
  cindex_point <- quiet_cindex(
    object = models,
    formula = hist_formula,
    data = data,
    cause = 1,
    cens.model = "cox",
    eval.times = tau,
    pred.times = tau
  )
  
  # ---- Bootstrap for scaled Brier (IPA) and C-index (no analytic SE available) ----
  set.seed(seed)
  n <- nrow(data)
  
  boot_cindex_mat <- matrix(NA_real_, nrow = n_bootstrap, ncol = length(model_names),
                            dimnames = list(NULL, model_names))
  boot_scaled_brier <- setNames(
    lapply(eval_times, function(t) {
      matrix(NA_real_, nrow = n_bootstrap, ncol = length(model_names),
             dimnames = list(NULL, model_names))
    }),
    paste0(eval_times, "yr")
  )
  boot_scaled_ibs <- matrix(NA_real_, nrow = n_bootstrap, ncol = length(model_names),
                            dimnames = list(NULL, model_names))
  
  for (b in seq_len(n_bootstrap)) {
    idx <- sample(seq_len(n), n, replace = TRUE)
    boot_data <- data[idx, , drop = FALSE]
    
    boot_score <- tryCatch(
      Score(models, formula = hist_formula, data = boot_data, cause = 1,
            times = eval_times, metrics = "brier", summary = c("ibs"),
            null.model = TRUE, cens.model = "cox"),
      error = function(e) NULL
    )
    if (!is.null(boot_score)) {
      boot_null <- boot_score$Brier$score[model == "Null model"]
      boot_null_ibs <- boot_null[times == max(times), IBS]
      for (m in model_names) {
        brier_m <- boot_score$Brier$score[model == m]
        scaled  <- 1 - (brier_m$Brier / boot_null$Brier)
        for (t in eval_times) {
          val <- scaled[brier_m$times == t]
          if (length(val) == 1) boot_scaled_brier[[paste0(t, "yr")]][b, m] <- val
        }
        boot_ibs_m <- brier_m[times == max(times), IBS]
        if (length(boot_ibs_m) == 1 && length(boot_null_ibs) == 1) {
          boot_scaled_ibs[b, m] <- 1 - (boot_ibs_m / boot_null_ibs)
        }
      }
    }
    
    boot_c <- tryCatch(
      quiet_cindex(object = models, formula = hist_formula, data = boot_data,
                   cause = 1, cens.model = "cox", eval.times = tau, pred.times = tau),
      error = function(e) NULL
    )
    if (!is.null(boot_c)) {
      for (m in model_names) boot_cindex_mat[b, m] <- boot_c$AppCindex[[m]]
    }
    
    if (verbose && b %% 50 == 0) cat(sprintf("  Bootstrap %d/%d\n", b, n_bootstrap))
  }
  
  # ---- Assemble per-model summary table (same shape as nested-CV aggregation) ----
  results <- list()
  
  for (m in model_names) {
    auc_m   <- score_fg$AUC$score[model == m]
    brier_m <- score_fg$Brier$score[model == m]
    scaled_vals <- 1 - (brier_m$Brier / brier_null$Brier)
    
    rows <- list()
    
    rows[["cindex"]] <- data.frame(
      metric = "cindex", mean = cindex_point$AppCindex[[m]],
      se = sd(boot_cindex_mat[, m], na.rm = TRUE),
      sd = sd(boot_cindex_mat[, m], na.rm = TRUE),
      ci_lower = unname(quantile(boot_cindex_mat[, m], 0.025, na.rm = TRUE)),
      ci_upper = unname(quantile(boot_cindex_mat[, m], 0.975, na.rm = TRUE))
    )
    
    rows[["mean_auc"]] <- data.frame(
      metric = "mean_auc", mean = mean(auc_m$AUC, na.rm = TRUE),
      se = NA, sd = NA, ci_lower = NA, ci_upper = NA
    )
    
    ibs_val  <- brier_m[times == max(times), IBS]
    ibs_null <- brier_null[times == max(times), IBS]
    
    boot_ibs_vals <- boot_scaled_ibs[, m]
    rows[["scaled_ibs"]] <- data.frame(
      metric = "scaled_ibs", mean = 1 - (ibs_val / ibs_null),
      se = sd(boot_ibs_vals, na.rm = TRUE), sd = sd(boot_ibs_vals, na.rm = TRUE),
      ci_lower = unname(quantile(boot_ibs_vals, 0.025, na.rm = TRUE)),
      ci_upper = unname(quantile(boot_ibs_vals, 0.975, na.rm = TRUE))
    )
    
    # Raw IBS (matches the "final_ibs" row name used in aggregate_cv_performance_threefg,
    # required so compare_cv_vs_testset() can match this metric against the nested-CV table)
    rows[["final_ibs"]] <- data.frame(
      metric = "final_ibs", mean = ibs_val,
      se = NA, sd = NA, ci_lower = NA, ci_upper = NA
    )
    
    for (t in eval_times) {
      rows[[paste0("auc_", t, "yr")]] <- data.frame(
        metric = paste0("auc_", t, "yr"),
        mean = auc_m$AUC[auc_m$times == t], se = auc_m$se[auc_m$times == t], sd = NA,
        ci_lower = auc_m$lower[auc_m$times == t], ci_upper = auc_m$upper[auc_m$times == t]
      )
      rows[[paste0("brier_", t, "yr")]] <- data.frame(
        metric = paste0("brier_", t, "yr"),
        mean = brier_m$Brier[brier_m$times == t], se = brier_m$se[brier_m$times == t], sd = NA,
        ci_lower = brier_m$lower[brier_m$times == t], ci_upper = brier_m$upper[brier_m$times == t]
      )
      boot_vals <- boot_scaled_brier[[paste0(t, "yr")]][, m]
      rows[[paste0("scaled_brier_", t, "yr")]] <- data.frame(
        metric = paste0("scaled_brier_", t, "yr"),
        mean = scaled_vals[brier_m$times == t],
        se = sd(boot_vals, na.rm = TRUE), sd = sd(boot_vals, na.rm = TRUE),
        ci_lower = unname(quantile(boot_vals, 0.025, na.rm = TRUE)),
        ci_upper = unname(quantile(boot_vals, 0.975, na.rm = TRUE))
      )
    }
    
    summary_df <- do.call(rbind, rows)
    rownames(summary_df) <- NULL
    results[[m]] <- list(summary = summary_df)
  }
  
  return(list(per_model = results, score_raw = score_fg))
}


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


################################################################################
# NESTED CV vs TEST-SET COMPARISON (table + forest-style plot)
################################################################################
compare_cv_vs_testset <- function(cv_aggregated_perf, testset_perf, models, metrics,
                                  model_order = models,
                                  plot_dir = NULL, fname = "cv_vs_test_comparison.pdf") {
  
  comparison_list <- list()
  for (m in models) {
    cv_summary   <- cv_aggregated_perf[[m]]$summary
    test_summary <- testset_perf[[m]]$summary
    
    for (metric_name in metrics) {
      cv_row   <- cv_summary[cv_summary$metric == metric_name, ]
      test_row <- test_summary[test_summary$metric == metric_name, ]
      if (nrow(cv_row) == 0 || nrow(test_row) == 0) next
      
      comparison_list[[paste(m, metric_name, sep = "_")]] <- data.frame(
        model = m, metric = metric_name,
        cv_mean = round(cv_row$mean, 3), cv_ci_lower = round(cv_row$ci_lower, 3),
        cv_ci_upper = round(cv_row$ci_upper, 3), test_value = round(test_row$mean, 3),
        within_cv_ci = test_row$mean >= cv_row$ci_lower & test_row$mean <= cv_row$ci_upper
      )
    }
  }
  
  comparison_table <- do.call(rbind, comparison_list)
  rownames(comparison_table) <- NULL
  
  comparison_table$model <- factor(comparison_table$model, levels = model_order)
  comparison_table$label <- paste(comparison_table$model, comparison_table$metric, sep = " | ")
  comparison_table <- comparison_table[order(comparison_table$model, comparison_table$metric), ]
  
  y_pos <- nrow(comparison_table):1
  
  if (!is.null(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
    pdf(file.path(plot_dir, fname), width = 8, height = max(6, nrow(comparison_table) * 0.4))
    on.exit(dev.off())
  }
  
  par(mar = c(4, 14, 3, 1))
  plot(NULL, xlim = range(c(comparison_table$cv_ci_lower, comparison_table$cv_ci_upper, comparison_table$test_value)),
       ylim = c(0.5, nrow(comparison_table) + 0.5), yaxt = "n", ylab = "", xlab = "Metric value",
       main = "Nested CV (95% CI) vs. Test Set")
  axis(2, at = y_pos, labels = comparison_table$label, las = 2, cex.axis = 0.7)
  segments(comparison_table$cv_ci_lower, y_pos, comparison_table$cv_ci_upper, y_pos, col = "grey50", lwd = 2)
  points(comparison_table$cv_mean, y_pos, pch = 16, col = "grey50", cex = 1.1)
  points(comparison_table$test_value, y_pos, pch = 18, col = "tomato", cex = 1.4)
  legend("bottomright", legend = c("CV mean (95% CI)", "Test-set value"),
         pch = c(16, 18), col = c("grey50", "tomato"), bty = "n", cex = 0.8)
  
  cat(sprintf("%d/%d test-set estimates fall within their CV 95%% CI\n",
              sum(comparison_table$within_cv_ci), nrow(comparison_table)))
  
  invisible(comparison_table)
}

################################################################################
# 4. TIME-DEPENDENT PERFORMANCE CURVES
################################################################################

plot_time_dependent_auc <- function(perf_results, models = NULL, cohort = NULL,
                                    legend = NULL, x_max = 10, y_limits = NULL,
                                    plot_dir = NULL) {
  if (is.null(models)) models <- names(perf_results)
  
  auc_list <- lapply(models, function(m) {
    df     <- perf_results[[m]]$summary
    auc_df <- df[grep("^auc_", df$metric), ]
    auc_df$time  <- as.numeric(gsub("auc_(\\d+)yr", "\\1", auc_df$metric))
    auc_df$model <- m
    auc_df
  })
  auc_metrics <- do.call(rbind, auc_list)
  
  if (nrow(auc_metrics) == 0) {
    warning("No AUC metrics found.")
    return(invisible(NULL))
  }
  
  model_colors <- c(
    "FGR_MRS"      = "#2166AC",
    "FGR_CLIN"     = "#B2182B",
    "FGR_COMBINED" = "#1B9E77"
  )
  
  # Auto-range if not explicitly supplied, so single-cohort use still works
  if (is.null(y_limits)) {
    y_limits <- c(0, 1.1)
  }
  
  p <- ggplot(auc_metrics, aes(x = time, y = mean, color = model, fill = model)) +
    geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 2.5) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray40", alpha = 0.7) +
    scale_x_continuous(breaks = 1:x_max, limits = c(1, x_max)) +
    scale_y_continuous(limits = y_limits, breaks = scales::pretty_breaks(n = 6)) +
    scale_color_manual(values = model_colors) +
    scale_fill_manual(values = model_colors) +
    labs(
      title    = paste0(cohort, ": Time-Dependent Discrimination"),
      subtitle = sprintf("Discrimination across %d-year follow-up (mean ± 95%% CI)", max(auc_metrics$time)),
      x        = "Time Since Diagnosis (years)",
      y        = "Time-dependent AUC",
      color    = "Model",
      fill     = "Model"
    ) +
    get_publication_theme() +
    theme(
      plot.caption    = element_text(hjust = 0, size = 9, color = "gray40"),
      legend.position = if (is.null(legend)) "none" else "top"
    )
  
  if (!is.null(plot_dir)) {
    if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
    ggsave(file.path(plot_dir, "time_dependent_auc.pdf"), p, width = 8, height = 5)
    cat(sprintf("  Saved: time_dependent_auc.pdf \n"))
  }
  
  invisible(p)
}


plot_time_dependent_brier <- function(perf_results, models = NULL, cohort = NULL,
                                      legend = NULL, x_max = 10, y_limits = NULL,
                                      plot_dir = NULL) {
  if (is.null(models)) models <- names(perf_results)
  
  brier_list <- lapply(models, function(m) {
    df        <- perf_results[[m]]$summary
    brier_df  <- df[grep("^scaled_brier_", df$metric), ]
    brier_df$time  <- as.numeric(gsub("scaled_brier_(\\d+)yr", "\\1", brier_df$metric))
    brier_df$model <- m
    brier_df
  })
  brier_metrics <- do.call(rbind, brier_list)
  
  if (nrow(brier_metrics) == 0) {
    warning("No scaled Brier metrics found.")
    return(invisible(NULL))
  }
  
  model_colors <- c(
    "FGR_MRS"      = "#2166AC",
    "FGR_CLIN"     = "#B2182B",
    "FGR_COMBINED" = "#1B9E77"
  )
  
  # Auto-range (data-driven, includes 0) only if caller didn't fix one
  if (is.null(y_limits)) {
    auto_range <- range(c(brier_metrics$ci_lower, brier_metrics$ci_upper, 0), na.rm = TRUE)
    pad        <- diff(auto_range) * 0.08
    y_limits   <- c(auto_range[1] - pad, auto_range[2] + pad)
  }
  
  p <- ggplot(brier_metrics, aes(x = time, y = mean, color = model, fill = model)) +
    geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 2.5) +
    geom_hline(yintercept = 0, linetype = "dashed", color = "gray40", alpha = 0.7) +
    scale_x_continuous(breaks = 1:x_max, limits = c(1, x_max)) +
    scale_y_continuous(limits = y_limits, breaks = scales::pretty_breaks(n = 6)) +
    scale_color_manual(values = model_colors) +
    scale_fill_manual(values = model_colors) +
    labs(
      title    = paste0(cohort, ": Time-Dependent Calibration Accuracy"),
      subtitle = sprintf(
        "Scaled Brier (IPA) across %d-year follow-up (mean ± 95%% CI); 0 = null model, 1 = perfect",
        max(brier_metrics$time)
      ),
      x        = "Time Since Diagnosis (years)",
      y        = "Scaled Brier Score (IPA)",
      color    = "Model",
      fill     = "Model"
    ) +
    get_publication_theme() +
    theme(
      plot.caption    = element_text(hjust = 0, size = 9, color = "gray40"),
      legend.position = if (is.null(legend)) "none" else "top"
    )
  
  if (!is.null(plot_dir)) {
    if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
    ggsave(file.path(plot_dir, "time_dependent_scaled_brier.pdf"), p, width = 8, height = 5)
    cat(sprintf("  Saved: time_dependent_scaled_brier.pdf \n"))
  }
  
  invisible(p)
}


################################################################################
# EVENT COUNTS BY YEAR (diagnostic: how much info does AUC(t) have per year?)
################################################################################
compute_event_counts_by_year <- function(data, eval_times,
                                         time_col = "time_to_CompRisk_event",
                                         event_col = "CompRisk_event_coded") {
  
  ec <- data.frame(
    year = eval_times,
    cum_recurrences = sapply(eval_times, function(t)
      sum(data[[event_col]] == 1 & data[[time_col]] <= t)),
    cum_competing = sapply(eval_times, function(t)
      sum(data[[event_col]] == 2 & data[[time_col]] <= t)),
    still_at_risk = sapply(eval_times, function(t)
      sum(data[[time_col]] > t))
  )
  ec$recurrences_in_year <- c(ec$cum_recurrences[1], diff(ec$cum_recurrences))
  ec
}


################################################################################
# AUC(t) WITH CI RIBBONS + EVENT-COUNT BAR CHART (two-panel diagnostic)
################################################################################
plot_auc_with_events <- function(auc_score_df, event_counts, cohort = NULL,
                                 model_colors = c(FGR_MRS = "#2166AC",
                                                  FGR_CLIN = "#B2182B",
                                                  FGR_COMBINED = "#1B9E77"),
                                 plot_dir = NULL) {
  
  auc_df <- merge(auc_score_df, event_counts, by.x = "times", by.y = "year")
  
  if (!is.null(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
    pdf(file.path(plot_dir, "auc_with_event_counts.pdf"), width = 9, height = 7)
    on.exit(dev.off())
  }
  
  par(mfrow = c(2, 1), mar = c(2, 4, 3, 1))
  
  plot(NULL, xlim = range(event_counts$year), ylim = c(0, 1),
       xlab = "", ylab = "AUC", xaxt = "n",
       main = sprintf("Time-dependent AUC with 95%% CI%s",
                      if (!is.null(cohort)) paste0(" -- ", cohort) else ""))
  axis(1, at = event_counts$year)
  abline(h = 0.5, lty = 3, col = "grey50")
  
  for (m in names(model_colors)) {
    sub <- auc_df[auc_df$model == m, ]
    if (nrow(sub) == 0) next
    sub <- sub[order(sub$times), ]
    polygon(c(sub$times, rev(sub$times)), c(sub$lower, rev(sub$upper)),
            col = adjustcolor(model_colors[m], alpha.f = 0.15), border = NA)
    lines(sub$times, sub$AUC, col = model_colors[m], lwd = 2)
    points(sub$times, sub$AUC, col = model_colors[m], pch = 16)
  }
  legend("bottomright", legend = names(model_colors), col = model_colors, lwd = 2, bty = "n")
  
  barplot(event_counts$recurrences_in_year, names.arg = event_counts$year,
          col = "grey70", border = NA,
          xlab = "Time (years)", ylab = "Recurrences within year",
          main = "Recurrences occurring in each year")
}

################################################################################
# 5. CALIBRATION
################################################################################

################################################################################
# CALIBRATION PLOT -- STRATOS/riskRegression RECOMMENDED METHOD
# (pseudo-observation-based smoothed curve, per van Geloven et al. 2022 BMJ)
################################################################################
plot_calibration_stratos <- function(data, models, horizon,
                                     cr_time = "time_to_CompRisk_event",
                                     cr_event = "CompRisk_event_coded",
                                     cause = 1, cohort = NULL,
                                     cens_method = "local",
                                     plot_dir = NULL, fname = NULL,
                                     model_cols = c(Clinical = "black",
                                                    MRS = "#E1A93E",
                                                    Combined = "#5AA9E6")) {
  hist_formula <- as.formula(paste0("Hist(", cr_time, ",", cr_event, ") ~ 1"))
  
  score_cal <- Score(
    models,
    formula = hist_formula,
    data    = data,
    cause   = cause,
    times   = horizon,
    plots   = "calibration",
    metrics = NULL
  )
  
  if (!is.null(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
    if (is.null(fname)) fname <- paste0("calibration_stratos_", horizon, "yr.pdf")
    pdf(file.path(plot_dir, fname), width = 7, height = 6)
    on.exit(dev.off())
  }
  
  layout(matrix(c(1, 2), nrow = 2), heights = c(3, 1))
  
  par(mar = c(0, 4.5, 4, 2) + 0.1)
  plotCalibration(
    score_cal,
    times       = horizon,
    cens.method = cens_method,
    round       = 2,
    rug         = FALSE,
    xlab        = "",
    ylab        = "Observed outcome proportion",
    xaxt        = "n"          # top panel's own axis fully suppressed
  )
  title(main = sprintf("%sCalibration at year %d",
                       if (!is.null(cohort)) paste0(cohort, ": ") else "", horizon))
  
  risks <- lapply(models, function(m) predictRisk(m, newdata = data, times = horizon, cause = cause))
  
  breaks <- seq(0, 1, length.out = 31)
  hist_counts <- lapply(risks, function(r) hist(r, breaks = breaks, plot = FALSE))
  y_max <- max(sapply(hist_counts, function(h) max(h$counts)))
  
  par(mar = c(4, 4.5, 0, 2) + 0.1)
  plot(NULL, xlim = c(0, 1), ylim = c(0, y_max),
       xlab = "Estimated risk", ylab = "Count", xaxt = "n")
  for (nm in names(models)) {
    lines(hist_counts[[nm]]$mids, hist_counts[[nm]]$counts,
          col = model_cols[nm], lwd = 2, type = "s")
  }
  #legend("topright", legend = names(models), col = model_cols, lwd = 2, bty = "n")
  
  # single shared axis, drawn only here, matching plotCalibration's own
  # tick positions (0/0.25/0.5/0.75/1) and "%" label style
  axis(1, at = seq(0, 1, 0.25), labels = paste0(seq(0, 100, 25), " %"))
  
  invisible(score_cal)
}

################################################################################
# 6. CUMULATIVE INCIDENCE (CIF) PLOTS
################################################################################

################################################################################
# RISK-GROUP CUMULATIVE INCIDENCE PLOT (Aalen-Johansen, by dichotomized group)
################################################################################
# 
# plot_risk_group_cif <- function(data, time_col, event_col, group_col,
#                                 model_label, cohort = NULL, cause = 1,
#                                 x_max = 10, plot_dir = NULL) {
#   
#   cat(sprintf("Creating cumulative incidence plot for %s...\n", model_label))
#   
#   ci_fit <- cmprsk::cuminc(
#     ftime   = data[[time_col]],
#     fstatus = data[[event_col]],
#     group   = data[[group_col]]
#   )
#   
#   keep <- grep(paste0(" ", cause, "$"), names(ci_fit), value = TRUE)
#   plot_data <- do.call(rbind, lapply(keep, function(nm) {
#     entry <- ci_fit[[nm]]
#     data.frame(time = entry$time, est = entry$est,
#                group = sub(paste0(" ", cause, "$"), "", nm))
#   }))
#   
#   # Gray's test p-value (row order in $Tests corresponds to cause order)
#   gray_p <- tryCatch(ci_fit$Tests[cause, "pv"], error = function(e) NA)
#   
#   group_colors <- c("High risk" = "#B2182B", "Low risk" = "#2166AC")
#   
#   p <- ggplot(plot_data, aes(x = time, y = est, color = group)) +
#     geom_step(linewidth = 1.1) +
#     scale_x_continuous(breaks = seq(0, x_max, 2), limits = c(0, x_max)) +
#     scale_y_continuous(limits = c(0, 1), breaks = seq(0, 1, 0.2)) +
#     scale_color_manual(values = group_colors) +
#     labs(
#       title    = paste0(cohort, ": ", model_label, " Risk Groups"),
#       subtitle = sprintf("Cumulative incidence (Aalen-Johansen), cause %d | Gray's test p=%.3g",
#                          cause, gray_p),
#       x = "Time Since Diagnosis (years)", y = "Cumulative Incidence", color = "Risk group"
#     ) +
#     get_publication_theme() +
#     theme(legend.position = "top")
#   
#   if (!is.null(plot_dir)) {
#     if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
#     fname <- paste0("cif_", gsub(" ", "_", tolower(model_label)), ".pdf")
#     ggsave(file.path(plot_dir, fname), p, width = 7, height = 5)
#     cat(sprintf("  Saved: %s\n", fname))
#   }
#   
#   invisible(p)
# }


################################################################################
# CIF BY RISK GROUP -- GRID (rows = horizons, cols = models) WITH AT-RISK TABLE
################################################################################
plot_cif_grid_with_risktable <- function(data, models, horizons,
                                         time_col = "time_to_CompRisk_event",
                                         event_col = "CompRisk_event_coded",
                                         group_col_pattern = "group_%s_%dy",
                                         plot_dir = NULL,
                                         fname = "cif_risk_groups.pdf",
                                         y_max = 1) {
  # models: named vector e.g. c(clin = "Clinical", mrs = "MRS", combined = "Combined")
  
  at_risk_counts <- function(times, at_years) sapply(at_years, function(y) sum(times >= y))
  
  if (!is.null(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
    pdf(file.path(plot_dir, fname), width = 10, height = 4.5 * length(horizons))
    on.exit(dev.off())
  }
  
  n_models <- length(models)
  layout(matrix(seq_len(length(horizons) * 2 * n_models), nrow = length(horizons) * 2, byrow = TRUE),
         heights = rep(c(3, 1), length(horizons)))
  
  for (t in horizons) {
    year_ticks <- 0:t
    
    for (mk in names(models)) {
      gcol <- sprintf(group_col_pattern, mk, t)
      par(mar = c(1, 4, 3, 1))
      if (!gcol %in% colnames(data)) { plot.new(); next }
      
      counts <- table(factor(data[[gcol]], levels = c("High risk", "Low risk")))
      ci <- cmprsk::cuminc(ftime = data[[time_col]], fstatus = data[[event_col]],
                           group = data[[gcol]])
      
      # Gray's test for cause 1 (High vs Low) -- same source as in plot_cif_combined_groups
      gray_p <- ci$Tests["1", "pv"]
      
      names(ci)[1:2] <- c(sprintf("High (n=%d)", counts["High risk"]),
                          sprintf("Low  (n=%d)", counts["Low risk"]))
      
      plot(ci[1:2], col = c("#B2182B", "#2166AC"), lty = 1, lwd = 2,
           xlim = c(0, t), ylim = c(0, y_max), xaxt = "n", xlab = "",
           ylab = if (mk == names(models)[1]) "Cumulative incidence" else "",
           main = sprintf("%s | Year %d\nGray's p = %s",
                          models[mk], t, format.pval(gray_p, digits = 2)),
           cex.main = 1.05, wh = c(0, -1))
      axis(1, at = year_ticks)
      legend("topleft", legend = names(ci)[1:2], col = c("#B2182B", "#2166AC"),
             lty = 1, lwd = 2, bty = "n", cex = 0.75)
    }
    
    for (mk in names(models)) {
      gcol <- sprintf(group_col_pattern, mk, t)
      par(mar = c(2, 4, 0.5, 1))
      if (!gcol %in% colnames(data)) { plot.new(); next }
      
      high_times <- data[[time_col]][data[[gcol]] == "High risk"]
      low_times  <- data[[time_col]][data[[gcol]] == "Low risk"]
      high_n <- at_risk_counts(high_times, year_ticks)
      low_n  <- at_risk_counts(low_times,  year_ticks)
      
      plot(0, type = "n", xlim = c(0, t), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
      text(year_ticks, rep(0.75, length(year_ticks)), labels = high_n, cex = 0.7, col = "#B2182B")
      text(year_ticks, rep(0.25, length(year_ticks)), labels = low_n,  cex = 0.7, col = "#2166AC")
      text(-0.15 * t, 0.75, "High", cex = 0.7, col = "#B2182B", adj = 1, xpd = TRUE)
      text(-0.15 * t, 0.25, "Low",  cex = 0.7, col = "#2166AC", adj = 1, xpd = TRUE)
    }
  }
}

################################################################################
# CIF BY COMBINED RISK GROUPS (e.g. Clinical x MRS, MRS x ROR) + AT-RISK TABLE
################################################################################
################################################################################
# CIF BY COMBINED RISK GROUPS (e.g. Clinical x MRS, MRS x ROR) + AT-RISK TABLE
################################################################################
plot_cif_combined_groups <- function(data, group_col_a, group_col_b,
                                     label_a, label_b,
                                     time_col, event_col,
                                     outcome_label, title_prefix,
                                     colors = c("#B2182B", "#EF8A62", "#67A9CF", "#2166AC"),
                                     show_risktable = TRUE,
                                     y_max = 1,
                                     x_max = NULL) {
  # Combined stratum per patient, e.g. "High.High", "High.Low", "Low.High", "Low.Low"
  combined <- interaction(data[[group_col_a]], data[[group_col_b]], sep = " / ", drop = TRUE)
  counts   <- table(combined)
  
  ci <- cmprsk::cuminc(ftime = data[[time_col]], fstatus = data[[event_col]], group = combined)
  
  # cuminc names curves "<group> <cause>" -- keep cause 1 (event of interest) only,
  # consistent with predictRisk(cause = 1) used upstream for the FGR models
  cause1_idx <- grep(" 1$", names(ci))
  ci_labels  <- sub(" 1$", "", names(ci)[cause1_idx])
  names(ci)[cause1_idx] <- sprintf("%s (n=%d)", ci_labels, counts[ci_labels])
  
  # Gray's test across all 4 strata for cause 1 -- competing-risks analogue of log-rank
  gray_p <- ci$Tests["1", "pv"]
  
  n_groups <- length(cause1_idx)
  cols  <- colors[seq_len(n_groups)]
  ltys  <- rep(1:2, length.out = n_groups)
  
  # Shared x-range for BOTH the curve panel and the at-risk table below it, so
  # their tick marks line up -- falls back to the full follow-up time in the
  # data if x_max isn't supplied (same auto behavior as before this change)
  max_t <- if (!is.null(x_max)) x_max else max(data[[time_col]], na.rm = TRUE)
  
  if (show_risktable) layout(matrix(1:2, nrow = 2), heights = c(3, 1))
  par(mar = c(if (show_risktable) 1 else 4, 4, 4, 1))
  
  plot(ci[cause1_idx], col = cols, lty = ltys, lwd = 2,
       xlim = c(0, max_t),
       xlab = if (show_risktable) "" else "Years", ylab = "Cumulative incidence",
       ylim = c(0, y_max),
       main = sprintf("%s | %s\n%s vs %s | Gray's test p = %s",
                      title_prefix, outcome_label, label_a, label_b,
                      format.pval(gray_p, digits = 2)),
       xaxt = if (show_risktable) "n" else "s")
  #legend("topleft", legend = names(ci)[cause1_idx], col = cols, lty = ltys, lwd = 2,
  #       bty = "n", cex = 0.75)
  
  if (show_risktable) {
    # One tick/column per integer year (0:max_t), matching plot_cif_grid_with_risktable
    # exactly -- previously used pretty(), which picks round-ish breaks (e.g. 0,2,4,6,8)
    # rather than every year, so the at-risk table had fewer columns than the grid version
    year_ticks <- 0:max_t
    axis(1, at = year_ticks)
    
    par(mar = c(2, 4, 0.5, 1))
    plot(0, type = "n", xlim = c(0, max_t), ylim = c(0, 1), axes = FALSE, xlab = "", ylab = "")
    strata <- levels(combined)
    y_pos  <- seq(0.9, 0.1, length.out = n_groups)
    for (i in seq_len(n_groups)) {
      n_at_risk <- sapply(year_ticks, function(y) sum(data[[time_col]][combined == strata[i]] >= y))
      text(year_ticks, rep(y_pos[i], length(year_ticks)), labels = n_at_risk, cex = 0.65, col = cols[i])
      text(-0.05 * max_t, y_pos[i], strata[i], cex = 0.65, col = cols[i], adj = 1, xpd = TRUE)
    }
  }
}

################################################################################
# 7. GRAY'S TEST P-VALUES
################################################################################

################################################################################
# GRAY'S TEST P-VALUE FOR A SINGLE RISK-GROUP VARIABLE
################################################################################
get_gray_pvalue <- function(data, group_col, time_col, event_col,
                            cause = "1", digits = NULL) {
  # cuminc() needs a plain grouping vector -- same as combined in the plotting
  # function, but here it's just the risk group column itself (e.g. group_mrs_5y),
  # no interaction() needed since we're not crossing two variables
  group_vec <- data[[group_col]]
  
  ci <- cmprsk::cuminc(
    ftime   = data[[time_col]],
    fstatus = data[[event_col]],
    group   = group_vec
  )
  
  # $Tests is a matrix with one row per cause; rownames are cause codes as strings
  # ("1" = event of interest, "2" = competing event, consistent with your
  # predictRisk(cause = 1) convention upstream)
  if (!cause %in% rownames(ci$Tests)) {
    stop(sprintf("Cause '%s' not found in cuminc() output. Available causes: %s",
                 cause, paste(rownames(ci$Tests), collapse = ", ")))
  }
  
  pval <- ci$Tests[cause, "pv"]
  
  if (!is.null(digits)) {
    return(format.pval(pval, digits = digits))
  }
  pval
}


get_gray_pvalues_all <- function(data, group_cols, time_col, event_col, digits = 2) {
  # group_cols: named vector/list, e.g. c(Clinical = "group_clin_5y", MeRS = "group_mrs_5y", Combined = "group_combined_5y")
  sapply(group_cols, function(gc) {
    get_gray_pvalue(data, gc, time_col, event_col, digits = digits)
  })
}

################################################################################
# 8. KAPLAN-MEIER BY COMBINED RISK GROUPS
################################################################################

################################################################################
# KM BY COMBINED (TWO-MODEL) RISK GROUP OVERLAP
################################################################################
plot_km_combined_groups <- function(data, group_col_a, group_col_b,
                                    label_a, label_b, outcome_time_col, outcome_event_col,
                                    outcome_label, title_prefix = NULL) {
  # Caller wraps this in pdf()/print()/dev.off() since ggsurvplot needs explicit print()
  
  grp_a <- data[[group_col_a]]
  grp_b <- data[[group_col_b]]
  
  combined_group <- dplyr::case_when(
    grp_a == "High risk" & grp_b == "High risk" ~ "High-High",
    grp_a == "High risk" & grp_b == "Low risk"  ~ "High-Low",
    grp_a == "Low risk"  & grp_b == "High risk" ~ "Low-High",
    grp_a == "Low risk"  & grp_b == "Low risk"  ~ "Low-Low"
  )
  combined_group <- factor(combined_group, levels = c("High-High", "High-Low", "Low-High", "Low-Low"))
  counts <- table(combined_group)
  
  km_df <- data.frame(
    time  = data[[outcome_time_col]],
    event = data[[outcome_event_col]],
    group = combined_group
  )
  
  km_fit <- survival::survfit(survival::Surv(time, event) ~ group, data = km_df)
  
  survminer::ggsurvplot(
    km_fit, data = km_df,
    palette = c("#b2182b", "#f4a582", "#92c5de", "#2166ac"),
    legend.labs = sprintf("%s (n=%d)", names(counts), counts),
    legend.title = paste0(label_a, " - ", label_b),
    title = paste0(if (!is.null(title_prefix)) paste0(title_prefix, " -- ") else "", outcome_label,
                   " -- ", label_a, "/", label_b, " risk groups"),
    xlab = "Time (years)", ylab = outcome_label,
    conf.int = FALSE, risk.table = TRUE, risk.table.height = 0.25, ggtheme = theme_classic()
  )
}

################################################################################
# 9. RISK-GROUP AGREEMENT AND CLASSIFICATION
################################################################################

################################################################################
# RISK-GROUP AGREEMENT (confusion matrix + Cohen's kappa)
################################################################################
# Draws to the CURRENT graphics device -- caller manages pdf()/dev.off()/par(mfrow)
# so multiple panels can share one file.
plot_risk_agreement <- function(group_a, group_b, label_a, label_b, title_suffix = "") {
  
  group_a <- factor(group_a, levels = c("High risk", "Low risk"))
  group_b <- factor(group_b, levels = c("High risk", "Low risk"))
  
  ctab     <- table(A = group_a, B = group_b)
  n_total  <- sum(ctab)
  n_agree  <- ctab["High risk", "High risk"] + ctab["Low risk", "Low risk"]
  p_chance <- sum(rowSums(ctab) / n_total * colSums(ctab) / n_total)
  kappa    <- (n_agree / n_total - p_chance) / (1 - p_chance)
  pct_tab  <- prop.table(ctab) * 100
  
  cell_cols <- matrix(nrow = 2, ncol = 2)
  cell_cols[1,1] <- adjustcolor("steelblue", alpha.f = pct_tab[1,1]/100 + 0.15)
  cell_cols[2,2] <- adjustcolor("steelblue", alpha.f = pct_tab[2,2]/100 + 0.15)
  cell_cols[1,2] <- adjustcolor("tomato",    alpha.f = pct_tab[1,2]/100 + 0.15)
  cell_cols[2,1] <- adjustcolor("tomato",    alpha.f = pct_tab[2,1]/100 + 0.15)
  
  plot(NULL, xlim = c(0,1), ylim = c(0,1), xaxt = "n", yaxt = "n",
       xlab = "", ylab = "", bty = "n",
       main = sprintf("%s\nAgreement = %d/%d | Kappa = %.3f", title_suffix, n_agree, n_total, kappa))
  
  for (row in 1:2) {
    for (col in 1:2) {
      x_lo <- if (col == 1) 0.15 else 0.50; x_hi <- if (col == 1) 0.50 else 0.85
      y_lo <- if (row == 1) 0.50 else 0.15; y_hi <- if (row == 1) 0.85 else 0.50
      rect(x_lo, y_lo, x_hi, y_hi, col = cell_cols[row, col], border = "white", lwd = 2)
      text((x_lo + x_hi)/2, (y_lo + y_hi)/2, labels = ctab[row, col], cex = 1.6, font = 2)
    }
  }
  text(c(0.325, 0.675), 0.92, c("High risk", "Low risk"), cex = 0.95, font = 2)
  text(0.5, 0.98, label_b, cex = 1.0, font = 2)
  text(0.08, c(0.675, 0.325), c("High risk", "Low risk"), cex = 0.95, font = 2, srt = 90)
  text(0.02, 0.5, label_a, cex = 1.0, font = 2, srt = 90)
  
  invisible(list(table = ctab, kappa = kappa))
}


################################################################################
# SAMPLE RISK CLASSIFICATION OVERVIEW ("waterfall"/oncoprint-style)
# Columns = patients (ordered by a reference model's continuous predicted risk),
# rows = models. Fill = High/Low risk group at the given horizon.
################################################################################
plot_sample_classification <- function(data, models, horizon,
                                       group_col_pattern = "group_%s_%dy",
                                       model_keys = c(FGR_CLIN = "clin",
                                                      FGR_MRS = "mrs",
                                                      FGR_COMBINED = "combined"),
                                       model_labels = c(FGR_CLIN = "Clinical",
                                                        FGR_MRS = "Methylation",
                                                        FGR_COMBINED = "Combined"),
                                       order_by_model = "FGR_COMBINED",
                                       cr_time = "time_to_CompRisk_event",
                                       cr_event = "CompRisk_event_coded",
                                       cause = 1, cohort = NULL,
                                       plot_dir = NULL, fname = NULL) {
  # models: named list of fitted FGR model objects (subset of FGR_CLIN/FGR_MRS/FGR_COMBINED)
  # Assumes data has columns named per group_col_pattern, e.g. "group_mrs_5y"
  
  # Order patients by continuous predicted risk from the reference model,
  # so patients with concordant/discordant classifications cluster visually
  order_risk   <- predictRisk(models[[order_by_model]], newdata = data,
                              times = horizon, cause = cause)
  patient_order <- order(order_risk, decreasing = TRUE)
  patient_ids   <- rownames(data)[patient_order]
  
  plot_list <- lapply(names(models), function(mname) {
    gcol <- sprintf(group_col_pattern, model_keys[[mname]], horizon)
    data.frame(
      patient    = factor(rownames(data), levels = patient_ids),
      model      = model_labels[[mname]],
      risk_group = data[[gcol]]
    )
  })
  plot_data <- do.call(rbind, plot_list)
  # Reverse so Clinical/MRS/Combined reads top-to-bottom in the conventional order
  plot_data$model <- factor(plot_data$model,
                            levels = rev(model_labels[names(models)]))
  
  p <- ggplot(plot_data, aes(x = patient, y = model, fill = risk_group)) +
    geom_tile(color = NA) +
    scale_fill_manual(
      values   = c("High risk" = "#B2182B", "Low risk" = "#2166AC"),
      na.value = "grey90", name = "Risk group"
    ) +
    labs(
      title    = paste0(cohort, ": Sample Risk Classification | Year ", horizon),
      subtitle = paste0("Patients ordered by ", model_labels[[order_by_model]],
                        " predicted risk (n=", nrow(data), ")"),
      x = "Patients", y = NULL
    ) +
    get_publication_theme() +
    theme(
      axis.text.x  = element_blank(),
      axis.ticks.x = element_blank(),
      panel.grid   = element_blank(),
      legend.position = "top"
    )
  
  if (!is.null(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
    if (is.null(fname)) fname <- paste0("sample_classification_", horizon, "yr.pdf")
    ggsave(file.path(plot_dir, fname), p, width = 10, height = 3)
    cat(sprintf("  Saved: %s\n", fname))
  }
  
  invisible(p)
}

################################################################################
# 10. RISK CORRELATION ACROSS MODELS
################################################################################

################################################################################
# plot_risk_correlation
################################################################################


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

################################################################################
# plot_mixed_correlation_matrix
################################################################################
# Same idea as plot_risk_correlation() above (a labeled correlation-matrix
# heatmap), but for an arbitrary set of variables rather than model risk
# predictions -- e.g. MeRS, ROR_score, and the clinical covariates. Handles
# mixed variable types by coercion rather than a true mixed-type association
# measure, so treat it as a quick visual overview, not a formal test (the
# per-variable tests in the association-table section above are the
# statistically appropriate version):
#   - numeric columns are used as-is
#   - columns named in `ordinal_vars` are coerced via as.numeric(as.character(x))
#     (e.g. a grade stored as a factor "1"/"2"/"3")
#   - any other non-numeric column with exactly 2 levels is recoded 0/1
#   - non-numeric columns with >2 unordered levels can't be reduced to a
#     single correlation coefficient, so they're dropped (reported in
#     $dropped and via a console note) rather than silently mishandled
plot_mixed_correlation_matrix <- function(data, vars, ordinal_vars = character(0),
                                          method = "spearman", cohort = NULL,
                                          title = NULL, label_size = 3.2) {
  
  mat_cols <- list()
  dropped  <- character(0)
  
  for (v in vars) {
    x <- data[[v]]
    if (v %in% ordinal_vars) {
      mat_cols[[v]] <- as.numeric(as.character(x))
    } else if (is.numeric(x)) {
      mat_cols[[v]] <- x
    } else {
      lv <- levels(factor(x))
      if (length(lv) == 2) {
        mat_cols[[v]] <- as.numeric(factor(x, levels = lv)) - 1  # 0/1 dummy
      } else {
        dropped <- c(dropped, v)
      }
    }
  }
  
  if (length(dropped) > 0) {
    cat(sprintf("  Note: dropped from correlation matrix (not numeric/ordinal/binary): %s\n",
                paste(dropped, collapse = ", ")))
  }
  
  mat <- as.data.frame(mat_cols)
  cor_mat <- cor(mat, method = method, use = "pairwise.complete.obs")
  cor_df <- as.data.frame(as.table(cor_mat))
  names(cor_df) <- c("Var1", "Var2", "Correlation")
  
  p <- ggplot(cor_df, aes(x = Var1, y = Var2, fill = Correlation)) +
    geom_tile(color = "white", linewidth = 0.8) +
    geom_text(aes(label = sprintf("%.2f", Correlation)), size = label_size) +
    scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B",
                         midpoint = 0, limits = c(-1, 1)) +
    coord_fixed() +
    labs(title = if (!is.null(title)) title else paste0(cohort, ": Variable correlation matrix"),
         x = NULL, y = NULL, fill = paste0(tools::toTitleCase(method), "\nr")) +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank(),
          axis.text.x = element_text(angle = 45, hjust = 1, color = "black"),
          axis.text.y = element_text(color = "black"))
  
  list(plot = p, cor_mat = cor_mat, dropped = dropped)
}

################################################################################
# 11. COEFFICIENT AND FOREST PLOTS
################################################################################

################################################################################
# plot_combined_coefficients
################################################################################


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


################################################################################
# MULTIVARIABLE COX MODELS + FOREST PLOT (added value of MeRS vs. ROR/clinical)
################################################################################
# NOTE: this uses standard (cause-specific) coxph, not Fine-Gray, which is the
# conventional approach for these adjusted-HR/forest-plot comparisons in the
# literature. Defaults below match the columns testset_data actually has
# (MeRS, ROR_score, CLIN_CONT/CLIN_CATEGORICAL) -- the caller in
# 5_FinalModel_Testset_Plots.R passes these explicitly, so the defaults matter
# only if you call this function directly elsewhere.
compute_mvcox_models <- function(data,
                                 mrs_col        = "MeRS",
                                 ror_col        = "ROR_score",
                                 clinical_vars  = c("Age", "Size.mm", "NHG", "LN"),
                                 time_col       = "RFi_years",
                                 event_col      = "RFi_event") {
  
  build_formula <- function(vars) {
    as.formula(paste0("Surv(", time_col, ", ", event_col, ") ~ ", paste(vars, collapse = " + ")))
  }
  
  specs <- list(
    "Clinical only"          = clinical_vars,
    "MeRS + Clinical"        = c(mrs_col, clinical_vars),
    "MeRS + ROR"             = c(mrs_col, ror_col),
    "MeRS + ROR + Clinical"  = c(mrs_col, ror_col, clinical_vars)
  )
  
  models <- lapply(specs, function(vars) {
    survival::coxph(build_formula(vars), data = data)
  })
  
  models
}


# Forest plot of ALL covariates for ONE multivariable Cox model, ggforest-style
# (call once per specification -- e.g. once for "MeRS + Clinical", once for
# "MeRS + ROR", once for "MeRS + ROR + Clinical" -- to get three separate plots).
# Thin wrapper around survminer::ggforest(), which -- unlike a plain HR/CI dot
# plot -- also shows per-level N, HR (95% CI) as text, each term's p-value, and
# a global Wald test p-value at the bottom.
# NOTE: `data` must be the exact data frame the model was fit on (ggforest
# recomputes N per level/group from it), and any categorical predictor in
# `data` must already be a factor -- a numeric column (e.g. grade coded 1/2/3)
# will silently be treated as continuous by coxph, giving one row instead of
# one row per level.
plot_forest_ggforest <- function(cox_model, data, cohort = NULL, title = NULL,
                                 plot_dir = NULL, fname = NULL, ...) {
  
  plot_title <- if (!is.null(title)) title else "Multivariable Cox model"
  main_title <- paste0(cohort, if (!is.null(cohort)) ": " else "", plot_title)
  
  p <- survminer::ggforest(cox_model, data = data, main = main_title, ...)
  
  if (!is.null(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
    if (is.null(fname)) fname <- paste0("forest_", gsub("[^A-Za-z0-9]", "_", plot_title), ".pdf")
    n_terms <- length(coef(cox_model))
    ggsave(file.path(plot_dir, fname), p, width = 8, height = max(4, 0.45 * n_terms + 2))
    cat(sprintf("  Saved: %s\n", fname))
  }
  
  invisible(p)
}

################################################################################
# MULTIVARIABLE FINE-GRAY MODELS
################################################################################

compute_mvfg_models <- function(data,
                                mrs_col       = "MeRS",
                                ror_col       = "ROR_score",
                                clinical_vars = c("Age", "Size.mm", "NHG", "LN"),
                                time_col      = "time_to_CompRisk_event",
                                event_col     = "CompRisk_event_coded",
                                cause         = 1) {
  build_formula <- function(vars) {
    as.formula(
      paste0(
        "Hist(", time_col, ", ", event_col, ") ~ ",
        paste(vars, collapse = " + ")
      )
    )
  }
  specs <- list(
    "Clinical only"         = clinical_vars,
    "MeRS + Clinical"       = c(mrs_col, clinical_vars),
    "MeRS + ROR"            = c(mrs_col, ror_col),
    "MeRS + ROR + Clinical" = c(mrs_col, ror_col, clinical_vars)
  )
  models <- lapply(specs, function(vars) {
    riskRegression::FGR(
      formula = build_formula(vars),
      data    = data,
      cause   = cause
    )
  })
  
  models
}
################################################################################
# FOREST PLOT FOR MULTIVARIABLE FINE-GRAY MODEL
################################################################################

plot_forest_finegray <- function(fg_model, cohort = NULL, title = NULL,
                                 plot_dir = NULL, fname = NULL) {
  
  # Extract underlying cmprsk::crr fit
  fit <- fg_model$crrFit
  
  beta <- fit$coef
  se   <- sqrt(diag(fit$var))
  
  forest_data <- data.frame(
    term  = names(beta),
    sHR   = exp(beta),
    lower = exp(beta - 1.96 * se),
    upper = exp(beta + 1.96 * se),
    p     = 2 * pnorm(abs(beta / se), lower.tail = FALSE)
  )
  
  forest_data$term <- factor(
    forest_data$term,
    levels = rev(forest_data$term)
  )
  
  forest_data$label <- sprintf(
    "%.2f (%.2f–%.2f), p=%s",
    forest_data$sHR,
    forest_data$lower,
    forest_data$upper,
    ifelse(forest_data$p < 0.001, "<0.001",
           sprintf("%.3f", forest_data$p))
  )
  
  plot_title <- if (!is.null(title)) title else "Multivariable Fine-Gray model"
  main_title <- paste0(cohort, if (!is.null(cohort)) ": " else "", plot_title)
  
  text_x <- max(forest_data$upper) * 1.3
  
  p <- ggplot2::ggplot(
    forest_data,
    ggplot2::aes(x = sHR, y = term)
  ) +
    ggplot2::geom_vline(xintercept = 1, linetype = 2) +
    ggplot2::geom_errorbar(
      ggplot2::aes(xmin = lower, xmax = upper),
      width = 0.2
    ) +
    ggplot2::geom_point(size = 2.5) +
    ggplot2::geom_text(
      ggplot2::aes(x = text_x, label = label),
      hjust = 0,
      size = 3.3
    ) +
    ggplot2::scale_x_log10(
      limits = c(
        min(forest_data$lower) * 0.8,
        text_x * 4
      )
    ) +
    ggplot2::labs(
      title = main_title,
      x = "Subdistribution hazard ratio (sHR)",
      y = NULL
    ) +
    ggplot2::theme_bw()
  
  if (!is.null(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
    
    if (is.null(fname)) {
      fname <- paste0(
        "forest_fg_",
        gsub("[^A-Za-z0-9]", "_", plot_title),
        ".pdf"
      )
    }
    
    n_terms <- length(beta)
    
    ggplot2::ggsave(
      file.path(plot_dir, fname),
      p,
      width = 8,
      height = max(4, 0.45 * n_terms + 2)
    )
    
    cat(sprintf("  Saved: %s\n", fname))
  }
  
  invisible(p)
}

################################################################################
# 12. OBSERVED vs EXPECTED (O/E) TABLE
################################################################################

################################################################################
# OBSERVED vs EXPECTED (O/E) RATIO TABLE
################################################################################
compute_oe_table <- function(data, models, horizons,
                             time_col = "time_to_CompRisk_event",
                             event_col = "CompRisk_event_coded", cause = 1) {
  
  # Plain-name df to avoid the NSE/formula pitfall with prodlim()
  plain_df <- data.frame(time = data[[time_col]], status = data[[event_col]])
  overall_fit <- prodlim::prodlim(prodlim::Hist(time, status) ~ 1, data = plain_df)
  
  rows <- lapply(horizons, function(t) {
    obs_t <- as.numeric(predict(overall_fit, cause = cause, times = t, type = "cuminc"))
    row <- data.frame(time = t, observed = round(obs_t, 3))
    for (m in names(models)) {
      pred <- predictRisk(models[[m]], newdata = data, times = t, cause = cause)
      exp_val <- mean(pred, na.rm = TRUE)
      row[[paste0("expected_", m)]] <- round(exp_val, 3)
      row[[paste0("OE_", m)]]       <- round(obs_t / exp_val, 3)
    }
    row
  })
  do.call(rbind, rows)
}

################################################################################
# 13. DECISION CURVE ANALYSIS
################################################################################

################################################################################
# DECISION CURVE ANALYSIS (net benefit) -- competing-risks version,
# following van Geloven et al. 2022 (BMJ), Box 3
################################################################################

# Net benefit of a single model at a single threshold.
compute_net_benefit_single <- function(risk_pred, data, threshold, horizon,
                                       time_col = "time_to_CompRisk_event",
                                       event_col = "CompRisk_event_coded", cause = 1) {
  
  high_risk <- risk_pred >= threshold
  p_high    <- mean(high_risk, na.rm = TRUE)
  
  if (p_high == 0 || threshold >= 1) return(0)
  
  sub <- data.frame(
    time   = data[[time_col]][high_risk],
    status = data[[event_col]][high_risk]
  )
  
  # Aalen-Johansen cumulative incidence among the "treated" (predicted high-risk) group
  fit_high <- tryCatch(
    prodlim::prodlim(prodlim::Hist(time, status) ~ 1, data = sub),
    error = function(e) NULL
  )
  if (is.null(fit_high)) return(NA)
  
  obs_high <- as.numeric(predict(fit_high, cause = cause, times = horizon, type = "cuminc"))
  if (is.na(obs_high)) obs_high <- 0
  
  benefit <- obs_high * p_high              # correctly classified as high risk
  harm    <- (1 - obs_high) * p_high        # incorrectly classified as high risk
  odds    <- threshold / (1 - threshold)    # harm:benefit weight implied by the threshold
  
  benefit - harm * odds
}


# Full decision curve across a threshold range, for a set of models plus reference curves.
compute_decision_curve <- function(data, models, horizon, thresholds = seq(0.01, 0.50, by = 0.01),
                                   time_col = "time_to_CompRisk_event",
                                   event_col = "CompRisk_event_coded", cause = 1) {
  # models: named list of fitted FGR model objects
  
  plain_df <- data.frame(time = data[[time_col]], status = data[[event_col]])
  overall_fit <- prodlim::prodlim(prodlim::Hist(time, status) ~ 1, data = plain_df)
  obs_overall <- as.numeric(predict(overall_fit, cause = cause, times = horizon, type = "cuminc"))
  
  rows <- list()
  
  for (m in names(models)) {
    risk_pred <- predictRisk(models[[m]], newdata = data, times = horizon, cause = cause)
    for (pt in thresholds) {
      nb <- compute_net_benefit_single(risk_pred, data, pt, horizon, time_col, event_col, cause)
      rows[[length(rows) + 1]] <- data.frame(model = m, threshold = pt, net_benefit = nb)
    }
  }
  
  # Reference curves: treat all / treat none
  for (pt in thresholds) {
    odds <- pt / (1 - pt)
    nb_treat_all <- obs_overall - (1 - obs_overall) * odds
    rows[[length(rows) + 1]] <- data.frame(model = "Treat All",  threshold = pt, net_benefit = nb_treat_all)
    rows[[length(rows) + 1]] <- data.frame(model = "Treat None", threshold = pt, net_benefit = 0)
  }
  
  do.call(rbind, rows)
}


# Plot the decision curve, matching your project's ggplot aesthetics.
plot_decision_curve <- function(decision_curve_df, cohort = NULL, horizon = NULL,
                                model_colors = c("FGR_MRS" = "#2166AC",
                                                 "FGR_CLIN" = "#B2182B",
                                                 "FGR_COMBINED" = "#1B9E77"),
                                y_limits = NULL, plot_dir = NULL, fname = NULL) {
  
  ref_colors <- c("Treat All" = "grey40", "Treat None" = "grey70")
  all_colors <- c(model_colors, ref_colors)
  
  plot_data <- decision_curve_df
  plot_data$model <- factor(plot_data$model, levels = names(all_colors))
  is_reference <- plot_data$model %in% c("Treat All", "Treat None")
  
  if (is.null(y_limits)) {
    y_limits <- c(max(-0.05, min(plot_data$net_benefit, na.rm = TRUE)),
                  max(plot_data$net_benefit, na.rm = TRUE) * 1.1)
  }
  
  p <- ggplot(plot_data, aes(x = threshold, y = net_benefit, color = model, linetype = is_reference)) +
    geom_line(linewidth = 1.1) +
    scale_linetype_manual(values = c(`TRUE` = "dashed", `FALSE` = "solid"), guide = "none") +
    scale_color_manual(values = all_colors) +
    scale_y_continuous(limits = y_limits) +
    labs(
      title    = paste0(cohort, ": Decision Curve", if (!is.null(horizon)) paste0(" at ", horizon, " yr") else ""),
      subtitle = "Net benefit vs. risk threshold (competing-risks corrected)",
      x        = "Threshold probability", y = "Net benefit", color = "Model"
    ) +
    get_publication_theme() +
    theme(legend.position = "top")
  
  if (!is.null(plot_dir)) {
    dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
    if (is.null(fname)) fname <- paste0("decision_curve_", horizon, "yr.pdf")
    ggsave(file.path(plot_dir, fname), p, width = 7, height = 5)
    cat(sprintf("  Saved: %s\n", fname))
  }
  
  invisible(p)
}