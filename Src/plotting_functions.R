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


# 
# plot_time_dependent_auc <- function(perf_results, models = NULL, cohort = NULL,
#                                     legend = NULL, x_max = 10, plot_dir = NULL) {
#   if (is.null(models)) models <- names(perf_results)
#   
#   auc_list <- lapply(models, function(m) {
#     df     <- perf_results[[m]]$summary
#     auc_df <- df[grep("^auc_", df$metric), ]
#     auc_df$time  <- as.numeric(gsub("auc_(\\d+)yr", "\\1", auc_df$metric))
#     auc_df$model <- m
#     auc_df
#   })
#   auc_metrics <- do.call(rbind, auc_list)
#   
#   if (nrow(auc_metrics) == 0) {
#     warning("No AUC metrics found.")
#     return(invisible(NULL))
#   }
#   
#   model_colors <- c(
#     "FGR_MRS"      = "#2166AC",
#     "FGR_CLIN"     = "#B2182B",
#     "FGR_COMBINED" = "#1B9E77"
#   )
#   
#   p <- ggplot(auc_metrics, aes(x = time, y = mean, color = model, fill = model)) +
#     geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.15, color = NA) +
#     geom_line(linewidth = 1.2) +
#     geom_point(size = 2.5) +
#     geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray40", alpha = 0.7) +
#     scale_x_continuous(breaks = 1:x_max, limits = c(1, x_max)) +
#     scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.1)) +
#     scale_color_manual(values = model_colors) +
#     scale_fill_manual(values = model_colors) +
#     labs(
#       title    = paste0(cohort, ": Time-Dependent Discrimination"),
#       subtitle = sprintf("Discrimination across %d-year follow-up (mean ± 95%% CI)", max(auc_metrics$time)),
#       x        = "Time Since Diagnosis (years)",
#       y        = "Time-dependent AUC",
#       color    = "Model",
#       fill     = "Model"
#     ) +
#     get_publication_theme() +
#     theme(
#       plot.caption    = element_text(hjust = 0, size = 9, color = "gray40"),
#       legend.position = if (is.null(legend)) "none" else "top"
#     )
#   
#   if (!is.null(plot_dir)) {
#     if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
#     ggsave(file.path(plot_dir, "time_dependent_auc.pdf"), p, width = 8, height = 5)
#     cat(sprintf("  Saved: time_dependent_auc.pdf \n"))
#   }
#   
#   invisible(p)
# }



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




