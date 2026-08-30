################################################################################
#
# NESTED CROSS-VALIDATION HELPER FUNCTIONS
#
# Purpose:
#   Functions used by the Fine-Gray nested cross-validation pipeline.
#
# General utilities such as beta_to_m() and loadRData() are kept separately in:
#   ./src/common_utility_functions.R
#
# Required packages are loaded in the main nested-CV script.
#
################################################################################


################################################################################
# 1. DATA LOADING AND PREPARATION
################################################################################

# Load and align clinical and methylation training data.
load_training_data <- function(train_ids, beta_path, clinical_path) {
  
  # Load clinical data
  clinical_data <- read_csv(clinical_path, show_col_types = FALSE)
  clinical_data <- as.data.frame(clinical_data)
  rownames(clinical_data) <- clinical_data$Sample
  clinical_data <- clinical_data[train_ids, , drop = FALSE]
  
  # Load methylation data
  cat("Loading methylation data...\n")
  beta_matrix <- fread(beta_path, header = TRUE, data.table = FALSE)
  rownames(beta_matrix) <- beta_matrix[[1]]
  beta_matrix <- beta_matrix[, -1]
  
  # Transpose to samples x CpGs format
  cat("Transposing...\n")
  beta_matrix <- t(beta_matrix)
  beta_matrix <- beta_matrix[train_ids, , drop = FALSE]
  beta_matrix <- as.data.frame(beta_matrix)
  
  cat(sprintf("Loaded %d samples x %d CpGs\n", nrow(beta_matrix), ncol(beta_matrix)))
  
  return(list(
    beta_matrix = beta_matrix, 
    clinical_data = clinical_data
  ))
}


# Apply administrative censoring at a fixed follow-up time.
apply_admin_censoring <- function(df, time_col, event_col, time_cutoff) {
  
  mask <- df[[time_col]] > time_cutoff
  df[mask, time_col] <- time_cutoff
  df[mask, event_col] <- 0
  
  cat(sprintf("Applied censoring at %.1f for %s/%s (n=%d)\n", 
              time_cutoff, time_col, event_col, sum(mask)))
  
  return(df)
}

# One-hot encode categorical clinical variables.
onehot_encode_clinical <- function(clin, clin_categorical, fixed_levels = NULL) {
  
  levels_used <- list()
  
  for (var in clin_categorical) {
    
    if (!is.null(fixed_levels) && !is.null(fixed_levels[[var]])) {
      # Deployment: force the exact levels/reference used at training time.
      # Any category not seen in training becomes NA here.
      clin[[var]] <- factor(as.character(clin[[var]]), levels = fixed_levels[[var]])
      
    } else if (var == "LN") {
      all_levels <- unique(as.character(clin[[var]]))
      ref_first <- c("N0", setdiff(all_levels, "N0"))
      clin[[var]] <- factor(clin[[var]], levels = ref_first)
      
    } else if (var == "NHG") {
      all_levels <- sort(unique(as.character(clin[[var]])))
      clin[[var]] <- factor(clin[[var]], levels = all_levels)
      
    } else if (var %in% c("ER", "PR", "HER2")) {
      all_levels <- unique(as.character(clin[[var]]))
      if ("negative" %in% all_levels) {
        ref_first <- c("negative", setdiff(all_levels, "negative"))
      } else if ("0" %in% all_levels) {
        ref_first <- c("0", setdiff(all_levels, "0"))
      } else {
        ref_first <- sort(all_levels)
      }
      clin[[var]] <- factor(clin[[var]], levels = ref_first)
      
    } else {
      clin[[var]] <- as.factor(clin[[var]])
    }
    
    levels_used[[var]] <- levels(clin[[var]])
  }
  
  continuous_vars <- setdiff(colnames(clin), clin_categorical)
  clin_encoded <- if (length(continuous_vars) > 0) {
    clin[, continuous_vars, drop = FALSE]
  } else {
    data.frame(row.names = rownames(clin))
  }
  
  encoded_cols <- c()
  for (var in clin_categorical) {
    dummy_df <- as.data.frame(model.matrix(
      as.formula(paste("~", var)),
      data = clin
    ))
    dummy_df <- dummy_df[, -1, drop = FALSE]
    rownames(dummy_df) <- rownames(clin)
    
    encoded_cols <- c(encoded_cols, colnames(dummy_df))
    clin_encoded <- cbind(clin_encoded, dummy_df)
  }
  
  return(list(
    encoded_df   = clin_encoded, 
    encoded_cols = encoded_cols,
    levels_used  = levels_used   # NEW: capture levels actually used
  ))
}

################################################################################
# 2. FEATURE SELECTION AND PREPROCESSING
################################################################################

# Retain features above a specified variance quantile.
filter_by_variance <- function(X_train, variance_quantile = 0.75) {
  
  # Input validation
  if (ncol(X_train) == 0) {
    stop("X_train has no columns to filter")
  }
  if (variance_quantile < 0 || variance_quantile > 1) {
    stop("variance_quantile must be between 0 and 1")
  }
  
  # Calculate variance for each feature
  variances <- apply(X_train, 2, var, na.rm = TRUE)
  
  # Handle features with NA variance (all NA or constant)
  if (any(is.na(variances))) {
    n_na <- sum(is.na(variances))
    warning(sprintf("%d features have NA variance (all NA or constant). Removing them.", n_na))
    variances[is.na(variances)] <- -Inf  # Will be filtered out
  }
  
  # Find threshold and filter
  var_threshold <- quantile(variances, probs = variance_quantile, na.rm = TRUE)
  keep_var <- names(variances[variances >= var_threshold])
  X_filtered <- X_train[, keep_var, drop = FALSE]
  
  cat(sprintf("After variance filter (>= %.0fth percentile): %d features\n", 
              variance_quantile * 100, length(keep_var)))
  
  return(X_filtered)
}

# Apply variance filtering to features (with optional preserved variables).
prepare_filtered_features <- function(X, 
                                      vars_preserve = NULL, 
                                      variance_quantile = 0.75) {
  
  # Separate preserved vs filterable features
  if (!is.null(vars_preserve)) {
    is_preserved <- colnames(X) %in% vars_preserve
    X_preserved <- X[, is_preserved, drop = FALSE]
    X_to_filter <- X[, !is_preserved, drop = FALSE]
    n_preserved <- sum(is_preserved)
  } else {
    is_preserved <- rep(FALSE, ncol(X))
    X_preserved <- NULL
    X_to_filter <- X
    n_preserved <- 0
  }
  
  cat(sprintf("\n========== FEATURE FILTERING ==========\n"))
  cat(sprintf("Starting features: %d (preserved: %d, to filter: %d)\n", 
              ncol(X), n_preserved, ncol(X_to_filter)))
  
  # Variance Filtering
  cat(sprintf("\n--- Variance Filtering ---\n"))
  
  if (ncol(X_to_filter) > 0) {
    X_var_filtered <- filter_by_variance(
      X_to_filter, 
      variance_quantile = variance_quantile
    )
  } else {
    cat("No features to filter by variance (all preserved)\n")
    X_var_filtered <- X_to_filter
  }
  
  # Combine Filtered and Preserved Features
  if (!is.null(X_preserved) && ncol(X_preserved) > 0) {
    X_final <- cbind(X_var_filtered, X_preserved)
  } else {
    X_final <- X_var_filtered
  }
  
  cat(sprintf("\n========== FILTERING SUMMARY ==========\n"))
  cat(sprintf("Initial features:          %d\n", ncol(X)))
  cat(sprintf("After variance filter:     %d\n", ncol(X_var_filtered)))
  cat(sprintf("Preserved variables:       %d\n", n_preserved))
  cat(sprintf("TOTAL for modeling:        %d\n", ncol(X_final)))
  cat(sprintf("=======================================\n\n"))
  
  return(X_final)
}

# Create aligned training and test splits for nested cross-validation.
cv_data_prep <- function(X, clinical, train_idx, test_idx) {
  
  # Subset features
  X_train <- X[train_idx, , drop = FALSE]
  X_test  <- X[test_idx, , drop = FALSE]
  
  # Subset clinical data
  clinical_train <- clinical[train_idx, , drop = FALSE]
  clinical_test  <- clinical[test_idx, , drop = FALSE]
  
  return(list(
    X_train = X_train,
    X_test = X_test,
    clinical_train = clinical_train,
    clinical_test = clinical_test
  ))
}


# Scale training features and apply training parameters to test data.
scale_continuous_features <- function(X_train, X_test = NULL, dont_scale = NULL, 
                                      verbose = FALSE) {
  
  # Identify continuous columns
  cont_cols <- setdiff(colnames(X_train), dont_scale)
  
  # Scale continuous variables and extract parameters
  train_cont_scaled <- scale(X_train[, cont_cols, drop = FALSE])
  centers <- attr(train_cont_scaled, "scaled:center")
  scales  <- attr(train_cont_scaled, "scaled:scale")
  
  # Apply to training set
  X_train_scaled <- X_train
  X_train_scaled[, cont_cols] <- train_cont_scaled
  
  # Apply to test set using TRAINING parameters (prevents data leakage)
  if (!is.null(X_test)) {
    X_test_scaled <- X_test
    X_test_scaled[, cont_cols] <- scale(
      X_test[, cont_cols, drop = FALSE],
      center = centers,
      scale = scales
    )
  } else {
    X_test_scaled <- NULL
  }
  
  if (verbose) {
    cat(sprintf("Scaled %d continuous features\n", length(cont_cols)))
  }
  
  return(list(
    X_train_scaled = X_train_scaled,
    X_test_scaled = X_test_scaled,
    centers = centers,
    scales = scales,
    cont_cols = cont_cols
  ))
}


################################################################################
# 3. ELASTIC NET COX REGRESSION
################################################################################

# Cross-validate Cox elastic net models across an alpha grid.
cv_glmnet_alpha_grid <- function(X_train, y_train, alpha_grid, 
                                 penalty_factor = NULL, foldid = NULL, 
                                 family = "cox", seed = 123) {
  
  cv_results <- list()
  
  for (alpha_val in alpha_grid) {
    set.seed(seed)
    cv_fit <- cv.glmnet(
      x = as.matrix(X_train),
      y = y_train,
      family = family,
      alpha = alpha_val,
      penalty.factor = penalty_factor,
      foldid = foldid,
      standardize = TRUE
    )
    
    # Extract performance at optimal lambda
    perf_min <- cv_fit$cvm[cv_fit$lambda == cv_fit$lambda.min]
    perf_se <- cv_fit$cvsd[cv_fit$lambda == cv_fit$lambda.min]
    
    # Get selected features
    beta <- coef(cv_fit, s = "lambda.min")
    selected_features <- rownames(beta)[as.vector(beta != 0)]
    
    cv_results[[as.character(alpha_val)]] <- list(
      alpha = alpha_val,
      lambda = cv_fit$lambda.min,
      cvm_min = perf_min,
      cvm_se = perf_se,
      n_features = length(selected_features),
      features = selected_features,
      fit = cv_fit
    )
    
    cat(sprintf(
      "  Alpha=%.2f: CV-deviance=%.4f (SE=%.4f), Lambda=%.6f, Features=%d\n",
      alpha_val, perf_min, perf_se, cv_fit$lambda.min, length(selected_features)
    ))
  }
  
  return(cv_results)
}


# Tune alpha and lambda, then fit the final CoxNet model.
tune_and_fit_coxnet <- function(X_train, y_train, clinical_train, event_col,
                                alpha_grid, penalty_factor = NULL,
                                n_inner_folds = 5, seed = 123,
                                outcome_name = "outcome") {
  
  cat(sprintf("\n--- Inner CV: Tuning CoxNet for %s ---\n", outcome_name))
  
  # Create stratified inner folds based on event occurrence
  set.seed(seed)
  inner_folds <- createFolds(
    y = clinical_train[[event_col]],
    k = n_inner_folds,
    list = TRUE,
    returnTrain = FALSE
  )
  
  # Convert to foldid vector for cv.glmnet
  foldid <- rep(NA, nrow(X_train))
  for (i in 1:n_inner_folds) {
    foldid[inner_folds[[i]]] <- i
  }
  
  # Test each alpha value
  cv_results <- cv_glmnet_alpha_grid(
    X_train = X_train,
    y_train = y_train,
    alpha_grid = alpha_grid,
    penalty_factor = penalty_factor,
    foldid = foldid
  )
  
  # Select best hyperparameters based on CV deviance
  best_idx <- which.min(sapply(cv_results, function(x) x$cvm_min))
  best_result <- cv_results[[best_idx]]
  best_alpha <- best_result$alpha
  best_lambda <- best_result$lambda
  
  cat(sprintf("Best hyperparameters: alpha=%.2f, lambda=%.6f\n",
              best_alpha, best_lambda))
  
  # Fit final model on whole training set with best hyperparameters
  final_fit <- glmnet(
    x = as.matrix(X_train),
    y = y_train,
    family = "cox",
    alpha = best_alpha,
    lambda = best_lambda,
    penalty.factor = penalty_factor
  )
  
  return(list(
    cv_results = cv_results,
    best_result = best_result,
    best_alpha = best_alpha,
    best_lambda = best_lambda,
    final_fit = final_fit
  ))
}


# Extract non-zero coefficients from a fitted glmnet model.
extract_nonzero_coefs <- function(model_fit, sort_by_abs = TRUE) {
  
  coef_matrix <- coef(model_fit)
  
  # Filter to non-zero coefficients
  nonzero_mask <- as.vector(coef_matrix != 0)
  
  coef_df <- data.frame(
    feature = rownames(coef_matrix)[nonzero_mask],
    coefficient = as.vector(coef_matrix)[nonzero_mask]
  )
  
  # Sort by absolute coefficient value
  if (sort_by_abs) {
    coef_df <- coef_df[order(abs(coef_df$coefficient), decreasing = TRUE), ]
  }
  
  rownames(coef_df) <- NULL
  
  return(list(
    coef_df = coef_df,
    features = coef_df$feature
  ))
}


################################################################################
# 4. PENALIZED FINE-GRAY MODELING
################################################################################

# Evaluate one penalized Fine-Gray alpha value across lambda values.
evaluate_alpha_lambda_cv <- function(X_input, clinical_input,
                                     alpha, lambda_seq, eval_times,
                                     cr_time = "time_to_CompRisk_event",
                                     cr_event = "CompRisk_event_coded",
                                     penalty = "ENET",
                                     n_inner_folds = 3) {
  
  # Generate lambda sequence if not provided
  if (is.null(lambda_seq)) {
    lambda_seq <- 10^seq(log10(0.2), log10(0.001), length.out = 25)
  }
  
  # Create inner folds
  set.seed(123)
  inner_folds <- caret::createFolds(
    y = clinical_input[[cr_event]],
    k = n_inner_folds,
    list = TRUE,
    returnTrain = FALSE
  )
  
  # Matrix to store performance
  perf_mat <- matrix(NA_real_, nrow = n_inner_folds, ncol = length(lambda_seq))
  
  # Inner CV loop
  for (inner_k in seq_len(n_inner_folds)) {
    
    inner_val_idx <- inner_folds[[inner_k]]
    inner_train_idx <- setdiff(seq_len(nrow(X_input)), inner_val_idx)
    
    inner_data <- cv_data_prep(
      X = X_input,
      clinical = clinical_input,
      train_idx = inner_train_idx,
      test_idx = inner_val_idx
    )
    
    scale_res <- scale_continuous_features(
      X_train = inner_data$X_train,
      X_test = inner_data$X_test,
      dont_scale = NULL
    )
    
    fgr_inner_train <- cbind(
      inner_data$clinical_train[c(cr_time, cr_event)],
      scale_res$X_train_scaled
    )
    fgr_inner_val <- cbind(
      inner_data$clinical_test[c(cr_time, cr_event)],
      scale_res$X_test_scaled
    )
    
    feature_cols <- setdiff(colnames(fgr_inner_train), c(cr_time, cr_event))
    feature_matrix_train <- as.matrix(fgr_inner_train[, feature_cols])
    feature_matrix_val <- as.matrix(fgr_inner_val[, feature_cols])
    
    # Fit for this alpha across all lambdas
    fit_inner <- fastcmprsk::fastCrrp(
      Crisk(fgr_inner_train[[cr_time]], 
            fgr_inner_train[[cr_event]]) ~ feature_matrix_train,
      lambda = lambda_seq,
      penalty = penalty,
      alpha = alpha,
      standardize = FALSE
    )
    
    # Evaluate each lambda
    for (lam_idx in seq_along(lambda_seq)) {
      
      if (is.nan(fit_inner$coef[1, lam_idx]) || !fit_inner$converged[lam_idx]) {
        next
      }
      
      coefs_lambda <- fit_inner$coef[, lam_idx]
      eta_val <- as.vector(feature_matrix_val %*% coefs_lambda)
      
      score_data <- fgr_inner_val[, c(cr_time, cr_event)]
      score_data$risk_score <- eta_val
      
      score_res <- Score(
        list("risk_score" = score_data$risk_score),
        formula = Hist(time_to_CompRisk_event, CompRisk_event_coded) ~ 1,
        data = score_data,
        cause = 1,
        times = eval_times,
        metrics = "auc",
        cens.model = "cox"
      )
      
      perf_mat[inner_k, lam_idx] <- mean(score_res$AUC$score$AUC, na.rm = TRUE)
    }
  }
  
  # Find best lambda for this alpha
  mean_perf <- colMeans(perf_mat, na.rm = TRUE)
  best_lambda_idx <- which.max(mean_perf)
  best_lambda <- lambda_seq[best_lambda_idx]
  best_auc <- mean_perf[best_lambda_idx]
  
  # Count number of selected (non-zero) features at best lambda
  coefs_best <- fit_inner$coef[, best_lambda_idx]
  n_selected <- sum(abs(coefs_best) > 1e-8)
  
  # Print summary for this alpha
  cat(sprintf(
    "Alpha = %.2f | Best lambda = %.5g | Mean AUC = %.3f | N Selected = %d\n",
    alpha, best_lambda, best_auc, n_selected
  ))
  
  return(list(
    alpha = alpha,
    best_lambda = best_lambda,
    best_auc = best_auc
  ))
}


# Tune and fit a penalized Fine-Gray model.
fit_penalized_finegray_cv <- function(X_input, clinical_input, eval_times,
                                      cr_time = "time_to_CompRisk_event",
                                      cr_event = "CompRisk_event_coded",
                                      penalty = "ENET",
                                      alpha_seq = 0.5,
                                      lambda_seq = NULL,
                                      n_inner_folds = 3) {
  
  cat(sprintf("\n=== Penalized Fine-Gray with CV (%s) ===\n", penalty))
  
  # If only one alpha, just use it
  if (length(alpha_seq) == 1) {
    cat(sprintf("Using alpha = %.2f\n", alpha_seq))
    best_alpha <- alpha_seq
    cv_result <- evaluate_alpha_lambda_cv(
      X_input, clinical_input, 
      alpha = best_alpha,
      lambda_seq = lambda_seq,
      eval_times = eval_times,
      cr_time = cr_time,
      cr_event = cr_event,
      penalty = penalty,
      n_inner_folds = n_inner_folds
    )
    best_lambda <- cv_result$best_lambda
    
  } else {
    # If multiple alphas, search over them
    cat(sprintf("Searching over %d alpha values...\n", length(alpha_seq)))
    
    # Test each alpha
    results <- lapply(alpha_seq, function(a) {
      cat(sprintf("  Testing alpha = %.2f... ", a))
      res <- evaluate_alpha_lambda_cv(
        X_input, clinical_input,
        alpha = a,
        lambda_seq = lambda_seq,
        eval_times = eval_times,
        cr_time = cr_time,
        cr_event = cr_event,
        penalty = penalty,
        n_inner_folds = n_inner_folds
      )
      cat(sprintf("best lambda = %.4f, AUC = %.3f\n", res$best_lambda, res$best_auc))
      return(res)
    })
    
    # Pick best alpha
    aucs <- sapply(results, `[[`, "best_auc")
    best_idx <- which.max(aucs)
    best_alpha <- results[[best_idx]]$alpha
    best_lambda <- results[[best_idx]]$best_lambda
    
    cat(sprintf("\nBest: alpha = %.2f, lambda = %.4f, AUC = %.3f\n",
                best_alpha, best_lambda, aucs[best_idx]))
  }
  
  # Refit on full data
  cat("\nRefitting on full training set...\n")
  
  scale_res_full <- scale_continuous_features(
    X_train = X_input, 
    X_test = NULL, 
    dont_scale = NULL
  )
  
  fgr_train_final <- cbind(
    clinical_input[c(cr_time, cr_event)],
    scale_res_full$X_train_scaled
  )
  
  feature_cols <- setdiff(colnames(fgr_train_final), c(cr_time, cr_event))
  feature_matrix_final <- as.matrix(fgr_train_final[, feature_cols])
  
  final_model <- fastcmprsk::fastCrrp(
    Crisk(fgr_train_final[[cr_time]], 
          fgr_train_final[[cr_event]]) ~ feature_matrix_final,
    lambda = best_lambda,
    penalty = penalty,
    alpha = best_alpha,
    standardize = FALSE
  )
  
  final_coefs <- final_model$coef[, 1]
  all_features <- colnames(feature_matrix_final)
  selected_idx <- abs(final_coefs) > 1e-8
  
  cat(sprintf("Selected %d/%d features\n", sum(selected_idx), length(all_features)))
  
  results_df <- data.frame(
    feature = all_features,
    pFG_coefficient = final_coefs,
    selected = selected_idx,
    scale_center = scale_res_full$centers[all_features],
    scale_scale = scale_res_full$scales[all_features],
    stringsAsFactors = FALSE
  )
  
  return(list(
    model = final_model,
    results_table = results_df,
    best_alpha = best_alpha,
    best_lambda = best_lambda
  ))
}


# Calculate the methylation risk score using fixed scaling and coefficients.
calculate_methylation_risk_score <- function(X_data,
                                             cpg_coefficients,
                                             scaling_params,
                                             verbose = TRUE) {
  
  # Input validation
  if (!is.vector(cpg_coefficients) || is.null(names(cpg_coefficients))) {
    stop("cpg_coefficients must be a named numeric vector")
  }
  
  cpg_names <- names(cpg_coefficients)
  n_cpgs <- length(cpg_names)
  
  # Check that all required CpGs are in the data
  missing_cpgs <- setdiff(cpg_names, colnames(X_data))
  if (length(missing_cpgs) > 0) {
    stop(sprintf("Missing CpGs in X_data: %s", 
                 paste(missing_cpgs, collapse = ", ")))
  }
  
  # Extract relevant CpGs (in correct order matching coefficients)
  X_cpgs <- X_data[, cpg_names, drop = FALSE]
  
  if (verbose) {
    cat(sprintf("\n--- Calculating Methylation Risk Score ---\n"))
    cat(sprintf("  Number of CpGs: %d\n", n_cpgs))
    cat(sprintf("  Number of samples: %d\n", nrow(X_cpgs)))
  }
  
  # Validate scaling parameters
  if (is.null(scaling_params$center) || is.null(scaling_params$scale)) {
    stop("scaling_params must contain 'center' and 'scale' vectors")
  }
  
  # Verify CpG names match
  if (!all(cpg_names %in% names(scaling_params$center))) {
    stop("CpG names in coefficients don't match scaling parameters")
  }
  
  # Apply scaling with provided parameters
  X_cpgs_scaled <- scale(
    X_cpgs, 
    center = scaling_params$center[cpg_names],
    scale = scaling_params$scale[cpg_names]
  )
  
  if (verbose) {
    cat("  Scaling: Using provided parameters\n")
  }
  
  # Calculate MRS (weighted sum of scaled CpGs)
  # Ensure coefficients are in same order as columns
  coefs_ordered <- cpg_coefficients[colnames(X_cpgs_scaled)]
  
  # Calculate weighted sum (linear predictor)
  mrs <- as.vector(as.matrix(X_cpgs_scaled) %*% coefs_ordered)
  
  if (verbose) {
    cat(sprintf("  MRS range: [%.3f, %.3f]\n", 
                min(mrs, na.rm = TRUE), 
                max(mrs, na.rm = TRUE)))
  }
  
  return(list(
    mrs = mrs,
    input_scaling_params = scaling_params,
    input_cpg_coefs = cpg_coefficients
  ))
}


################################################################################
# 5. FINE-GRAY MODEL FITTING AND EVALUATION
################################################################################

################################################################################
# 5. UNPENALIZED FINE-GRAY MODELING
################################################################################

# Fit an unpenalized Fine-Gray competing-risks model.
fit_fine_gray_model <- function(fgr_data, cr_time, cr_event, cause = 1) {
  
  cat(sprintf("\n--- Fitting Fine-Gray Model ---\n"))
  
  # Identify feature columns by excluding outcome columns
  feature_cols <- setdiff(colnames(fgr_data), c(cr_time, cr_event))
  
  # Build model formula
  formula_str <- sprintf(
    "Hist(%s, %s) ~ %s",
    cr_time,
    cr_event,
    paste(feature_cols, collapse = " + ")
  )
  
  # Convert string to formula object
  formula_fg <- as.formula(formula_str)
  
  # Fit the Fine-Gray model
  fgr_model <- FGR(
    formula = formula_fg,
    data = fgr_data,
    cause = cause
  )
  
  cat(sprintf("Fine-Gray model fitted with %d features\n", length(feature_cols)))
  
  return(list(
    model = fgr_model,
    formula = formula_fg
  ))
}


################################################################################
# 6. PERFORMANCE AGGREGATION AND STABILITY
################################################################################

# Aggregate outer-fold performance for one Fine-Gray model.
aggregate_cv_performance_threefg <- function(outer_fold_results, 
                                             model_name = "FGR_COMBINED",
                                             round_digits = 3, 
                                             conf_level = 0.95,
                                             verbose = TRUE) {
  
  if (verbose) {
    cat(sprintf("\n========== AGGREGATED PERFORMANCE: %s ==========\n", model_name))
  }
  
  # Extract performance dataframes from all folds for specified model
  performance_list <- lapply(outer_fold_results, function(fold) {
    perf_df <- fold$unpenalized_fgs$performances
    # Filter to just this model
    perf_df[perf_df$model == model_name, , drop = FALSE]
  })
  
  all_performance <- do.call(rbind, performance_list)
  
  # Check if we got any results
  if (nrow(all_performance) == 0) {
    stop(sprintf("No performance data found for model '%s'. Available models: %s", 
                 model_name, 
                 paste(unique(outer_fold_results[[1]]$unpenalized_fgs$performances$model), 
                       collapse = ", ")))
  }
  
  # Extract number of features in each fold's pFG model (MRS score)
  n_features_per_fold <- sapply(outer_fold_results, function(fold) {
    coef_df <- fold$penalized_fg$coefficients
    sum(coef_df$pen_fg_coef != 0)
  })
  
  # Add feature count column
  all_performance$n_fg_features <- n_features_per_fold
  
  # Calculate feature count statistics
  feature_row <- data.frame(
    metric = "n_fg_features",
    mean = round(mean(n_features_per_fold), 1),
    se = round(sd(n_features_per_fold) / sqrt(length(n_features_per_fold)), 1),
    sd = round(sd(n_features_per_fold), 1),
    ci_lower = min(n_features_per_fold),
    ci_upper = max(n_features_per_fold)
  )
  
  # Get metric column names (exclude 'model' and 'n_fg_features')
  metric_cols <- setdiff(names(all_performance), c("model", "n_fg_features"))
  
  # Calculate summary statistics for each metric
  performance_summary <- data.frame(
    metric = metric_cols,
    mean = sapply(metric_cols, function(col) mean(all_performance[[col]], na.rm = TRUE)),
    se = sapply(metric_cols, function(col) {
      sd(all_performance[[col]], na.rm = TRUE) / sqrt(nrow(all_performance))
    }),
    sd = sapply(metric_cols, function(col) sd(all_performance[[col]], na.rm = TRUE))
  )
  
  # Round to specified decimal places
  performance_summary[, c("mean", "se", "sd")] <- 
    round(performance_summary[, c("mean", "se", "sd")], round_digits)
  
  # Add confidence intervals
  z_score <- qnorm(1 - (1 - conf_level) / 2)
  performance_summary$ci_lower <- round(
    performance_summary$mean - z_score * performance_summary$se, round_digits
  )
  performance_summary$ci_upper <- round(
    performance_summary$mean + z_score * performance_summary$se, round_digits
  )
  
  # Combine: feature row first, then performance metrics
  performance_summary <- rbind(feature_row, performance_summary)
  rownames(performance_summary) <- NULL
  
  # Print results
  if (verbose) {
    cat("\nIndividual Fold Performance:\n")
    print(all_performance)
    
    cat(sprintf("\nPerformance Summary (Mean ± SE, %d%% CI):\n", conf_level * 100))
    for (i in 1:nrow(performance_summary)) {
      metric_name <- performance_summary$metric[i]
      
      # Special formatting for feature count row (shows range instead of CI)
      if (metric_name == "n_fg_features") {
        cat(sprintf("%15s: %.1f ± %.1f (range: %d - %d)\n",
                    metric_name,
                    performance_summary$mean[i],
                    performance_summary$se[i],
                    performance_summary$ci_lower[i],
                    performance_summary$ci_upper[i]))
      } else {
        cat(sprintf("%15s: %.3f ± %.3f (95%% CI: %.3f - %.3f)\n",
                    metric_name,
                    performance_summary$mean[i],
                    performance_summary$se[i],
                    performance_summary$ci_lower[i],
                    performance_summary$ci_upper[i]))
      }
    }
  }
  
  return(list(
    summary = performance_summary,
    all_folds = all_performance
  ))
}


# Assess CpG selection and coefficient stability across outer folds.
assess_finegray_stability_threefg <- function(outer_fold_results, verbose = TRUE) {
  
  # Setup
  n_folds <- length(outer_fold_results)
  
  # Extract penalized FG coefficient tables from all folds
  # UPDATED: Changed from coefficients_table to coefficients
  coef_list <- lapply(outer_fold_results, function(fold) {
    fold$penalized_fg$coefficients
  })
  
  # Get all unique CpGs selected across any fold
  all_cpgs <- unique(unlist(lapply(coef_list, function(df) df$feature)))
  
  # Build combined table (one row per CpG)
  combined_table <- do.call(rbind, lapply(all_cpgs, function(cpg) {
    
    # Extract penalized FG coefficients for this CpG from each fold
    pen_fg_coefs <- sapply(coef_list, function(df) {
      cpg_idx <- which(df$feature == cpg)
      if (length(cpg_idx) == 0) return(NA)  # NA if not selected
      df$pen_fg_coef[cpg_idx]
    })
    
    # Binary selection indicators (NA means not selected)
    is_selected <- as.numeric(!is.na(pen_fg_coefs))
    
    # Selection statistics
    n_selected <- sum(is_selected)
    selection_freq <- n_selected / n_folds
    
    # Count positive/negative coefficients (only for selected folds)
    selected_coefs <- pen_fg_coefs[!is.na(pen_fg_coefs)]
    n_positive <- sum(selected_coefs > 0)
    n_negative <- sum(selected_coefs < 0)
    
    # Coefficient statistics (only for folds where selected)
    if (length(selected_coefs) > 0) {
      direction_consistent <- all(selected_coefs > 0) | all(selected_coefs < 0)
      mean_coef <- mean(selected_coefs)
      sd_coef <- sd(selected_coefs)
      median_coef <- median(selected_coefs)
    } else {
      direction_consistent <- FALSE
      mean_coef <- NA
      sd_coef <- NA
      median_coef <- NA
    }
    
    # Build complete row
    row_df <- data.frame(
      feature = cpg,
      n_selected = n_selected,
      selection_freq = round(selection_freq, 3),
      direction_consistent = direction_consistent,
      n_positive = n_positive,
      n_negative = n_negative,
      mean_coef = round(mean_coef, 4),
      median_coef = round(median_coef, 4),
      sd_coef = round(sd_coef, 4),
      stringsAsFactors = FALSE
    )
    
    # Add fold selection indicators (0/1)
    fold_selection_df <- as.data.frame(t(is_selected))
    colnames(fold_selection_df) <- paste0("Fold", 1:n_folds, "_selected")
    
    # Add fold coefficients (actual values or NA)
    fold_coef_df <- as.data.frame(t(pen_fg_coefs))
    colnames(fold_coef_df) <- paste0("Fold", 1:n_folds, "_coef")
    
    cbind(row_df, fold_selection_df, fold_coef_df)
  }))
  
  # Sort by selection frequency, then by absolute mean coefficient
  combined_table <- combined_table[order(
    combined_table$selection_freq,
    abs(combined_table$mean_coef),
    decreasing = TRUE,
    na.last = TRUE
  ), ]
  rownames(combined_table) <- NULL
  
  # Split into three outputs
  # 1. Metrics table: CpG + statistics (no fold columns)
  metric_cols <- c("feature", "n_selected", "selection_freq",
                   "direction_consistent", "n_positive", "n_negative", 
                   "mean_coef", "median_coef", "sd_coef")
  stability_metrics <- combined_table[, metric_cols]
  
  # 2. Selection matrix: CpG + fold selections (0/1)
  fold_selection_cols <- grep("_selected$", names(combined_table), value = TRUE)
  selection_matrix <- combined_table[, c("feature", fold_selection_cols)]
  
  # 3. Coefficient matrix: CpG + fold coefficients (actual values)
  fold_coef_cols <- grep("_coef$", names(combined_table), value = TRUE)
  coefficient_matrix <- combined_table[, c("feature", fold_coef_cols)]
  
  # Print summary (if requested)
  if (verbose) {
    cat("\n========== PENALIZED FINE-GRAY CpG STABILITY ==========\n")
    cat(sprintf("Total folds: %d\n\n", n_folds))
    cat(sprintf("CpGs ever selected: %d\n", 
                sum(stability_metrics$n_selected > 0)))
    cat(sprintf("Direction-consistent CpGs: %d\n", 
                sum(stability_metrics$direction_consistent, na.rm = TRUE)))
    cat(sprintf("CpGs selected in all folds: %d\n", 
                sum(stability_metrics$selection_freq == 1)))
    cat(sprintf("CpGs selected in ≥80%% folds: %d\n", 
                sum(stability_metrics$selection_freq >= 0.8)))
    cat(sprintf("CpGs selected in ≥40%% folds: %d\n\n", 
                sum(stability_metrics$selection_freq >= 0.4)))
    
    # Show most stable CpGs (selected in at least 40% of folds)
    stable_cpgs <- stability_metrics[stability_metrics$selection_freq >= 0.4, ]
    
    if (nrow(stable_cpgs) > 0) {
      cat("Most stable CpGs (≥40% selection frequency):\n")
      print(stable_cpgs)
    } else {
      cat("No CpGs selected in ≥40% of folds\n")
    }
    
    cat("\n")
  }
  
  return(list(
    stability_metrics = stability_metrics,
    selection_matrix = selection_matrix,
    coefficient_matrix = coefficient_matrix
  ))
}


################################################################################
# END OF HELPER FUNCTIONS
################################################################################
compute_risk_cutoffs <- function(model, model_data, fgr_data,
                                 cutoff_time_points,
                                 model_label = NULL,
                                 output_dir  = NULL) {
  cutoffs    <- list()
  diag_rows  <- list()
  
  # Only save real output if a label + output dir are given -- otherwise
  # behaves exactly as before (plot discarded via pdf(NULL))
  save_plots <- !is.null(model_label) && !is.null(output_dir)
  
  if (save_plots) {
    plot_outfile <- file.path(output_dir, paste0("predictiveness_curve_", model_label, ".pdf"))
    pdf(plot_outfile, width = 6, height = 6, onefile = TRUE)  # one file, one page per time point
  }
  
  for (t in cutoff_time_points) {
    risk <- as.numeric(
      predictRisk(model, newdata = fgr_data, times = t, cause = 1)[, 1]
    )
    
    if (!save_plots) pdf(NULL)  # suppress, as before
    
    threshold <- plotpredictiveness(
      risk   = risk,
      marker = risk,
      status = fgr_data$RFi_event
    )
    
    if (save_plots) {
      # plotpredictiveness() has no time-point label built in -- add one
      # while the page is still open, so each page in the PDF is identifiable
      title(sub = paste0(model_label, " | ", t, "-year"))
    } else {
      dev.off()
    }
    
    risk_group <- ifelse(risk >= as.numeric(threshold), "High risk", "Low risk")
    counts     <- table(factor(risk_group, levels = c("High risk", "Low risk")))
    
    cutoffs[[paste0(t, "_year")]] <- unname(as.numeric(threshold))
    diag_rows[[length(diag_rows) + 1]] <- data.frame(
      model            = model_label,
      time             = t,
      threshold_value  = as.numeric(threshold),
      threshold_pctile = as.numeric(gsub("%", "", names(threshold))),
      n_high           = as.integer(counts["High risk"]),
      n_low            = as.integer(counts["Low risk"])
    )
  }
  
  if (save_plots) dev.off()
  
  diagnostics <- do.call(rbind, diag_rows)
  
  if (save_plots) {
    csv_outfile <- file.path(output_dir, paste0("risk_cutoffs_", model_label, ".csv"))
    write.csv(diagnostics, csv_outfile, row.names = FALSE)
    cat(sprintf("  Saved: %s\n", plot_outfile))
    cat(sprintf("  Saved: %s\n", csv_outfile))
  }
  
  list(
    cutoffs     = cutoffs,
    diagnostics = diagnostics
  )
}


plotpredictiveness <- function(risk,marker,status){
  xlim <- c(0,100)
  breaks = seq(xlim[1], xlim[2], length.out = 5)
  k <- length(risk)
  x1<- sort(marker)
  y1 <- (((1:k)*100)/k)
  z <- sort(risk)
  prev<-sum(status)/length(status)
  Qt<-y1[which.min(abs(z-prev))]
  Tr<-quantile(x1, Qt/100)
  plot(y1,z,type='l',xlab="(%)population \n marker Value",ylab="Risk given marker (%)",main="Estimating the predictiveness curve of a continuous biomarker",
       ylim=c(0,1),axes=FALSE)
  axis(1,at= c(seq(from=0,to=100,by=20),Qt), label = c(seq(from=0,to=100,by=20),round(Qt, 2)))
  axis(2,at=seq(from=0,to=1,by=0.2),labels=seq(from=0,to=1,by=0.2)*100,las=2)
  axis(1,at= c(breaks,Qt), label = round(c(quantile(x1, prob = breaks/100),Tr), 2),pos=-0.26)
  abline(h=prev,col="blue",lty=2)
  abline(v=Qt,col="blue",lty=2)
  return(Threshold=Tr)
}

calculate_methylation_risk_score <- function(X_data,
                                             cpg_coefficients,
                                             scaling_params,
                                             verbose = TRUE) {
  
  # Input validation
  if (!is.vector(cpg_coefficients) || is.null(names(cpg_coefficients))) {
    stop("cpg_coefficients must be a named numeric vector")
  }
  
  cpg_names <- names(cpg_coefficients)
  n_cpgs <- length(cpg_names)
  
  # Check that all required CpGs are in the data
  missing_cpgs <- setdiff(cpg_names, colnames(X_data))
  if (length(missing_cpgs) > 0) {
    stop(sprintf("Missing CpGs in X_data: %s", 
                 paste(missing_cpgs, collapse = ", ")))
  }
  
  # Extract relevant CpGs (in correct order matching coefficients)
  X_cpgs <- X_data[, cpg_names, drop = FALSE]
  
  if (verbose) {
    cat(sprintf("\n--- Calculating Methylation Risk Score ---\n"))
    cat(sprintf("  Number of CpGs: %d\n", n_cpgs))
    cat(sprintf("  Number of samples: %d\n", nrow(X_cpgs)))
  }
  
  # Validate scaling parameters
  if (is.null(scaling_params$center) || is.null(scaling_params$scale)) {
    stop("scaling_params must contain 'center' and 'scale' vectors")
  }
  
  # Verify CpG names match
  if (!all(cpg_names %in% names(scaling_params$center))) {
    stop("CpG names in coefficients don't match scaling parameters")
  }
  
  # Apply scaling with provided parameters
  X_cpgs_scaled <- scale(
    X_cpgs, 
    center = scaling_params$center[cpg_names],
    scale = scaling_params$scale[cpg_names]
  )
  
  if (verbose) {
    cat("  Scaling: Using provided parameters\n")
  }
  
  # Calculate MRS (weighted sum of scaled CpGs)
  # Ensure coefficients are in same order as columns
  coefs_ordered <- cpg_coefficients[colnames(X_cpgs_scaled)]
  
  # Calculate weighted sum (linear predictor)
  mrs <- as.vector(as.matrix(X_cpgs_scaled) %*% coefs_ordered)
  
  if (verbose) {
    cat(sprintf("  MRS range: [%.3f, %.3f]\n", 
                min(mrs, na.rm = TRUE), 
                max(mrs, na.rm = TRUE)))
  }
  
  return(list(
    mrs = mrs,
    input_scaling_params = scaling_params,
    input_cpg_coefs = cpg_coefficients
  ))
}

