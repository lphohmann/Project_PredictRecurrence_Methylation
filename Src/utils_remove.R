install_and_load <- function(package) {
  if (!require(package, character.only = TRUE)) {
    install.packages(package)
    library(package, character.only = TRUE)
  }
}


impute_clinical_data <- function(data, 
                                  vars_to_impute,
                                  complete_vars,
                                  binary_vars = NULL,
                                  ordered_vars = NULL,
                                  maxit = 10,
                                  seed = 13) {
  
  all_vars <- c(vars_to_impute, complete_vars)

  # Print missingness before
  cat("\n=== Missingness BEFORE imputation ===\n")
  missing_counts <- colSums(is.na(data[vars_to_impute]))
  print(missing_counts)
  cat("Total missing:", sum(missing_counts), "\n")
  
  # Prepare data for MICE
  data_for_mice <- data[, all_vars, drop = FALSE]
  
  # Set up imputation methods
  # Default is PMM for continuous variables
  methods <- make.method(data_for_mice)
  
  # Override methods for categorical variables
  if (!is.null(binary_vars)) {
    for (var in binary_vars) {
      if (var %in% names(methods)) {
        methods[var] <- "logreg"
      }
    }
  }
  
  if (!is.null(ordered_vars)) {
    for (var in ordered_vars) {
      if (var %in% names(methods)) {
        methods[var] <- "polr"
      }
    }
  }
  
  # Print methods being used
  cat("\nImputation methods:\n")
  impute_methods <- methods[vars_to_impute]
  impute_methods <- impute_methods[impute_methods != ""]  # Remove empty ones
  print(impute_methods)
  
  # Run MICE
  cat("\nRunning MICE imputation (maxit =", maxit, ")...\n")
  
  mice_result <- mice(data_for_mice, 
                      m = 1,
                      maxit = maxit,
                      method = methods,
                      seed = seed,
                      printFlag = FALSE)
  
  # Check for logged events (problems during imputation)
  if (!is.null(mice_result$loggedEvents)) {
    cat("\nWARNING: MICE logged", nrow(mice_result$loggedEvents), "events:\n")
    print(mice_result$loggedEvents)
  }
  
  # Get imputed data
  imputed_data <- complete(mice_result, action = 1)
  
  # Replace missing values in original data
  result <- data
  for (var in vars_to_impute) {
    result[[var]][is.na(data[[var]])] <- imputed_data[[var]][is.na(data[[var]])]
  }
  
  # Print missingness after
  cat("\n=== Missingness AFTER imputation ===\n")
  missing_counts_after <- colSums(is.na(result[vars_to_impute]))
  print(missing_counts_after)
  cat("Total missing:", sum(missing_counts_after), "\n")
  
  # Warn if any variables still have missing values
  still_missing <- vars_to_impute[missing_counts_after > 0]
  if (length(still_missing) > 0) {
    cat("\nWARNING: These variables still have missing values:\n")
    print(missing_counts_after[still_missing])
    cat("Consider adding more predictors or using fallback imputation.\n")
  }
  
  cat("\n")
  return(result)
}

# loads RData data file and allows to assign it directly to variable
loadRData <- function(file.path){
  load(file.path)
  get(ls()[ls() != "file.path"])
}

# convert beta-value to m-value
beta2m <- function(beta) {
  m <- log2(beta/(1-beta))
  return(m)
}

# convert m-value to beta-value
m2beta <- function(m) {
  beta <- 2^m / (2^m + 1)
  return(beta)
}

## risk: an object class of "get_risk"  
## marker the continuous biomarquer 
## status the event for a binary outcome or status for a time-to-event oucome.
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

## a ’formula’ object consisting of outcome ~ markers and covariables 
## The outcome can be binary or a ’Surv’ object for time-to-event outcomes
## data.frame object used to fit and evaluate the model.
## prediction time used only when the outcome is a time-to-event Surv object
get_risk <- function(formula,data,prediction.time=NULL,family){
  event.name <- as.character(formula[[2]])
  if(event.name[[1]] == "Surv"){
    cox <- do.call(coxph,list(formula,data))
    sfit.a0 <- survfit(cox,newdata=data,se.fit = FALSE, conf.type = "none")
    if(prediction.time==0){
    return( c(1-summary(sfit.a0)$surv))
    }
    return( c(1-summary(sfit.a0,times=prediction.time)$surv))
  }
  else{
    yy <- data[[event.name]]
    if(  length(unique(yy))==2){
          outcome = "binary"
        family = binomial(link ="logit")
      #event = data[[as.character(formula[[2]])]]
      myglm<- glm(formula, data = data, family=family)
    return(myglm$fitted.value)
   
    }    
  }  
} 

# variance filter for CpGs
# Tumor cell content correction

##
load_clinical_data <- function(train_ids, clinical_path) {
  cat("Loading clinical data...\n")
  clinical_data <- read_csv(clinical_path, show_col_types = FALSE)
  clinical_data <- as.data.frame(clinical_data)
  rownames(clinical_data) <- clinical_data$Sample
  clinical_data <- clinical_data[train_ids, , drop = FALSE]
  
  cat(sprintf("Loaded clinical data for %d samples\n", nrow(clinical_data)))
  return(clinical_data)
}


load_expression_data <- function(train_ids, expr_path,
                                 log_transform = TRUE, min_tpm = 1, min_frac_samples = 0.2) {
  
  cat("Loading gene expression (TPM) data...\n")
  expr_matrix <- fread(expr_path, header = TRUE, data.table = FALSE)
  
  # Guard against duplicate gene identifiers before they become rownames
  gene_ids <- expr_matrix[["GENE_ID"]]
  if (any(duplicated(gene_ids))) {
    stop("Duplicate gene identifiers found in GENE_ID column — resolve before proceeding.")
  }
  rownames(expr_matrix) <- gene_ids
  expr_matrix[["GENE_ID"]] <- NULL
  
  # Transpose to samples x genes format
  cat("Transposing...\n")
  expr_matrix <- t(expr_matrix)
  expr_matrix <- expr_matrix[train_ids, , drop = FALSE]
  expr_matrix <- as.data.frame(expr_matrix)
  
  # Filter lowly-expressed genes
  keep <- colMeans(expr_matrix >= min_tpm) >= min_frac_samples
  cat(sprintf("Filtering: keeping %d / %d genes (TPM >= %g in >= %.0f%% of samples)\n",
              sum(keep), ncol(expr_matrix), min_tpm, min_frac_samples * 100))
  expr_matrix <- expr_matrix[, keep, drop = FALSE]
  
  # Log-transform to stabilize variance (TPM is right-skewed, unlike M-values)
  if (log_transform) {
    cat("Applying log2(TPM + 1) transform...\n")
    expr_matrix <- log2(expr_matrix + 1)
  }
  
  cat(sprintf("Loaded %d samples x %d genes\n", nrow(expr_matrix), ncol(expr_matrix)))
  return(expr_matrix)
}

apply_admin_censoring <- function(df, time_col, event_col, time_cutoff) {
  
  mask <- df[[time_col]] > time_cutoff
  df[mask, time_col] <- time_cutoff
  df[mask, event_col] <- 0
  
  cat(sprintf("Applied censoring at %.1f for %s/%s (n=%d)\n", 
              time_cutoff, time_col, event_col, sum(mask)))
  
  return(df)
}


onehot_encode_clinical <- function(clin, clin_categorical) {
  
  # Set factor levels for categorical variables
  for (var in clin_categorical) {
    if (var == "LN") {
      # Ensure N0 is reference, include any other levels present
      all_levels <- unique(as.character(clin[[var]]))
      ref_first <- c("N0", setdiff(all_levels, "N0"))
      clin[[var]] <- factor(clin[[var]], levels = ref_first)
      
    } else if (var == "NHG") {
      # Use natural ordering (1, 2, 3, ...)
      all_levels <- sort(unique(as.character(clin[[var]])))
      clin[[var]] <- factor(clin[[var]], levels = all_levels)
      
    } else if (var %in% c("ER", "PR", "HER2")) {
      # For receptor status: negative as reference
      all_levels <- unique(as.character(clin[[var]]))
      if ("negative" %in% all_levels) {
        ref_first <- c("negative", setdiff(all_levels, "negative"))
      } else if ("0" %in% all_levels) {
        ref_first <- c("0", setdiff(all_levels, "0"))
      } else {
        # Alphabetical if negative/0 not present
        ref_first <- sort(all_levels)
      }
      clin[[var]] <- factor(clin[[var]], levels = ref_first)
      
    } else {
      clin[[var]] <- as.factor(clin[[var]])
    }
  }
  
  # Keep continuous variables as-is
  continuous_vars <- setdiff(colnames(clin), clin_categorical)
  clin_encoded <- if (length(continuous_vars) > 0) {
    clin[, continuous_vars, drop = FALSE]
  } else {
    data.frame(row.names = rownames(clin))
  }
  
  # Create dummy variables for each categorical variable
  encoded_cols <- c()
  for (var in clin_categorical) {
    dummy_df <- as.data.frame(model.matrix(
      as.formula(paste("~", var)),
      data = clin
    ))
    
    # Remove intercept column
    dummy_df <- dummy_df[, -1, drop = FALSE]
    rownames(dummy_df) <- rownames(clin)
    
    encoded_cols <- c(encoded_cols, colnames(dummy_df))
    clin_encoded <- cbind(clin_encoded, dummy_df)
  }
  
  return(list(
    encoded_df = clin_encoded, 
    encoded_cols = encoded_cols
  ))
}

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


filter_by_variance <- function(X_train, variance_quantile = 0.75) {
  
  # Input validation
  if (ncol(X_train) == 0) {
    stop("X_train has no columns to filter")
  }
  if (variance_quantile < 0 || variance_quantile > 1) {
    stop("variance_quantile must be between 0 and 1")
  }
  
  # Calculate variance for each feature
  variances <- apply(X_train, 2, stats::var, na.rm = TRUE)
  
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
  
  # Variance filtering
  cat(sprintf("\n--- Variance Filtering (quantile = %.2f) ---\n", variance_quantile))
  
  if (ncol(X_to_filter) > 0) {
    X_var_filtered <- filter_by_variance(
      X_to_filter, 
      variance_quantile = variance_quantile
    )
  } else {
    cat("No features to filter by variance (all preserved)\n")
    X_var_filtered <- X_to_filter
  }
  
  # Combine filtered and preserved features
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
    penalty.factor = penalty_factor,
    standardize = TRUE
  )
  
  return(list(
    cv_results = cv_results,
    best_result = best_result,
    best_alpha = best_alpha,
    best_lambda = best_lambda,
    final_fit = final_fit
  ))
}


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


fit_penalized_finegray_cv <- function(X_input, clinical_input,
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
evaluate_alpha_lambda_cv <- function(X_input, clinical_input,
                                     alpha, lambda_seq,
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
        times = EVAL_TIMES,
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


calculate_expression_risk_score <- function(X_data,
                                            gene_coefficients,
                                            scaling_params,
                                            verbose = TRUE) {
  
  # Input validation
  if (!is.vector(gene_coefficients) || is.null(names(gene_coefficients))) {
    stop("gene_coefficients must be a named numeric vector")
  }
  
  gene_names <- names(gene_coefficients)
  n_genes <- length(gene_names)
  
  # Check that all required genes are in the data
  missing_genes <- setdiff(gene_names, colnames(X_data))
  if (length(missing_genes) > 0) {
    stop(sprintf("Missing genes in X_data: %s", 
                 paste(missing_genes, collapse = ", ")))
  }
  
  # Extract relevant genes (in correct order matching coefficients)
  X_genes <- X_data[, gene_names, drop = FALSE]
  
  if (verbose) {
    cat(sprintf("\n--- Calculating Gene Expression Risk Score ---\n"))
    cat(sprintf("  Number of genes: %d\n", n_genes))
    cat(sprintf("  Number of samples: %d\n", nrow(X_genes)))
  }
  
  # Validate scaling parameters
  if (is.null(scaling_params$center) || is.null(scaling_params$scale)) {
    stop("scaling_params must contain 'center' and 'scale' vectors")
  }
  
  # Verify gene names match
  if (!all(gene_names %in% names(scaling_params$center))) {
    stop("Gene names in coefficients don't match scaling parameters")
  }
  
  # Apply scaling with provided parameters
  X_genes_scaled <- scale(
    X_genes, 
    center = scaling_params$center[gene_names],
    scale = scaling_params$scale[gene_names]
  )
  
  if (verbose) {
    cat("  Scaling: Using provided parameters\n")
  }
  
  # Calculate risk score (weighted sum of scaled genes)
  coefs_ordered <- gene_coefficients[colnames(X_genes_scaled)]
  
  # Calculate weighted sum (linear predictor)
  rs <- as.vector(as.matrix(X_genes_scaled) %*% coefs_ordered)
  
  if (verbose) {
    cat(sprintf("  Risk score range: [%.3f, %.3f]\n", 
                min(rs, na.rm = TRUE), 
                max(rs, na.rm = TRUE)))
  }
  
  return(list(
    rs = rs,
    input_scaling_params = scaling_params,
    input_gene_coefs = gene_coefficients
  ))
}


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


assess_finegray_stability_threefg <- function(outer_fold_results, verbose = TRUE) {
  
  # Setup
  n_folds <- length(outer_fold_results)
  
  # Extract penalized FG coefficient tables from all folds
  coef_list <- lapply(outer_fold_results, function(fold) {
    fold$penalized_fg$coefficients
  })
  
  # Get all unique genes selected across any fold
  all_genes <- unique(unlist(lapply(coef_list, function(df) df$feature)))
  
  # Build combined table (one row per gene)
  combined_table <- do.call(rbind, lapply(all_genes, function(gene) {
    
    # Extract penalized FG coefficients for this gene from each fold
    pen_fg_coefs <- sapply(coef_list, function(df) {
      gene_idx <- which(df$feature == gene)
      if (length(gene_idx) == 0) return(NA)  # NA if not selected
      df$pen_fg_coef[gene_idx]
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
      feature = gene,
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
  # 1. Metrics table: gene + statistics (no fold columns)
  metric_cols <- c("feature", "n_selected", "selection_freq",
                   "direction_consistent", "n_positive", "n_negative", 
                   "mean_coef", "median_coef", "sd_coef")
  stability_metrics <- combined_table[, metric_cols]
  
  # 2. Selection matrix: gene + fold selections (0/1)
  fold_selection_cols <- grep("_selected$", names(combined_table), value = TRUE)
  selection_matrix <- combined_table[, c("feature", fold_selection_cols)]
  
  # 3. Coefficient matrix: gene + fold coefficients (actual values)
  fold_coef_cols <- grep("_coef$", names(combined_table), value = TRUE)
  coefficient_matrix <- combined_table[, c("feature", fold_coef_cols)]
  
  # Print summary (if requested)
  if (verbose) {
    cat("\n========== PENALIZED FINE-GRAY GENE STABILITY ==========\n")
    cat(sprintf("Total folds: %d\n\n", n_folds))
    cat(sprintf("Genes ever selected: %d\n", 
                sum(stability_metrics$n_selected > 0)))
    cat(sprintf("Direction-consistent genes: %d\n", 
                sum(stability_metrics$direction_consistent, na.rm = TRUE)))
    cat(sprintf("Genes selected in all folds: %d\n", 
                sum(stability_metrics$selection_freq == 1)))
    cat(sprintf("Genes selected in ≥80%% folds: %d\n", 
                sum(stability_metrics$selection_freq >= 0.8)))
    cat(sprintf("Genes selected in ≥40%% folds: %d\n\n", 
                sum(stability_metrics$selection_freq >= 0.4)))
    
    # Show most stable genes (selected in at least 40% of folds)
    stable_genes <- stability_metrics[stability_metrics$selection_freq >= 0.4, ]
    
    if (nrow(stable_genes) > 0) {
      cat("Most stable genes (≥40% selection frequency):\n")
      print(stable_genes)
    } else {
      cat("No genes selected in ≥40% of folds\n")
    }
    
    cat("\n")
  }
  
  return(list(
    stability_metrics = stability_metrics,
    selection_matrix = selection_matrix,
    coefficient_matrix = coefficient_matrix
  ))
}
#


plot_coxnet_stability_heatmap <- function(
    outer_fold_results,
    plot_dir = NULL,
    min_freq = 0.2,
    cohort = NULL,
    legend = NULL,
    feature_label = "Gene"
) {
  cat("Creating CoxNet pooled feature stability heatmap...\n")
  
  completed <- which(!sapply(outer_fold_results, is.null))
  
  completed <- completed[!sapply(outer_fold_results[completed], function(f) {
    isTRUE(f$metadata$skipped)
  })]
  
  n_folds <- length(completed)
  
  if (n_folds == 0) {
    cat("  WARNING: No completed folds found. Skipping.\n\n")
    return(invisible(NULL))
  }
  
  all_features <- unique(unlist(lapply(completed, function(i) {
    outer_fold_results[[i]]$penalized_fg$input_genes
  })))
  
  if (length(all_features) == 0) {
    cat("  WARNING: No features selected. Skipping.\n\n")
    return(invisible(NULL))
  }
  
  sel_mat <- sapply(completed, function(i) {
    as.integer(all_features %in% outer_fold_results[[i]]$penalized_fg$input_genes)
  })
  
  rownames(sel_mat) <- all_features
  colnames(sel_mat) <- paste0("Fold", completed)
  
  sel_freq <- rowSums(sel_mat) / ncol(sel_mat)
  keep <- sel_freq >= min_freq
  
  if (sum(keep) == 0) {
    cat(sprintf(
      "  WARNING: No features with freq >= %.0f%%. Skipping.\n\n",
      min_freq * 100
    ))
    return(invisible(NULL))
  }
  
  sel_mat <- sel_mat[keep, , drop = FALSE]
  sel_freq <- sel_freq[keep]
  
  rfi_features <- unique(unlist(lapply(completed, function(i) {
    outer_fold_results[[i]]$coxnet$features_rfi
  })))
  
  death_features <- unique(unlist(lapply(completed, function(i) {
    outer_fold_results[[i]]$coxnet$features_death
  })))
  
  source_df <- data.frame(
    Feature = rownames(sel_mat),
    source = "RFI CoxNet",
    stringsAsFactors = FALSE
  )
  
  source_df$source[source_df$Feature %in% death_features] <- "DWR CoxNet"
  source_df$source[
    source_df$Feature %in% rfi_features &
      source_df$Feature %in% death_features
  ] <- "Both"
  
  source_df$source <- factor(
    source_df$source,
    levels = c("RFI CoxNet", "DWR CoxNet", "Both")
  )
  
  feature_order <- names(sort(sel_freq, decreasing = TRUE))
  
  sel_df <- reshape2::melt(sel_mat)
  colnames(sel_df) <- c("Feature", "Fold", "Selected")
  
  sel_df$Feature <- factor(sel_df$Feature, levels = rev(feature_order))
  sel_df <- merge(sel_df, source_df, by = "Feature")
  
  sel_df$fill_val <- as.character(sel_df$source)
  sel_df$fill_val[sel_df$Selected == 0] <- "Not selected"
  sel_df$fill_val <- factor(
    sel_df$fill_val,
    levels = c("Not selected", "RFI CoxNet", "DWR CoxNet", "Both")
  )
  
  p <- ggplot(sel_df, aes(x = Fold, y = Feature, fill = fill_val)) +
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
        "Features selected >= %.0f%% of folds (n=%d)",
        min_freq * 100,
        sum(keep)
      ),
      x = "Cross-validation fold",
      y = ""
    ) +
    get_publication_theme() +
    theme(
      panel.grid = element_blank(),
      legend.position = if (is.null(legend)) "none" else "bottom",
      axis.text.y = element_text(size = 8),
      axis.text.x = element_text(size = 10),
      axis.title.x = element_text(size = 16),
      plot.title = element_text(size = 18, face = "bold"),
      plot.subtitle = element_text(size = 16, color = "gray30"),
      legend.title = element_text(size = 16, face = "bold"),
      legend.text = element_text(size = 14),
      legend.background = element_rect(
        fill = "white",
        color = "gray80",
        linewidth = 0.3
      )
    )
  
  if (!is.null(plot_dir)) {
    if (!dir.exists(plot_dir)) {
      dir.create(plot_dir, recursive = TRUE)
    }
    
    height <- max(6, sum(keep) * 0.2)
    
    ggsave(
      file.path(plot_dir, "coxnet_stability.pdf"),
      p,
      width = 10,
      height = height
    )
    
    ggsave(
      file.path(plot_dir, "coxnet_stability.png"),
      p,
      width = 10,
      height = height,
      dpi = 300
    )
    
    cat(sprintf(
      "  Saved: coxnet_stability.pdf/.png (%d features)\n\n",
      sum(keep)
    ))
  }
  
  invisible(p)
}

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



plot_time_dependent_auc <- function(perf_results, models = NULL, cohort = NULL,
                                    legend = NULL, x_max = 10, plot_dir = NULL) {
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
    "FGR_RS"      = "#2166AC",
    "FGR_CLIN"     = "#B2182B",
    "FGR_COMBINED" = "#1B9E77"
  )
  
  p <- ggplot(auc_metrics, aes(x = time, y = mean, color = model, fill = model)) +
    geom_ribbon(aes(ymin = ci_lower, ymax = ci_upper), alpha = 0.15, color = NA) +
    geom_line(linewidth = 1.2) +
    geom_point(size = 2.5) +
    geom_hline(yintercept = 0.5, linetype = "dashed", color = "gray40", alpha = 0.7) +
    scale_x_continuous(breaks = 1:x_max, limits = c(1, x_max)) +
    scale_y_continuous(limits = c(0, 1.1), breaks = seq(0, 1, 0.1)) +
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
    ggsave(file.path(plot_dir, "time_dependent_auc.png"), p, width = 8, height = 5, dpi = 300)
    cat(sprintf("  Saved: time_dependent_auc.pdf/.png\n"))
  }
  
  invisible(p)
}
