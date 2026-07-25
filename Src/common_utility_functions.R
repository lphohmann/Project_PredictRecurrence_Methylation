# load pkg and install if needed
install_and_load <- function(package) {
  if (!require(package, character.only = TRUE)) {
    install.packages(package)
    library(package, character.only = TRUE)
  }
}

# loads RData data file and allows to assign it directly to variable
loadRData <- function(file.path) {
  loaded_names <- load(file.path)
  
  if (length(loaded_names) != 1) {
    stop(
      "Expected exactly one object in RData file, but found: ",
      paste(loaded_names, collapse = ", ")
    )
  }
  
  get(loaded_names)
}

# convert beta-value to m-value
beta_to_m <- function(beta, beta_threshold = 1e-3) {
  
  row_names <- rownames(beta)
  col_names <- colnames(beta)
  
  beta <- as.matrix(beta)
  beta <- pmin(pmax(beta, beta_threshold), 1 - beta_threshold)
  m_values <- log2(beta / (1 - beta))
  
  m_values <- as.data.frame(m_values)
  rownames(m_values) <- row_names
  colnames(m_values) <- col_names
  
  m_values
}

# convert m-value to beta-value
m2beta <- function(m) {
  beta <- 2^m / (2^m + 1)
  return(beta)
}

load_clinical_data <- function(train_ids, clinical_path) {
  cat("Loading clinical data...\n")
  clinical_data <- read_csv(clinical_path, show_col_types = FALSE)
  clinical_data <- as.data.frame(clinical_data)
  rownames(clinical_data) <- clinical_data$Sample
  clinical_data <- clinical_data[train_ids, , drop = FALSE]
  
  cat(sprintf("Loaded clinical data for %d samples\n", nrow(clinical_data)))
  return(clinical_data)
}


# Load DNA methylation data and return samples x CpGs
load_methylation_data <- function(sample_ids, methylation_path) {
  
  cat("Loading DNA methylation data...\n")
  
  beta_matrix <- fread(
    methylation_path,
    header = TRUE,
    data.table = FALSE
  )
  
  rownames(beta_matrix) <- beta_matrix[[1]]
  beta_matrix <- beta_matrix[, -1, drop = FALSE]
  
  beta_matrix <- t(beta_matrix)
  beta_matrix <- beta_matrix[sample_ids, , drop = FALSE]
  beta_matrix <- as.data.frame(beta_matrix)
  
  cat(sprintf(
    "Loaded %d samples x %d CpGs\n",
    nrow(beta_matrix),
    ncol(beta_matrix)
  ))
  
  beta_matrix
}


subset_methylation <- function(mval_matrix, cpg_ids_file) {
  
  cpg_ids <- trimws(readLines(cpg_ids_file))
  cpg_ids <- cpg_ids[cpg_ids != ""]
  valid_cpgs <- cpg_ids[cpg_ids %in% colnames(mval_matrix)]
  
  cat(sprintf("Subsetted to %d CpGs (from %d in file)\n", 
              length(valid_cpgs), length(cpg_ids)))
  
  return(mval_matrix[, valid_cpgs, drop = FALSE])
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

define_competing_risk_outcome <- function(
    clinical_data,
    rfi_event_col = "RFi_event",
    rfi_time_col  = "RFi_years",
    os_event_col  = "OS_event",
    os_time_col   = "OS_years"
) {
  
  cat("\n========== DEFINING OUTCOMES ==========\n")
  
  required_cols <- c(
    rfi_event_col,
    rfi_time_col,
    os_event_col,
    os_time_col
  )
  
  missing_cols <- setdiff(required_cols, names(clinical_data))
  
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  
  # Event coding:
  # 0 = censored
  # 1 = recurrence
  # 2 = death without recurrence
  
  clinical_data$DeathNoR_event <- as.integer(
    clinical_data[[os_event_col]] == 1 &
      clinical_data[[rfi_event_col]] == 0
  )
  
  clinical_data$DeathNoR_years <- clinical_data[[os_time_col]]
  
  clinical_data$CompRisk_event_coded <- 0L
  
  clinical_data$CompRisk_event_coded[
    clinical_data[[rfi_event_col]] == 1
  ] <- 1L
  
  clinical_data$CompRisk_event_coded[
    clinical_data$DeathNoR_event == 1
  ] <- 2L
  
  clinical_data$time_to_CompRisk_event <- pmin(
    clinical_data[[rfi_time_col]],
    clinical_data[[os_time_col]],
    na.rm = FALSE
  )
  
  # Print outcome summary
  n_total <- nrow(clinical_data)
  
  n_censored <- sum(
    clinical_data$CompRisk_event_coded == 0,
    na.rm = TRUE
  )
  
  n_recurrence <- sum(
    clinical_data$CompRisk_event_coded == 1,
    na.rm = TRUE
  )
  
  n_death_no_recurrence <- sum(
    clinical_data$CompRisk_event_coded == 2,
    na.rm = TRUE
  )
  
  cat("Competing risks summary:\n")
  
  cat(sprintf(
    "  Censored:                 %d (%.1f%%)\n",
    n_censored,
    100 * n_censored / n_total
  ))
  
  cat(sprintf(
    "  RFI events:               %d (%.1f%%)\n",
    n_recurrence,
    100 * n_recurrence / n_total
  ))
  
  cat(sprintf(
    "  Death without recurrence: %d (%.1f%%)\n",
    n_death_no_recurrence,
    100 * n_death_no_recurrence / n_total
  ))
  
  return(clinical_data)
}
