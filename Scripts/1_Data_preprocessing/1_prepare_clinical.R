#!/usr/bin/env Rscript
#----------------------------------------------------------------------
# empty environment
rm(list = ls())

# set working directory to the project directory
setwd("~/PhD_Workspace/Project_PredictRecurrence_Methylation/")
#source("./Src/utils.R")
source("./Src/common_utility_functions.R")
#source("./Src/data_preprocessing_functions.R")

#----------------------------------------------------------------------
# packages
install_and_load("mice")
install_and_load("data.table")
install_and_load("ggplot2")
install_and_load("gridExtra")
install_and_load("openxlsx")
#----------------------------------------------------------------------
# input paths
infile.0 <- "./Data/Set_definitions/Sample_sets/train_ids.csv"
infile.2 <- "./Data/Set_definitions/Sample_sets/test_ids.csv"
infile.1 <- "./Data/Clinical/Summarized_SCAN_B_rel4_NPJbreastCancer_with_ExternalReview_Bosch_data.RData"
infile.3 <- "./Data/Clinical/SSP_ROR_data.RData"
#----------------------------------------------------------------------
# output paths
output.path <- "./Data/Clinical/"
dir.create(output.path, showWarnings = FALSE)

outfile.0 <- paste0(output.path, "test_clinical.csv")
outfile.1 <- paste0(output.path, "train_clinical.csv")
outfile.2 <- paste0(output.path, "mice_model.rds")
outfile.3 <- paste0(output.path, "imputation_diagnostics.pdf")
outfile.4 <- paste0(output.path, "imputation_stability_check.pdf")
outfile.5 <- paste0(output.path, "clinical_missingness.xlsx")

#----------------------------------------------------------------------
# MICE parameters
N_IMPUTATIONS <- 20
N_ITERATIONS  <- 10
SEED          <- 123

################################################################################
# LOGGING
################################################################################
LOGGING <- TRUE

if (LOGGING) {
  log_path <- file.path(output.path, "1_prepare_clinical_run.log")
  log_con <- file(log_path, open = "wt")
  sink(log_con, type = "output", split = TRUE)
  sink(log_con, type = "message")
}

#######################################################################
# Load and prepare clinical data
#######################################################################

test.ids <- read.table(infile.2)[[1]]
train.ids <- read.table(infile.0)[[1]]

clin.dat <- loadRData(infile.1)
clin.dat <- clin.dat[clin.dat$Follow.up.cohort == TRUE, ]

missing.train.ids <- setdiff(
  train.ids,
  clin.dat$Sample
)
missing.test.ids <- setdiff(
  test.ids,
  clin.dat$Sample
)
cat("\nTraining IDs missing from clinical data:\n")
print(missing.train.ids)
cat("\nTest IDs missing from clinical data:\n")
print(missing.test.ids)

clin.dat <- clin.dat[clin.dat$Sample %in% c(train.ids, test.ids), ]

clin.dat$LN <- ifelse(clin.dat$LN > 0, "N+", "N0")
clin.dat$PR[clin.dat$PR == ""] <- NA

# select clinical variables to include
clin.dat <- clin.dat[c(
  "Sample", "ER", "PR", "HER2", "LN",
  "NHG", "Size.mm",
  "Age", "NCN.PAM50",
  "OS_days", "OS_event",
  "RFi_days", "RFi_event"
)]

# convert outcome to years
clin.dat$OS_years <- clin.dat$OS_days / 365
clin.dat$RFi_years <- clin.dat$RFi_days / 365
clin.dat$OS_days <- NULL
clin.dat$RFi_days <- NULL

# NOTE:
# The "Group" column is intentionally not created before imputation.
# ER, PR, and HER2 may contain missing values at this point. If Group were
# created now, missing receptor status would propagate into Group. We build
# Group after imputation, once ER, PR, and HER2 are complete.

clin.dat[clin.dat == ""] <- NA

# Convert to appropriate types
clin.dat$LN <- as.factor(clin.dat$LN)
clin.dat$ER <- as.factor(clin.dat$ER)
clin.dat$HER2 <- as.factor(clin.dat$HER2)
clin.dat$PR <- as.factor(clin.dat$PR)
clin.dat$NHG <- factor(clin.dat$NHG, levels = c("1", "2", "3"), ordered = TRUE)

clin.dat$Age <- as.numeric(clin.dat$Age)
clin.dat$Size.mm <- as.numeric(clin.dat$Size.mm)
clin.dat$NCN.PAM50 <- as.factor(clin.dat$NCN.PAM50)

#######################################################################
# add ror
#######################################################################

ror.dat <- loadRData(infile.3)
ror.dat <- ror.dat[ror.dat$Follow.up.cohort == TRUE &
                     ror.dat$Sample %in% clin.dat$Sample,
                   c("Sample", "NCN.ROR.risk.cat",
                     "NCN.ROR.binary.risk.cat", "Size.mm",
                     "NCN.ROR.asT0", "NCN.ROR.asT1")]
ror.dat$NCN.ROR.comb <- ifelse(ror.dat$Size.mm <= 20,
                               ror.dat$NCN.ROR.asT0,
                               ror.dat$NCN.ROR.asT1)

ror.dat$ROR_score <- ror.dat$NCN.ROR.comb
ror.dat$ROR_group <- ifelse(ror.dat$NCN.ROR.binary.risk.cat == "High",
                            "High risk", "Low risk")


cat(sprintf("ROR samples available: %d\n", nrow(ror.dat)))
cat(sprintf("ROR high/low: %d/%d (NA: %d)\n",
            sum(ror.dat$ROR_group == "High risk", na.rm = TRUE),
            sum(ror.dat$ROR_group == "Low risk",  na.rm = TRUE),
            sum(is.na(ror.dat$ROR_group))))

# add to clinical 
clin.dat$ROR_score <- as.numeric(ror.dat$ROR_score)
clin.dat$ROR_groups <- as.factor(ror.dat$ROR_group)

#######################################################################
# Split train and test, then recombine with an ignore flag
#######################################################################

# Why recombine?
# The mice() ignore argument allows test rows to be imputed without
# contributing to the imputation model fit. This avoids leakage from test
# rows into the imputation model parameters while still producing imputed
# values for both train and test samples.

clin.dat.train <- clin.dat[clin.dat$Sample %in% train.ids, ]
clin.dat.test  <- clin.dat[clin.dat$Sample %in% test.ids, ]

cat("\n=== Missing Data Pattern (Training Set) ===\n")
cat("Number of missing values per variable:\n")
print(colSums(is.na(clin.dat.train)))

cat("\nPercentage of missing data per variable:\n")
print(round(colMeans(is.na(clin.dat.train)) * 100, 2))

cat("\n=== Missing Data Pattern (Test Set) ===\n")
print(round(colMeans(is.na(clin.dat.test)) * 100, 2))

#######################################################################
# Clinical missingness table before imputation
#######################################################################

clinical_predictors <- c(
  "ER",
  "PR",
  "HER2",
  "LN",
  "NHG",
  "Size.mm",
  "Age"
)

clin.dat.overall <- rbind(
  clin.dat.train,
  clin.dat.test
)

format_missing <- function(data, variable) {
  n_missing <- sum(is.na(data[[variable]]))
  pct_missing <- 100 * n_missing / nrow(data)
  
  sprintf("%d (%.1f%%)", n_missing, pct_missing)
}

missingness.table <- data.frame(
  Variable = clinical_predictors,
  Training = sapply(
    clinical_predictors,
    function(x) format_missing(clin.dat.train, x)
  ),
  Test = sapply(
    clinical_predictors,
    function(x) format_missing(clin.dat.test, x)
  ),
  Overall = sapply(
    clinical_predictors,
    function(x) format_missing(clin.dat.overall, x)
  ),
  stringsAsFactors = FALSE,
  row.names = NULL
)

cat("\n=== Clinical Predictor Missingness Before Imputation ===\n")
print(missingness.table, row.names = FALSE)

openxlsx::write.xlsx(
  missingness.table,
  file = outfile.5,
  sheetName = "Clinical missingness",
  rowNames = FALSE,
  overwrite = TRUE
)

cat("\nMissingness table saved to:", outfile.5, "\n")

format_patients_missing <- function(data, variables) {
  
  has_missing <- rowSums(
    is.na(data[, variables, drop = FALSE])
  ) > 0
  
  sprintf(
    "%d of %d patients (%.1f%%)",
    sum(has_missing),
    nrow(data),
    100 * mean(has_missing)
  )
}

cat("\n=== Patients With Missing Clinical Predictor Data ===\n")

cat(
  "Training:",
  format_patients_missing(clin.dat.train, clinical_predictors),
  "\n"
)

cat(
  "Test:",
  format_patients_missing(clin.dat.test, clinical_predictors),
  "\n"
)

cat(
  "Overall:",
  format_patients_missing(clin.dat.overall, clinical_predictors),
  "\n"
)

# Combine, keeping track of which rows are test rows
clin.dat.combined <- rbind(clin.dat.train, clin.dat.test)
is.test <- c(rep(FALSE, nrow(clin.dat.train)), rep(TRUE, nrow(clin.dat.test)))

#######################################################################
# MICE imputation configuration
#######################################################################

# Variables to exclude from imputation and from the imputation predictors.
# We exclude ID and outcomes to avoid outcome leakage into clinical predictors.
vars_to_exclude <- c(
  "Sample",
  "OS_years", "OS_event",
  "RFi_years", "RFi_event",
  "ROR_score", "ROR_groups",
  "NCN.PAM50"
)

# Create predictor matrix
init <- mice(clin.dat.combined, maxit = 0)
pred_matrix <- init$predictorMatrix

# Do not impute excluded variables
pred_matrix[vars_to_exclude, ] <- 0

# Do not use excluded variables as predictors
pred_matrix[, vars_to_exclude] <- 0

cat("\n=== Predictor Matrix ===\n")
cat("Variables used to predict each imputed variable:\n")
print(pred_matrix)

# Method specification
# mice automatically chooses methods based on variable type:
# pmm for numeric variables
# logreg for binary factors
# polyreg for unordered categorical variables with more than two levels
# polr for ordered categorical variables
method <- init$method
method[vars_to_exclude] <- ""

cat("\n=== Imputation Methods ===\n")
cat("Method used for each variable:\n")
print(method[method != ""])

#######################################################################
# Run MICE
#######################################################################

cat("\n=== Running MICE Imputation (train fits model, test rows ignored for fitting) ===\n")
cat("Parameters:\n")
cat(sprintf("- m = %d (number of imputed datasets)\n", N_IMPUTATIONS))
cat(sprintf("- maxit = %d (number of iterations per imputation)\n", N_ITERATIONS))
cat(sprintf("- seed = %d (for reproducibility)\n", SEED))
cat("- ignore = TRUE for test rows (test data never informs the imputation model)\n\n")

set.seed(SEED)

mice_model <- mice(
  clin.dat.combined,
  m = N_IMPUTATIONS,
  maxit = N_ITERATIONS,
  predictorMatrix = pred_matrix,
  method = method,
  ignore = is.test,
  seed = SEED,
  printFlag = TRUE
)

cat("\n=== MICE Imputation Complete ===\n")

#######################################################################
# Convergence diagnostics
#######################################################################

cat("\n=== Checking Convergence ===\n")
cat("Creating diagnostic plots...\n")

pdf(outfile.3, width = 12, height = 8)
tryCatch({
  
  # Trace plots
  # Lines should be intermingled and should not show a systematic trend.
  print(plot(mice_model, layout = c(3, 3)))
  
  # Density plots comparing observed and imputed values
  print(densityplot(mice_model))
  
  # Stripplot showing distribution of observed and imputed values
  print(stripplot(mice_model, pch = 20, cex = 1.2))
  
}, error = function(e) {
  cat("\n!!! ERROR while creating diagnostic plots:", conditionMessage(e), "\n")
  cat("!!! The PDF up to this point will still be saved and openable,\n")
  cat("!!! but may be missing later plots. Fix the cause using the error above.\n")
}, finally = {
  dev.off()
})

cat("Diagnostic plots saved to:", outfile.3, "\n")

#######################################################################
# Extract completed datasets and pool across imputations
#######################################################################

# Rather than taking one arbitrary draw, we pool across all imputed datasets:
# mean for continuous variables and majority vote for categorical variables.
#
# Caveat:
# This collapses each missing cell to a single point estimate and therefore
# does not propagate imputation uncertainty into the downstream model.
# This is a pragmatic compromise for prediction pipelines.

full_imp_list <- lapply(seq_len(mice_model$m), function(i) {
  complete(mice_model, i)
})

pool_imputations <- function(imp_list, continuous_vars, categorical_vars) {
  pooled <- imp_list[[1]]
  
  for (var in continuous_vars) {
    val_matrix <- sapply(imp_list, function(d) d[[var]])
    pooled[[var]] <- rowMeans(val_matrix)
  }
  
  for (var in categorical_vars) {
    val_matrix <- sapply(imp_list, function(d) as.character(d[[var]]))
    
    majority_vote <- apply(val_matrix, 1, function(row) {
      names(which.max(table(row)))
    })
    
    pooled[[var]] <- factor(
      majority_vote,
      levels = levels(imp_list[[1]][[var]])
    )
  }
  
  pooled
}

continuous_vars_all <- c(
  "Age",
  "Size.mm"
)
categorical_vars_all <- c(
  "ER",
  "PR",
  "HER2",
  "LN",
  "NHG"
)

continuous_vars_all <- continuous_vars_all[
  continuous_vars_all %in% names(method[method != ""])
]

categorical_vars_all <- categorical_vars_all[
  categorical_vars_all %in% names(method[method != ""])
]

clin.dat.combined.imputed <- pool_imputations(
  full_imp_list,
  continuous_vars_all,
  categorical_vars_all
)

clin.dat.train.imputed <- clin.dat.combined.imputed[!is.test, ]
clin.dat.test.imputed  <- clin.dat.combined.imputed[is.test, ]

cat("\n=== Post-Imputation Check (Training) ===\n")
print(colSums(is.na(clin.dat.train.imputed)))

cat("\n=== Post-Imputation Check (Test) ===\n")
print(colSums(is.na(clin.dat.test.imputed)))

#######################################################################
# Recompute Group after imputation
#######################################################################

make_group <- function(df) {
  factor(ifelse(
    df$ER == "Positive" & df$HER2 == "Negative",
    "ER+HER2-",
    ifelse(
      df$HER2 == "Negative" & df$ER == "Negative" & df$PR == "Negative",
      "TNBC",
      "Other"
    )
  ))
}

clin.dat.train.imputed$Group <- make_group(clin.dat.train.imputed)
clin.dat.test.imputed$Group  <- make_group(clin.dat.test.imputed)

cat("\n=== Group counts (Training, post-imputation) ===\n")
print(table(clin.dat.train.imputed$Group))

cat("\n=== Group counts (Test, post-imputation) ===\n")
print(table(clin.dat.test.imputed$Group))

#######################################################################
# Imputation stability check
#######################################################################

cat(sprintf(
  "\n=== Checking Imputation Stability Across %d Datasets (Training Set) ===\n",
  mice_model$m
))

# Restrict all imputed datasets to training rows
imp_list <- lapply(full_imp_list, function(d) d[!is.test, ])

# Identify originally missing observations in the training data
originally_missing <- lapply(clin.dat.train, is.na)

# Variables that were imputed
imputed_vars <- names(method[method != ""])

cat("Variables being checked:", paste(imputed_vars, collapse = ", "), "\n\n")

pdf(outfile.4, width = 12, height = 7)
tryCatch({
  
  #----------------------------------------------------------------------
  # Continuous variables: boxplot across imputations
  #----------------------------------------------------------------------
  
  continuous_vars <- c("Size.mm","ROR_score")
  continuous_vars <- continuous_vars[continuous_vars %in% imputed_vars]
  
  for (var in continuous_vars) {
    missing_idx <- originally_missing[[var]]
    n_missing <- sum(missing_idx)
    
    if (n_missing > 0) {
      vals <- lapply(imp_list, function(d) d[[var]][missing_idx])
      imp_ids <- seq_len(mice_model$m)
      
      boxplot(
        vals,
        names = paste0("Imp", imp_ids),
        main = paste0(
          var, ": Stability Across ", mice_model$m,
          " Imputations\n(n=", n_missing, " imputed values)"
        ),
        ylab = var,
        col = "lightblue",
        las = 2
      )
      
      means <- sapply(vals, mean)
      
      points(
        imp_ids,
        means,
        pch = 18,
        col = "red",
        cex = 1.5
      )
      
      legend(
        "topright",
        legend = "Mean",
        pch = 18,
        col = "red",
        pt.cex = 1.5
      )
      
      cat(var, "- Mean values across imputations:", round(means, 2), "\n")
      cat(
        "     CV (coefficient of variation):",
        round(sd(means) / mean(means) * 100, 2),
        "%\n"
      )
    }
  }
  
  #----------------------------------------------------------------------
  # Categorical variables: agreement across imputations
  #----------------------------------------------------------------------
  
  categorical_vars <- c("ER", "PR", "HER2", "LN", "NHG", "NCN.PAM50", "ROR_groups")
  categorical_vars <- categorical_vars[categorical_vars %in% imputed_vars]
  
  for (var in categorical_vars) {
    missing_idx <- originally_missing[[var]]
    n_missing <- sum(missing_idx)
    
    if (n_missing > 0) {
      imputed_categories <- data.frame(
        lapply(imp_list, function(d) d[[var]][missing_idx])
      )
      
      names(imputed_categories) <- paste0("Imp", seq_len(mice_model$m))
      
      # For each case, count how many of the m imputations agree
      agreement_count <- apply(imputed_categories, 1, function(row) {
        max(table(row))
      })
      
      agreement_prop <- agreement_count / mice_model$m
      
      agreement_group <- cut(
        agreement_prop,
        breaks = c(-Inf, 0.5, 0.7, 0.8, 0.9, Inf),
        labels = c("<=50%", "51-70%", "71-80%", "81-90%", "91-100%"),
        right = TRUE
      )
      
      agreement_table <- table(agreement_group)
      
      bp <- barplot(
        agreement_table,
        main = paste0(
          var, ": Agreement Across ", mice_model$m,
          " Imputations\n(n=", n_missing, " imputed values)"
        ),
        ylab = "Number of cases",
        col = c("gray80", "coral", "gold", "lightgreen", "darkgreen"),
        ylim = c(0, max(agreement_table) * 1.2),
        las = 1
      )
      
      text(
        bp,
        agreement_table + max(agreement_table) * 0.05,
        labels = agreement_table,
        cex = 1.2,
        font = 2
      )
      
      high_agreement_pct <- mean(agreement_prop >= 0.8) * 100
      perfect_pct <- mean(agreement_prop == 1) * 100
      
      cat(sprintf(
        "%s - >=80%% agreement: %.1f%%; perfect agreement: %.1f%%\n",
        var,
        high_agreement_pct,
        perfect_pct
      ))
    }
  }
  
}, error = function(e) {
  cat("\n!!! ERROR while creating stability-check plots:", conditionMessage(e), "\n")
  cat("!!! The PDF up to this point will still be saved and openable,\n")
  cat("!!! but may be missing later plots. Fix the cause using the error above.\n")
}, finally = {
  dev.off()
})

cat("\n=== Stability Check Complete ===\n")
cat("Results saved to:", outfile.4, "\n")

cat("\nINTERPRETATION:\n")
cat("  Continuous: boxplots should overlap and means should be stable.\n")
cat("  Categorical: >=80% agreement is good; perfect agreement is stricter.\n")
cat("  Disagreement is not automatically a problem. It reflects imputation uncertainty.\n")

#######################################################################
# Save results
#######################################################################

cat("\n=== Saving Results ===\n")

write.csv(clin.dat.train.imputed, outfile.1, row.names = FALSE)
cat("Training data saved to:", outfile.1, "\n")

write.csv(clin.dat.test.imputed, outfile.0, row.names = FALSE)
cat("Test data saved to:", outfile.0, "\n")

saveRDS(mice_model, outfile.2)
cat("MICE model saved to:", outfile.2, "\n")

#######################################################################
# Summary statistics
#######################################################################

cat("\n=== Imputation Summary ===\n")
cat("\nTraining set dimensions:", dim(clin.dat.train.imputed), "\n")
cat("Test set dimensions:", dim(clin.dat.test.imputed), "\n")

cat("\n=== Script Complete ===\n")
cat("1. Review diagnostic plots in", outfile.3, "\n")
cat("   Check for good mixing and no systematic trend across iterations.\n")
cat("2. Review stability check in", outfile.4, "\n")
cat("   Disagreement across imputations reflects uncertainty, not necessarily failure.\n")
cat(sprintf(
  "3. NOTE: this script pools across all %d imputed datasets using mean for continuous\n",
  mice_model$m
))
cat("   variables and majority vote for categorical variables, creating one completed\n")
cat("   train and one completed test clinical dataset for downstream modelling.\n")
cat("4. This does not propagate imputation uncertainty into the final model.\n")


#######################################################################
# create group subsets for Training and Test
#######################################################################

cat("\n=== Creating Subcohort ID Files ===\n")

train_subcohort_dir <- "./Data/Set_definitions/Sample_sets/Train_subcohorts/"
test_subcohort_dir  <- "./Data/Set_definitions/Sample_sets/Test_subcohorts/"

dir.create(train_subcohort_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(test_subcohort_dir,  recursive = TRUE, showWarnings = FALSE)

# Define the three cohort splits by Group, plus "All" (no filtering)
subcohort_defs <- list(
  All      = NULL,             # no filter - keep everyone
  ERpHER2n = "ER+HER2-",
  TNBC     = "TNBC"
)

for (cohort_name in names(subcohort_defs)) {
  
  group_label <- subcohort_defs[[cohort_name]]
  
  if (is.null(group_label)) {
    train_subset <- clin.dat.train.imputed
    test_subset  <- clin.dat.test.imputed
  } else {
    train_subset <- clin.dat.train.imputed[clin.dat.train.imputed$Group == group_label, ]
    test_subset  <- clin.dat.test.imputed[clin.dat.test.imputed$Group == group_label, ]
  }
  
  train_outfile <- file.path(train_subcohort_dir, paste0(cohort_name, "_train_ids.csv"))
  test_outfile  <- file.path(test_subcohort_dir,  paste0(cohort_name, "_test_ids.csv"))
  
  write.table(
    train_subset$Sample,
    train_outfile,
    row.names = FALSE, col.names = FALSE, quote = FALSE
  )
  write.table(
    test_subset$Sample,
    test_outfile,
    row.names = FALSE, col.names = FALSE, quote = FALSE
  )
  
  cat(sprintf(
    "%-10s: train n=%d -> %s | test n=%d -> %s\n",
    cohort_name,
    nrow(train_subset), train_outfile,
    nrow(test_subset),  test_outfile
  ))
}

################################################################################
################################################################################

if (LOGGING) {
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}