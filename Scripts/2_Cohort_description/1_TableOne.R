#!/usr/bin/env Rscript
################################################################################
# Cohort description tables (Table 1) for train and test sets
# Author: Lennart Hohmann
################################################################################
rm(list = ls())
setwd("~/PhD_Workspace/Project_PredictRecurrence_Methylation/")
source("./Src/common_utility_functions.R")
source("./Src/modelling_functions.R")
source("./Src/plotting_functions.R")

install_and_load("dplyr")
install_and_load("table1")
install_and_load("htmltools")
install_and_load("webshot")

# webshot needs a headless-browser backend (PhantomJS) to render HTML -> PDF/PNG.
# Only needs to run once ever on a machine; harmless if already installed.
if (is.null(webshot:::find_phantom())) webshot::install_phantomjs()

################################################################################
# INPUT / OUTPUT
################################################################################
SCRIPT_NAME <- "1_TableOne"

INFILE_CLINICAL_TRAIN <- "./Data/Clinical/train_clinical.csv"
INFILE_CLINICAL_TEST  <- "./Data/Clinical/test_clinical.csv"

BASE_OUTPUT_DIR <- file.path("./Output/Cohort_description", SCRIPT_NAME)
dir.create(BASE_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

################################################################################
# LOGGING
################################################################################
LOGGING <- TRUE

if (LOGGING) {
  log_path <- file.path(BASE_OUTPUT_DIR, "run.log")
  log_con <- file(log_path, open = "wt")
  sink(log_con, type = "output", split = TRUE)
  sink(log_con, type = "message")
}

################################################################################
# CUSTOM RENDER FUNCTIONS (unchanged from your original — table1 formatting)
################################################################################

my.render.cont <- function(x) {
  with(stats.apply.rounding(stats.default(x), digits = 2), c(
    "", "Mean (SD)" = sprintf("%s (&plusmn; %s)", MEAN, SD)
  ))
}

my.render.cat <- function(x) {
  c("", sapply(stats.default(x), function(y) {
    with(y, sprintf("%d (%0.0f %%)", FREQ, PCT))
  }))
}

################################################################################
# EVAL TIME HORIZONS PER GROUP
# TNBC has shorter follow-up in this cohort, so its evaluation window is
# 5 years; ER+HER2-, Other, and the pooled "All" row use 8 years.
################################################################################

get_eval_time <- function(group_name) {
  if (group_name == "TNBC") 5 else 8
}

################################################################################
# HELPER: prep one clinical data frame (competing risk, labels, factor levels)
# Guards each label/factor step so a missing column triggers a clear warning
# instead of a cryptic "attempt to set an attribute on NULL" error.
# Only covers the columns that actually exist in the current clinical files:
# Sample, ER, PR, HER2, LN, NHG, Size.mm, Age, NCN.PAM50, OS_event, RFi_event,
# OS_years, RFi_years, Group (ROR_score/ROR_groups intentionally excluded).
################################################################################

prep_clinical <- function(clinical_data) {
  
  clinical_data <- define_competing_risk_outcome(
    clinical_data = clinical_data,
    rfi_event_col = "RFi_event",
    rfi_time_col  = "RFi_years",
    os_event_col  = "OS_event",
    os_time_col   = "OS_years"
  )
  
  set_label_safe <- function(data, col, label_text) {
    if (col %in% names(data)) {
      label(data[[col]]) <- label_text
    } else {
      warning(sprintf("Column '%s' not found — skipping label.", col))
    }
    data
  }
  
  if ("NHG" %in% names(clinical_data)) {
    clinical_data$NHG <- as.character(clinical_data$NHG)
  }
  
  clinical_data <- set_label_safe(clinical_data, "ER", "ER Status")
  clinical_data <- set_label_safe(clinical_data, "PR", "PR Status")
  clinical_data <- set_label_safe(clinical_data, "HER2", "HER2 Status")
  clinical_data <- set_label_safe(clinical_data, "LN", "Lymph Node Status")
  clinical_data <- set_label_safe(clinical_data, "NHG", "Nottingham Histologic Grade (NHG)")
  clinical_data <- set_label_safe(clinical_data, "Size.mm", "Tumor Size (mm)")
  clinical_data <- set_label_safe(clinical_data, "Age", "Age (years)")
  clinical_data <- set_label_safe(clinical_data, "NCN.PAM50", "PAM50 subtype")
  clinical_data <- set_label_safe(clinical_data, "OS_event", "OS Event")
  clinical_data <- set_label_safe(clinical_data, "RFi_event", "RFI Event")
  clinical_data <- set_label_safe(clinical_data, "OS_years", "Overall Survival (years)")
  clinical_data <- set_label_safe(clinical_data, "RFi_years", "Recurrence-Free Interval (years)")
  clinical_data <- set_label_safe(clinical_data, "Group", "Subgroup")
  clinical_data <- set_label_safe(clinical_data, "CompRisk_event_coded", "Competing Risk Outcome")
  clinical_data <- set_label_safe(clinical_data, "time_to_CompRisk_event", "Time to Event/Censoring (years)")
  
  set_factor_safe <- function(data, col, levels_, labels_ = NULL) {
    if (col %in% names(data)) {
      if (is.null(labels_)) {
        data[[col]] <- factor(data[[col]], levels = levels_)
      } else {
        data[[col]] <- factor(data[[col]], levels = levels_, labels = labels_)
      }
    } else {
      warning(sprintf("Column '%s' not found — skipping factor conversion.", col))
    }
    data
  }
  
  clinical_data <- set_factor_safe(clinical_data, "ER", c("Negative", "Positive"))
  clinical_data <- set_factor_safe(clinical_data, "HER2", c("Negative", "Positive"))
  clinical_data <- set_factor_safe(clinical_data, "PR", c("Negative", "Positive"))
  if ("LN" %in% names(clinical_data)) clinical_data$LN <- factor(clinical_data$LN)
  clinical_data <- set_factor_safe(clinical_data, "Group", c("ER+HER2-", "TNBC", "Other"))
  clinical_data <- set_factor_safe(clinical_data, "RFi_event", c("0", "1"))
  clinical_data <- set_factor_safe(clinical_data, "OS_event", c("0", "1"))
  clinical_data <- set_factor_safe(
    clinical_data, "CompRisk_event_coded",
    levels_ = c(0, 1, 2),
    labels_ = c("Censored", "Recurrence", "Death without recurrence")
  )
  
  clinical_data
}

################################################################################
# HELPER: event summary by subgroup, using each group's own evaluation
# horizon (5y for TNBC, 8y for ER+HER2-/Other/All) instead of a fixed
# 1y/5y/10y grid — replaces the old build_rfi_table() + a separate
# competing-risk table with one merged table.
################################################################################

build_event_summary_table <- function(clinical_data) {
  
  group_levels <- levels(clinical_data$Group)
  all_groups <- c(group_levels, "All")
  
  rows <- lapply(all_groups, function(g) {
    
    data_sub <- if (g == "All") clinical_data else clinical_data[clinical_data$Group == g, ]
    eval_time <- get_eval_time(g)
    
    rfi_n <- sum(
      as.numeric(as.character(data_sub$RFi_event)) == 1 &
        data_sub$RFi_years <= eval_time,
      na.rm = TRUE
    )
    
    comprisk_counts <- table(factor(
      data_sub$CompRisk_event_coded,
      levels = c("Censored", "Recurrence", "Death without recurrence")
    ))
    
    data.frame(
      Group = g,
      Eval_years = eval_time,
      N = nrow(data_sub),
      RFI_events_by_eval = rfi_n,
      Censored = as.integer(comprisk_counts["Censored"]),
      Recurrence = as.integer(comprisk_counts["Recurrence"]),
      Death_without_recurrence = as.integer(comprisk_counts["Death without recurrence"])
    )
  })
  
  event_summary <- do.call(rbind, rows)
  event_summary[order(factor(event_summary$Group, levels = c("All", group_levels))), ]
}

################################################################################
# HELPER: render a table1 object to .html and .pdf (via webshot)
################################################################################

export_table1 <- function(table1_obj, output_dir, base_name) {
  
  html_path <- file.path(output_dir, paste0(base_name, ".html"))
  pdf_path  <- file.path(output_dir, paste0(base_name, ".pdf"))
  
  save_html(table1_obj, file = html_path)
  
  webshot::webshot(
    url = html_path,
    file = pdf_path,
    zoom = 1,
    vwidth = 1200,
    vheight = 800
  )
  
  invisible(list(html = html_path, pdf = pdf_path))
}

################################################################################
# MAIN: one Table 1 per set (Train, Test), each split by Group
# (ER+HER2- / TNBC / Other / Total)
################################################################################

SET_CONFIG <- list(
  Train = INFILE_CLINICAL_TRAIN,
  Test  = INFILE_CLINICAL_TEST
)

clinical_by_set <- list()  # keep prepped data around for the combined table below

for (SET_NAME in names(SET_CONFIG)) {
  
  cat("\n")
  cat(paste(rep("=", 80), collapse = ""), "\n")
  cat(sprintf("SET: %s\n", SET_NAME))
  cat(paste(rep("=", 80), collapse = ""), "\n")
  
  clinical_data <- read.csv(SET_CONFIG[[SET_NAME]])
  clinical_data <- prep_clinical(clinical_data)
  clinical_by_set[[SET_NAME]] <- clinical_data
  
  table_1 <- table1(
    ~ LN + NHG + Age + Size.mm + OS_event + OS_years +
      RFi_event + RFi_years + CompRisk_event_coded + time_to_CompRisk_event | Group,
    data = clinical_data,
    overall = c(right = "Total"),
    render.continuous = my.render.cont,
    render.categorical = my.render.cat,
    topclass = "Rtable1-zebra"
  )
  
  export_table1(
    table_1,
    output_dir = BASE_OUTPUT_DIR,
    base_name  = paste0(SET_NAME, "_table1")
  )
  
  cat(sprintf("\nEvent summary by subgroup (%s), group-specific eval horizon:\n", SET_NAME))
  print(build_event_summary_table(clinical_data))
}

################################################################################
# TEST VS TRAIN COMPARISON TABLE
################################################################################

clinical <- rbind(clinical_by_set$Train, clinical_by_set$Test)
clinical$Set <- ifelse(
  clinical$Sample %in% clinical_by_set$Train$Sample,
  "Train", "Test"
)
label(clinical$Set) <- "Set"
clinical$Set <- factor(clinical$Set, levels = c("Train", "Test"))

table_3 <- table1(
  ~ Group + LN + NHG + Age + Size.mm + OS_event + OS_years +
    RFi_event + RFi_years + CompRisk_event_coded + time_to_CompRisk_event | Set,
  data = clinical,
  overall = c(right = "Overall"),
  render.continuous = my.render.cont,
  render.categorical = my.render.cat,
  topclass = "Rtable1-zebra"
)

export_table1(
  table_3,
  output_dir = BASE_OUTPUT_DIR,
  base_name  = "TestVsTrain_table1"
)

################################################################################
# MEDIAN FOLLOW-UP FOR PATIENTS WITH NO EVENTS
################################################################################

median_os_followup <- median(clinical$OS_years[clinical$OS_event == "0"], na.rm = TRUE)
cat("Median OS follow-up (no event):", median_os_followup, "years\n")

median_rfi_followup <- median(clinical$RFi_years[clinical$RFi_event == "0"], na.rm = TRUE)
cat("Median RFI follow-up (no event):", median_rfi_followup, "years\n")

################################################################################
################################################################################

if (LOGGING) {
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}