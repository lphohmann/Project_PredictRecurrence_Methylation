#!/usr/bin/env Rscript
################################################################################
# Event distribution in train and test set
# Author: Lennart Hohmann
################################################################################
rm(list = ls())
setwd("~/PhD_Workspace/Project_PredictRecurrence_Methylation/")
source("./Src/common_utility_functions.R")
source("./Src/modelling_functions.R")
source("./Src/plotting_functions.R")

install_and_load("dplyr")
install_and_load("tidyr")
install_and_load("readr")
install_and_load("openxlsx")
install_and_load("ggplot2")

################################################################################
# INPUT / OUTPUT
################################################################################
SCRIPT_NAME <- "5_EventDistribution"

INFILE_CLINICAL_TEST    <- "./Data/Clinical/test_clinical.csv"
INFILE_CLINICAL_TRAIN   <- "./Data/Clinical/train_clinical.csv"
COHORT_TEST_IDS <- list(
  TNBC     = "./Data/Set_definitions/Sample_sets/Test_subcohorts/TNBC_test_ids.csv",
  ERpHER2n = "./Data/Set_definitions/Sample_sets/Test_subcohorts/ERpHER2n_test_ids.csv",
  All      = "./Data/Set_definitions/Sample_sets/Test_subcohorts/All_test_ids.csv"
)
COHORT_TRAIN_IDS <- list(
  TNBC     = "./Data/Set_definitions/Sample_sets/Train_subcohorts/TNBC_train_ids.csv",
  ERpHER2n = "./Data/Set_definitions/Sample_sets/Train_subcohorts/ERpHER2n_train_ids.csv",
  All      = "./Data/Set_definitions/Sample_sets/Train_subcohorts/All_train_ids.csv"
)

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
# LOAD CLINICAL DATA
################################################################################

clinical_test <- read_csv(
  INFILE_CLINICAL_TEST,
  show_col_types = FALSE
)

clinical_train <- read_csv(
  INFILE_CLINICAL_TRAIN,
  show_col_types = FALSE
)

################################################################################
# SET CONFIG: bundles everything that differs between train and test
# so the loop below doesn't need separate code paths for each
################################################################################

SET_CONFIG <- list(
  Train = list(
    clinical  = clinical_train,
    cohort_ids = COHORT_TRAIN_IDS
  ),
  Test = list(
    clinical  = clinical_test,
    cohort_ids = COHORT_TEST_IDS
  )
)

################################################################################
# HELPER: process one cohort within one set, return the two ggplot objects
# (kept as a function so the exact same logic runs for every set x cohort
# combination instead of being duplicated)
################################################################################

process_cohort <- function(clinical_all, cohort_name, id_path, eval_times, set_name) {
  
  cat("\n")
  cat(paste(rep("=", 80), collapse = ""), "\n")
  cat(sprintf("SET: %s | COHORT: %s\n", set_name, cohort_name))
  cat(paste(rep("=", 80), collapse = ""), "\n")
  
  ##############################################################################
  # SUBSET CLINICAL DATA
  ##############################################################################
  
  ids <- read_csv(
    id_path,
    col_names = FALSE,
    show_col_types = FALSE
  )[[1]]
  
  clinical_data <- clinical_all %>%
    filter(Sample %in% ids)
  
  ##############################################################################
  # DEFINE COMPETING-RISK OUTCOME
  ##############################################################################
  
  clinical_data$DeathNoR_event <- as.integer(
    clinical_data$OS_event == 1 &
      clinical_data$RFi_event == 0
  )
  
  clinical_data$DeathNoR_years <- clinical_data$OS_years
  
  clinical_data$CompRisk_event_coded <- 0
  clinical_data$CompRisk_event_coded[clinical_data$RFi_event == 1] <- 1
  clinical_data$CompRisk_event_coded[clinical_data$DeathNoR_event == 1] <- 2
  
  clinical_data$time_to_CompRisk_event <- pmin(
    clinical_data$RFi_years,
    clinical_data$DeathNoR_years
  )
  
  ##############################################################################
  # OUTCOME SUMMARY
  ##############################################################################
  
  cat("\nCompeting risks summary:\n")
  cat(sprintf(
    "  Censored: %d (%.1f%%)\n",
    sum(clinical_data$CompRisk_event_coded == 0),
    100 * mean(clinical_data$CompRisk_event_coded == 0)
  ))
  cat(sprintf(
    "  RFI events: %d (%.1f%%)\n",
    sum(clinical_data$CompRisk_event_coded == 1),
    100 * mean(clinical_data$CompRisk_event_coded == 1)
  ))
  cat(sprintf(
    "  Death without recurrence: %d (%.1f%%)\n",
    sum(clinical_data$CompRisk_event_coded == 2),
    100 * mean(clinical_data$CompRisk_event_coded == 2)
  ))
  
  ##############################################################################
  # EVENT COUNTS BY YEAR
  ##############################################################################
  
  cat("\n========== EVENT COUNTS BY YEAR ==========\n")
  
  event_counts <- data.frame(
    year = eval_times,
    cum_recurrences = sapply(eval_times, function(t) {
      sum(clinical_data$CompRisk_event_coded == 1 &
            clinical_data$time_to_CompRisk_event <= t)
    }),
    cum_competing = sapply(eval_times, function(t) {
      sum(clinical_data$CompRisk_event_coded == 2 &
            clinical_data$time_to_CompRisk_event <= t)
    }),
    still_at_risk = sapply(eval_times, function(t) {
      sum(clinical_data$time_to_CompRisk_event > t)
    })
  )
  
  event_counts$recurrences_in_year <- c(
    event_counts$cum_recurrences[1],
    diff(event_counts$cum_recurrences)
  )
  
  print(event_counts)
  
  cat(sprintf("\nTotal %s set N (%s): %d\n", set_name, cohort_name, nrow(clinical_data)))
  cat(sprintf("Max follow-up time: %.2f years\n", max(clinical_data$time_to_CompRisk_event)))
  cat(sprintf("Median follow-up time: %.2f years\n", median(clinical_data$time_to_CompRisk_event)))
  
  ##############################################################################
  # FOLLOW-UP QUANTILES
  ##############################################################################
  
  quantiles_check <- c(0.25, 0.50, 0.75, 0.90)
  
  followup_quantiles <- data.frame(
    quantile = quantiles_check,
    followup_years = quantile(
      clinical_data$time_to_CompRisk_event,
      probs = quantiles_check
    )
  )
  
  cat("\nFollow-up time quantiles:\n")
  print(round(followup_quantiles, 2))
  
  ##############################################################################
  # PLOTTING DATA
  ##############################################################################
  
  plot_data <- clinical_data %>%
    transmute(
      time = time_to_CompRisk_event,
      status = CompRisk_event_coded,
      event_type = factor(
        status,
        levels = c(0, 1, 2),
        labels = c("Censoring", "Recurrence", "Competing event")
      )
    )
  
  ##############################################################################
  # PLOT 1: EVENTS AND CENSORING PER YEAR
  ##############################################################################
  
  yearly_counts <- plot_data %>%
    mutate(
      year = ceiling(time),
      year = pmax(year, 1)
    ) %>%
    count(year, event_type, name = "n") %>%
    complete(
      year = seq_len(ceiling(max(plot_data$time))),
      event_type,
      fill = list(n = 0)
    )
  
  p_event_distribution <- ggplot(
    yearly_counts,
    aes(x = year, y = n, fill = event_type)
  ) +
    geom_col(position = "dodge") +
    scale_x_continuous(breaks = seq_len(ceiling(max(plot_data$time)))) +
    labs(
      title = "Events and censoring over follow-up",
      subtitle = paste0(set_name, " set: ", cohort_name),
      x = "Follow-up year",
      y = "Number of patients",
      fill = NULL
    ) +
    theme_classic() +
    theme(
      legend.position = "top",
      axis.text.x = element_text(angle = 45, hjust = 1)
    )
  
  ##############################################################################
  # PLOT 2: NUMBER STILL AT RISK
  ##############################################################################
  
  risk_times <- seq(0, ceiling(max(plot_data$time)), by = 1)
  
  risk_table <- data.frame(
    time = risk_times,
    still_at_risk = sapply(risk_times, function(t) sum(plot_data$time >= t))
  )
  
  p_at_risk <- ggplot(risk_table, aes(x = time, y = still_at_risk)) +
    geom_step(linewidth = 0.9) +
    geom_point(size = 2) +
    geom_vline(xintercept = eval_times, linetype = "dashed", alpha = 0.5) +
    scale_x_continuous(breaks = seq_len(ceiling(max(plot_data$time)))) +
    labs(
      title = "Number of patients still at risk",
      subtitle = paste0(set_name, " set: ", cohort_name, " - dashed lines indicate evaluation horizons"),
      x = "Time since baseline, years",
      y = "Number still at risk"
    ) +
    theme_classic()
  
  # return both plots so the caller can print them into the multi-page PDF
  list(event_distribution = p_event_distribution, at_risk = p_at_risk)
}

################################################################################
# MAIN LOOP: outer loop over set (Train/Test), inner loop over cohort.
# One PDF per set, with 2 pages per cohort (6 pages total: 3 cohorts x 2 plots)
################################################################################

for (SET_NAME in names(SET_CONFIG)) {
  
  cfg <- SET_CONFIG[[SET_NAME]]
  
  pdf_path <- file.path(
    BASE_OUTPUT_DIR,
    sprintf("%s_event_distribution.pdf", tolower(SET_NAME))
  )
  
  # onefile = TRUE (default) means every print() below adds a page to
  # this single PDF rather than overwriting it or creating separate files
  pdf(pdf_path, width = 7, height = 5, onefile = TRUE)
  
  for (COHORT_NAME in names(cfg$cohort_ids)) {
    
    EVAL_TIMES <- if (COHORT_NAME == "TNBC") 1:5 else 1:8
    
    plots <- process_cohort(
      clinical_all = cfg$clinical,
      cohort_name  = COHORT_NAME,
      id_path      = cfg$cohort_ids[[COHORT_NAME]],
      eval_times   = EVAL_TIMES,
      set_name     = SET_NAME
    )
    
    print(plots$event_distribution)
    print(plots$at_risk)
  }
  
  dev.off()
}

################################################################################
################################################################################

if (LOGGING) {
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}
