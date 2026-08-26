#!/usr/bin/env Rscript
################################################################################
# Follow-up comparison: Rel4 vs Rel7 (All cohort, Train + Test) - quick look
# Author: Lennart Hohmann
################################################################################
rm(list = ls())
setwd("~/PhD_Workspace/Project_PredictRecurrence_Methylation/")
source("./Src/common_utility_functions.R")
source("./Src/modelling_functions.R")

install_and_load("dplyr")
install_and_load("readr")
install_and_load("tidyr")
install_and_load("ggplot2")

################################################################################
# INPUT
################################################################################

INFILE_CLINICAL_REL7  <- "./Data/Clinical/NKBCderived.txt"
INFILE_CLINICAL_TEST  <- "./Data/Clinical/test_clinical.csv"
INFILE_CLINICAL_TRAIN <- "./Data/Clinical/train_clinical.csv"
INFILE_ALL_TRAIN_IDS  <- "./Data/Set_definitions/Sample_sets/Train_subcohorts/All_train_ids.csv"
INFILE_ALL_TEST_IDS   <- "./Data/Set_definitions/Sample_sets/Test_subcohorts/All_test_ids.csv"

EVAL_TIMES <- 1:12   # evaluation horizons used for the "All" cohort elsewhere in the project
quantiles_check <- c(0.25, 0.50, 0.75, 0.90)

BASE_OUTPUT_DIR <- "./Output/Cohort_description/2_FU_Rel4vsRel7"
dir.create(BASE_OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

################################################################################
# LOAD CLINICAL DATA
################################################################################

clinical_test  <- read_csv(INFILE_CLINICAL_TEST,  show_col_types = FALSE)
clinical_train <- read_csv(INFILE_CLINICAL_TRAIN, show_col_types = FALSE)

clinical_rel7 <- read_delim(INFILE_CLINICAL_REL7, delim = "\t", show_col_types = FALSE)

# the "parsing issues" warning after read_delim means it guessed a column's
# type from the first ~1000 rows and hit something that didn't fit later on
# (e.g. it guessed integer, then hit a decimal or "NA"/"." string further
# down) - anywhere that happened, that cell becomes NA. Check this BEFORE
# trusting rfi_days/oas_days, since it can silently create the missing
# follow-up times we're chasing below.
print(problems(clinical_rel7))

cat(sprintf("\nrfi_days: %d NA out of %d\n", sum(is.na(clinical_rel7$rfi_days)), nrow(clinical_rel7)))
cat(sprintf("oas_days: %d NA out of %d\n", sum(is.na(clinical_rel7$oas_days)), nrow(clinical_rel7)))

rel4_full <- loadRData("./Data/Clinical/Summarized_SCAN_B_rel4_NPJbreastCancer_with_ExternalReview_Bosch_data.RData")
clinical_rel7$Sample    <- rel4_full$Sample[match(clinical_rel7$CaseName, rel4_full$Case)]
clinical_rel7$rfi_years <- clinical_rel7$rfi_days / 365
clinical_rel7$oas_years <- clinical_rel7$oas_days / 365

################################################################################
# LOAD "ALL" TRAIN / TEST SAMPLE IDS
################################################################################

train_ids <- read_csv(INFILE_ALL_TRAIN_IDS, col_names = FALSE, show_col_types = FALSE)[[1]]
test_ids  <- read_csv(INFILE_ALL_TEST_IDS,  col_names = FALSE, show_col_types = FALSE)[[1]]

################################################################################
# CHECK: HOW MANY TRAIN/TEST "ALL" IDS ARE MISSING FROM REL7?
# (they should all be there - this just makes a silent join failure visible
# instead of it quietly showing up later as a smaller N)
################################################################################

n_train_missing_rel7 <- sum(!(train_ids %in% clinical_rel7$Sample))
n_test_missing_rel7  <- sum(!(test_ids  %in% clinical_rel7$Sample))

cat(sprintf("Train (All): %d / %d samples NOT found in Rel7\n", n_train_missing_rel7, length(train_ids)))
cat(sprintf("Test  (All): %d / %d samples NOT found in Rel7\n", n_test_missing_rel7, length(test_ids)))

################################################################################
# Save alternative test set:
# same structure as rel4 test, updated outcomes from rel7
################################################################################

# Keep only test samples available in rel7
clinical_test_rel7 <- clinical_test[
  clinical_test$Sample %in% clinical_rel7$Sample,
]

# Match rel7 rows to test-set order
idx <- match(clinical_test_rel7$Sample, clinical_rel7$Sample)

# Check that every selected sample matched exactly
sum(is.na(idx))

# Update outcomes from rel7
clinical_test_rel7$OS_event  <- clinical_rel7$oas_event[idx]
clinical_test_rel7$RFi_event <- clinical_rel7$rfi_event[idx]
clinical_test_rel7$OS_years  <- clinical_rel7$oas_years[idx]
clinical_test_rel7$RFi_years <- clinical_rel7$rfi_years[idx]

# Keep only ER+HER2- cohort
clinical_test_rel7 <- clinical_test_rel7[
  clinical_test_rel7$Group == "ER+HER2-",
]

################################################################################
# BACKFILL MISSING REL7 RFI OUTCOMES FROM REL4
#
# Six ER+HER2- test-set patients have missing RFI outcome information in rel7
# (both RFi_event and RFi_years are NA), although valid RFI information is
# available for these same patients in the original rel4 test set.
#
# For these six patients only, RFi_event and RFi_years are therefore carried
# forward from rel4. All other patients use rel7 RFI outcomes, and OS outcomes
# remain those from rel7 for all patients.
################################################################################

missing_rfi <- is.na(clinical_test_rel7$RFi_event) |
  is.na(clinical_test_rel7$RFi_years)

missing_rfi_ids <- clinical_test_rel7$Sample[missing_rfi]

cat("RFI outcomes backfilled from rel4:", sum(missing_rfi), "\n")
print(missing_rfi_ids)

rel4_idx <- match(
  clinical_test_rel7$Sample[missing_rfi],
  clinical_test$Sample
)

clinical_test_rel7$RFi_event[missing_rfi] <- clinical_test$RFi_event[rel4_idx]
clinical_test_rel7$RFi_years[missing_rfi] <- clinical_test$RFi_years[rel4_idx]

# Final outcome missingness check
colSums(is.na(
  clinical_test_rel7[, c(
    "OS_event",
    "RFi_event",
    "OS_years",
    "RFi_years"
  )]
))

View(clinical_test_rel7)
table(clinical_test_rel7$RFi_event)
# Save updated clinical test set
write_csv(
  clinical_test_rel7,
  "./Data/Clinical/test_clinical_rel7.csv"
)

dim(clinical_test_rel7)

# Save matching test-set IDs
rel7_test_ids <- clinical_test_rel7$Sample
save(
  rel7_test_ids,
  file = "./Data/Clinical/test_ids_rel7.RData"
)

################################################################################
# SUBSET EACH RELEASE x SET, DEFINE COMPETING-RISK OUTCOME
################################################################################

rel4_train <- clinical_train %>% filter(Sample %in% train_ids)
rel4_test  <- clinical_test  %>% filter(Sample %in% test_ids)
rel7_train <- clinical_rel7  %>% filter(Sample %in% train_ids)
rel7_test  <- clinical_rel7  %>% filter(Sample %in% test_ids)

rel4_train <- define_competing_risk_outcome(
  clinical_data = rel4_train, rfi_event_col = "RFi_event", rfi_time_col = "RFi_years",
  os_event_col = "OS_event", os_time_col = "OS_years"
)
print("for rel4_train")


rel4_test <- define_competing_risk_outcome(
  clinical_data = rel4_test, rfi_event_col = "RFi_event", rfi_time_col = "RFi_years",
  os_event_col = "OS_event", os_time_col = "OS_years"
)
print("for rel4_test")
# NOTE: check these two event column names against colnames(clinical_rel7) -
# "rfi_event"/"oas_event" are a guess, unlike rfi_years/oas_years which you
# derived yourself above
rel7_train <- define_competing_risk_outcome(
  clinical_data = rel7_train, rfi_event_col = "rfi_event", rfi_time_col = "rfi_years",
  os_event_col = "oas_event", os_time_col = "oas_years"
)
print("for rel7_train")

rel7_test <- define_competing_risk_outcome(
  clinical_data = rel7_test, rfi_event_col = "rfi_event", rfi_time_col = "rfi_years",
  os_event_col = "oas_event", os_time_col = "oas_years"
)
print("for rel7_test")


################################################################################
# EVENT COUNTS BY YEAR + FOLLOW-UP QUANTILES
# same block repeated 4x (Rel4/Rel7 x Train/Test) rather than a function, so
# each block is self-contained and easy to read top to bottom
################################################################################

# ---- Rel4 | Train | All ----
cat("\n==================== Rel4 | Train | All ====================\n")
cat(sprintf("N = %d\n", nrow(rel4_train)))
print(data.frame(
  year = EVAL_TIMES,
  cum_recurrences = sapply(EVAL_TIMES, function(t) sum(rel4_train$CompRisk_event_coded == 1 & rel4_train$time_to_CompRisk_event <= t)),
  cum_competing   = sapply(EVAL_TIMES, function(t) sum(rel4_train$CompRisk_event_coded == 2 & rel4_train$time_to_CompRisk_event <= t)),
  still_at_risk   = sapply(EVAL_TIMES, function(t) sum(rel4_train$time_to_CompRisk_event > t))
))
cat("Follow-up quantiles (years):\n")
print(round(quantile(rel4_train$time_to_CompRisk_event, probs = quantiles_check), 2))
cat(sprintf("Max FU: %.2f | Median FU: %.2f\n", max(rel4_train$time_to_CompRisk_event), median(rel4_train$time_to_CompRisk_event)))

# ---- Rel4 | Test | All ----
cat("\n==================== Rel4 | Test | All ====================\n")
cat(sprintf("N = %d\n", nrow(rel4_test)))
print(data.frame(
  year = EVAL_TIMES,
  cum_recurrences = sapply(EVAL_TIMES, function(t) sum(rel4_test$CompRisk_event_coded == 1 & rel4_test$time_to_CompRisk_event <= t)),
  cum_competing   = sapply(EVAL_TIMES, function(t) sum(rel4_test$CompRisk_event_coded == 2 & rel4_test$time_to_CompRisk_event <= t)),
  still_at_risk   = sapply(EVAL_TIMES, function(t) sum(rel4_test$time_to_CompRisk_event > t))
))
cat("Follow-up quantiles (years):\n")
print(round(quantile(rel4_test$time_to_CompRisk_event, probs = quantiles_check), 2))
cat(sprintf("Max FU: %.2f | Median FU: %.2f\n", max(rel4_test$time_to_CompRisk_event), median(rel4_test$time_to_CompRisk_event)))

# ---- Rel7 | Train | All ----
cat("\n==================== Rel7 | Train | All ====================\n")
cat(sprintf("N = %d\n", nrow(rel7_train)))
n_na_rel7_train <- sum(is.na(rel7_train$time_to_CompRisk_event))
if (n_na_rel7_train > 0) {
  cat(sprintf("WARNING: %d / %d samples have NA follow-up time - excluded from still_at_risk/quantiles/max/median below (see problems(clinical_rel7) above for why)\n",
              n_na_rel7_train, nrow(rel7_train)))
}
print(data.frame(
  year = EVAL_TIMES,
  cum_recurrences = sapply(EVAL_TIMES, function(t) sum(rel7_train$CompRisk_event_coded == 1 & rel7_train$time_to_CompRisk_event <= t, na.rm = TRUE)),
  cum_competing   = sapply(EVAL_TIMES, function(t) sum(rel7_train$CompRisk_event_coded == 2 & rel7_train$time_to_CompRisk_event <= t, na.rm = TRUE)),
  still_at_risk   = sapply(EVAL_TIMES, function(t) sum(rel7_train$time_to_CompRisk_event > t, na.rm = TRUE))
))
cat("Follow-up quantiles (years):\n")
print(round(quantile(rel7_train$time_to_CompRisk_event, probs = quantiles_check, na.rm = TRUE), 2))
cat(sprintf("Max FU: %.2f | Median FU: %.2f\n", max(rel7_train$time_to_CompRisk_event, na.rm = TRUE), median(rel7_train$time_to_CompRisk_event, na.rm = TRUE)))

# ---- Rel7 | Test | All ----
cat("\n==================== Rel7 | Test | All ====================\n")
cat(sprintf("N = %d\n", nrow(rel7_test)))
n_na_rel7_test <- sum(is.na(rel7_test$time_to_CompRisk_event))
if (n_na_rel7_test > 0) {
  cat(sprintf("WARNING: %d / %d samples have NA follow-up time - excluded from still_at_risk/quantiles/max/median below (see problems(clinical_rel7) above for why)\n",
              n_na_rel7_test, nrow(rel7_test)))
}
print(data.frame(
  year = EVAL_TIMES,
  cum_recurrences = sapply(EVAL_TIMES, function(t) sum(rel7_test$CompRisk_event_coded == 1 & rel7_test$time_to_CompRisk_event <= t, na.rm = TRUE)),
  cum_competing   = sapply(EVAL_TIMES, function(t) sum(rel7_test$CompRisk_event_coded == 2 & rel7_test$time_to_CompRisk_event <= t, na.rm = TRUE)),
  still_at_risk   = sapply(EVAL_TIMES, function(t) sum(rel7_test$time_to_CompRisk_event > t, na.rm = TRUE))
))
cat("Follow-up quantiles (years):\n")
print(round(quantile(rel7_test$time_to_CompRisk_event, probs = quantiles_check, na.rm = TRUE), 2))
cat(sprintf("Max FU: %.2f | Median FU: %.2f\n", max(rel7_test$time_to_CompRisk_event, na.rm = TRUE), median(rel7_test$time_to_CompRisk_event, na.rm = TRUE)))

################################################################################
# PLOTS
# same 2 plot types as the original script (events/censoring per year, and
# number still at risk), built once per Release x Set, plus a Rel4-vs-Rel7
# overlay per Set so the two releases sit on the same axes.
# NA follow-up rows (see warnings above) are dropped here with filter() -
# they can't be plotted against a time axis, same reason they were excluded
# from the stats above.
################################################################################

pdf_path <- file.path(BASE_OUTPUT_DIR, "Rel4_vs_Rel7_quicklook.pdf")
pdf(pdf_path, width = 7, height = 5, onefile = TRUE)

# ---- Rel4 | Train ----
plot_data <- rel4_train %>%
  filter(!is.na(time_to_CompRisk_event)) %>%
  transmute(time = time_to_CompRisk_event, status = CompRisk_event_coded,
            event_type = factor(status, levels = c(0, 1, 2), labels = c("Censoring", "Recurrence", "Competing event")))
yearly_counts_rel4_train <- plot_data %>%
  mutate(year = pmax(ceiling(time), 1)) %>%
  count(year, event_type, name = "n") %>%
  complete(year = seq_len(ceiling(max(plot_data$time))), event_type, fill = list(n = 0))
risk_table_rel4_train <- data.frame(
  time = seq(0, ceiling(max(plot_data$time)), by = 1)
) %>% mutate(still_at_risk = sapply(time, function(t) sum(plot_data$time >= t)))

print(ggplot(yearly_counts_rel4_train, aes(x = year, y = n, fill = event_type)) +
        geom_col(position = "dodge") +
        labs(title = "Events and censoring over follow-up", subtitle = "Rel4 - Train set: All",
             x = "Follow-up year", y = "Number of patients", fill = NULL) +
        theme_classic() + theme(legend.position = "top"))

print(ggplot(risk_table_rel4_train, aes(x = time, y = still_at_risk)) +
        geom_step(linewidth = 0.9) + geom_point(size = 2) +
        geom_vline(xintercept = EVAL_TIMES, linetype = "dashed", alpha = 0.5) +
        labs(title = "Number of patients still at risk", subtitle = "Rel4 - Train set: All",
             x = "Time since baseline, years", y = "Number still at risk") +
        theme_classic())

# ---- Rel4 | Test ----
plot_data <- rel4_test %>%
  filter(!is.na(time_to_CompRisk_event)) %>%
  transmute(time = time_to_CompRisk_event, status = CompRisk_event_coded,
            event_type = factor(status, levels = c(0, 1, 2), labels = c("Censoring", "Recurrence", "Competing event")))
yearly_counts_rel4_test <- plot_data %>%
  mutate(year = pmax(ceiling(time), 1)) %>%
  count(year, event_type, name = "n") %>%
  complete(year = seq_len(ceiling(max(plot_data$time))), event_type, fill = list(n = 0))
risk_table_rel4_test <- data.frame(
  time = seq(0, ceiling(max(plot_data$time)), by = 1)
) %>% mutate(still_at_risk = sapply(time, function(t) sum(plot_data$time >= t)))

print(ggplot(yearly_counts_rel4_test, aes(x = year, y = n, fill = event_type)) +
        geom_col(position = "dodge") +
        labs(title = "Events and censoring over follow-up", subtitle = "Rel4 - Test set: All",
             x = "Follow-up year", y = "Number of patients", fill = NULL) +
        theme_classic() + theme(legend.position = "top"))

print(ggplot(risk_table_rel4_test, aes(x = time, y = still_at_risk)) +
        geom_step(linewidth = 0.9) + geom_point(size = 2) +
        geom_vline(xintercept = EVAL_TIMES, linetype = "dashed", alpha = 0.5) +
        labs(title = "Number of patients still at risk", subtitle = "Rel4 - Test set: All",
             x = "Time since baseline, years", y = "Number still at risk") +
        theme_classic())

# ---- Rel7 | Train ----
plot_data <- rel7_train %>%
  filter(!is.na(time_to_CompRisk_event)) %>%
  transmute(time = time_to_CompRisk_event, status = CompRisk_event_coded,
            event_type = factor(status, levels = c(0, 1, 2), labels = c("Censoring", "Recurrence", "Competing event")))
yearly_counts_rel7_train <- plot_data %>%
  mutate(year = pmax(ceiling(time), 1)) %>%
  count(year, event_type, name = "n") %>%
  complete(year = seq_len(ceiling(max(plot_data$time))), event_type, fill = list(n = 0))
risk_table_rel7_train <- data.frame(
  time = seq(0, ceiling(max(plot_data$time)), by = 1)
) %>% mutate(still_at_risk = sapply(time, function(t) sum(plot_data$time >= t)))

print(ggplot(yearly_counts_rel7_train, aes(x = year, y = n, fill = event_type)) +
        geom_col(position = "dodge") +
        labs(title = "Events and censoring over follow-up", subtitle = "Rel7 - Train set: All",
             x = "Follow-up year", y = "Number of patients", fill = NULL) +
        theme_classic() + theme(legend.position = "top"))

print(ggplot(risk_table_rel7_train, aes(x = time, y = still_at_risk)) +
        geom_step(linewidth = 0.9) + geom_point(size = 2) +
        geom_vline(xintercept = EVAL_TIMES, linetype = "dashed", alpha = 0.5) +
        labs(title = "Number of patients still at risk", subtitle = "Rel7 - Train set: All",
             x = "Time since baseline, years", y = "Number still at risk") +
        theme_classic())

# ---- Rel7 | Test ----
plot_data <- rel7_test %>%
  filter(!is.na(time_to_CompRisk_event)) %>%
  transmute(time = time_to_CompRisk_event, status = CompRisk_event_coded,
            event_type = factor(status, levels = c(0, 1, 2), labels = c("Censoring", "Recurrence", "Competing event")))
yearly_counts_rel7_test <- plot_data %>%
  mutate(year = pmax(ceiling(time), 1)) %>%
  count(year, event_type, name = "n") %>%
  complete(year = seq_len(ceiling(max(plot_data$time))), event_type, fill = list(n = 0))
risk_table_rel7_test <- data.frame(
  time = seq(0, ceiling(max(plot_data$time)), by = 1)
) %>% mutate(still_at_risk = sapply(time, function(t) sum(plot_data$time >= t)))

print(ggplot(yearly_counts_rel7_test, aes(x = year, y = n, fill = event_type)) +
        geom_col(position = "dodge") +
        labs(title = "Events and censoring over follow-up", subtitle = "Rel7 - Test set: All",
             x = "Follow-up year", y = "Number of patients", fill = NULL) +
        theme_classic() + theme(legend.position = "top"))

print(ggplot(risk_table_rel7_test, aes(x = time, y = still_at_risk)) +
        geom_step(linewidth = 0.9) + geom_point(size = 2) +
        geom_vline(xintercept = EVAL_TIMES, linetype = "dashed", alpha = 0.5) +
        labs(title = "Number of patients still at risk", subtitle = "Rel7 - Test set: All",
             x = "Time since baseline, years", y = "Number still at risk") +
        theme_classic())

# ---- Rel4 vs Rel7 overlay | Train ----
combined_yearly <- bind_rows(
  yearly_counts_rel4_train %>% mutate(Release = "Rel4"),
  yearly_counts_rel7_train %>% mutate(Release = "Rel7")
)
print(ggplot(combined_yearly, aes(x = year, y = n, fill = Release)) +
        geom_col(position = "dodge") +
        facet_wrap(~event_type, ncol = 1, scales = "free_y") +
        labs(title = "Events and censoring per year: Rel4 vs Rel7", subtitle = "Train set: All",
             x = "Follow-up year", y = "Number of patients", fill = NULL) +
        theme_classic() + theme(legend.position = "top"))

combined_risk <- bind_rows(
  risk_table_rel4_train %>% mutate(Release = "Rel4"),
  risk_table_rel7_train %>% mutate(Release = "Rel7")
)
print(ggplot(combined_risk, aes(x = time, y = still_at_risk, color = Release)) +
        geom_step(linewidth = 0.9) + geom_point(size = 1.5) +
        labs(title = "Number still at risk: Rel4 vs Rel7", subtitle = "Train set: All",
             x = "Time since baseline, years", y = "Number still at risk") +
        theme_classic())

# ---- Rel4 vs Rel7 overlay | Test ----
combined_yearly <- bind_rows(
  yearly_counts_rel4_test %>% mutate(Release = "Rel4"),
  yearly_counts_rel7_test %>% mutate(Release = "Rel7")
)
print(ggplot(combined_yearly, aes(x = year, y = n, fill = Release)) +
        geom_col(position = "dodge") +
        facet_wrap(~event_type, ncol = 1, scales = "free_y") +
        labs(title = "Events and censoring per year: Rel4 vs Rel7", subtitle = "Test set: All",
             x = "Follow-up year", y = "Number of patients", fill = NULL) +
        theme_classic() + theme(legend.position = "top"))

combined_risk <- bind_rows(
  risk_table_rel4_test %>% mutate(Release = "Rel4"),
  risk_table_rel7_test %>% mutate(Release = "Rel7")
)
print(ggplot(combined_risk, aes(x = time, y = still_at_risk, color = Release)) +
        geom_step(linewidth = 0.9) + geom_point(size = 1.5) +
        labs(title = "Number still at risk: Rel4 vs Rel7", subtitle = "Test set: All",
             x = "Time since baseline, years", y = "Number still at risk") +
        theme_classic())

dev.off()

cat(sprintf("\nPlots written to: %s\n", pdf_path))