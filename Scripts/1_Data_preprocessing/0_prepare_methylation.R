#!/usr/bin/env Rscript
#----------------------------------------------------------------------
# empty environment
rm(list=ls())
# set working directory to the project directory
setwd("~/PhD_Workspace/Project_PredictRecurrence_Methylation/")
#source("./Src/utils.R")
source("./Src/common_utility_functions.R")

#----------------------------------------------------------------------
# packages
install_and_load("data.table")
#----------------------------------------------------------------------
# input paths
infile.0 <- "./Data/Set_definitions/Sample_sets/train_ids.csv"
infile.1 <- "./Data/Set_definitions/Sample_sets/test_ids.csv"

# Test-set/singlet methylation matrix
infile.2 <- "./Data/Molecular/Cohorts/TestSetSamples_Singlets_betaMatrix_V1_V2_reduced_717459commonCpGs_n2601.RData"
# TNBC n136 cohort: two array batches
infile.3 <- "./Data/Molecular/Cohorts/GSE290981_ProcessedData_LUepic_V2_CpGnameChange.txt"
infile.4 <- "./Data/Molecular/Cohorts/GSE290981_ProcessedData_LUepic_V1.txt"
# TNBC n235 cohort
infile.5 <- "./Data/Molecular/Cohorts/TNBC_unadjusted.RData"
# Lookup table for TNBC n235 sample IDs
infile.6 <- "./Data/Molecular/Cohorts/Updated_merged_annotations_n235_WGS_MethylationCohort.RData"
# MO cohort
infile.7 <- "./Data/Molecular/Cohorts/MO_train_unadjusted.RData"
# ER+HER2- cohort
infile.8 <- "./Data/Molecular/Cohorts/ERpHER2n_WGSset_unadjusted.RData"
#----------------------------------------------------------------------
# Output paths
#----------------------------------------------------------------------

output.path <- "./Data/Molecular/"
dir.create(output.path, showWarnings = FALSE, recursive = TRUE)

outfile.1 <- paste0(output.path, "train_methylation.csv")
outfile.2 <- paste0(output.path, "test_methylation.csv")

################################################################################
# LOGGING
################################################################################
LOGGING <- TRUE

if (LOGGING) {
  log_path <- file.path(output.path, "0_prepare_methylation_run.log")
  log_con <- file(log_path, open = "wt")
  sink(log_con, type = "output", split = TRUE)
  sink(log_con, type = "message")
}

#----------------------------------------------------------------------
# Helper functions
#----------------------------------------------------------------------

clean_sample_colnames <- function(df) {
  colnames(df) <- gsub("\\.tsv$", "", colnames(df))
  colnames(df) <- sub("\\..*", "", colnames(df))
  df
}
add_id_ref <- function(df) {
  df$ID_REF <- rownames(df)
  rownames(df) <- NULL
  df <- df[, c("ID_REF", setdiff(names(df), "ID_REF"))]
  df
}
subset_and_order <- function(df, cpg.ids) {
  df <- df[df$ID_REF %in% cpg.ids, ]
  df[order(df$ID_REF), ]
}
select_new_samples <- function(df, required.ids, existing.ids) {
  samples.to.add <- setdiff(
    intersect(required.ids, colnames(df)),
    existing.ids
  )
  df[, c("ID_REF", samples.to.add), drop = FALSE]
}

#----------------------------------------------------------------------
# Load train and test sample IDs
#----------------------------------------------------------------------

train.ids <- read.table(infile.0)[[1]]
test.ids  <- read.table(infile.1)[[1]]

all.ids <- unique(c(train.ids, test.ids))

cat("Training samples:", length(train.ids), "\n")
cat("Test samples:", length(test.ids), "\n")
cat("Total required samples:", length(all.ids), "\n")

#----------------------------------------------------------------------
# Load and prepare MO cohort
#----------------------------------------------------------------------

mo.unadjusted <- as.data.frame(
  loadRData(infile.7)
)

mo.unadjusted <- clean_sample_colnames(
  mo.unadjusted
)

mo.unadjusted <- add_id_ref(
  mo.unadjusted
)
#str(mo.unadjusted)
#----------------------------------------------------------------------
# Load and prepare TNBC n136 batches
#----------------------------------------------------------------------

tnbc136.batch1 <- as.data.frame(
  read.table(
    infile.3,
    header = TRUE,
    check.names = FALSE
  )
)

tnbc136.batch1 <- tnbc136.batch1[
  ,
  !grepl("Detection_Pval", colnames(tnbc136.batch1))
]

tnbc136.batch1 <- clean_sample_colnames(
  tnbc136.batch1
)

# Remove appended text from CpG IDs
tnbc136.batch1$ID_REF <- gsub(
  "_.*$",
  "",
  tnbc136.batch1$ID_REF
)


tnbc136.batch2 <- as.data.frame(
  read.table(
    infile.4,
    header = TRUE,
    check.names = FALSE
  )
)

tnbc136.batch2 <- tnbc136.batch2[
  ,
  !grepl("Detection_Pval", colnames(tnbc136.batch2))
]

tnbc136.batch2 <- clean_sample_colnames(
  tnbc136.batch2
)

# Combine the two TNBC n136 batches
tnbc136.unadjusted <- merge(
  tnbc136.batch1,
  tnbc136.batch2,
  by = "ID_REF"
)

rm(
  tnbc136.batch1,
  tnbc136.batch2
)
#str(tnbc136.unadjusted)
#----------------------------------------------------------------------
# Load and prepare TNBC n235 cohort
#----------------------------------------------------------------------

tnbc.idkey <- loadRData(infile.6)

tnbc235.unadjusted <- as.data.frame(
  loadRData(infile.5)
)

# Convert assay IDs to final sample IDs
colnames(tnbc235.unadjusted) <-
  tnbc.idkey$External_ID_sample[
    match(
      colnames(tnbc235.unadjusted),
      tnbc.idkey$PD_ID
    )
  ]

tnbc235.unadjusted <- add_id_ref(
  tnbc235.unadjusted
)

# Combine TNBC n136 and TNBC n235
tnbc.unadjusted <- merge(
  tnbc136.unadjusted,
  tnbc235.unadjusted,
  by = "ID_REF"
)

rm(
  tnbc136.unadjusted,
  tnbc235.unadjusted,
  tnbc.idkey
)

#----------------------------------------------------------------------
# Load and prepare ER+HER2- cohort
#----------------------------------------------------------------------

erpher2n.unadjusted <- as.data.frame(
  loadRData(infile.8)
)

erpher2n.unadjusted <- clean_sample_colnames(
  erpher2n.unadjusted
)

erpher2n.unadjusted <- add_id_ref(
  erpher2n.unadjusted
)

#----------------------------------------------------------------------
# Load and prepare singlet/test methylation matrix
#----------------------------------------------------------------------

singlet.unadjusted <- as.data.frame(
  loadRData(infile.2)
)
singlet.unadjusted[1:3,1:3]
# This assumes the RData object has:
# rows    = CpGs
# columns = samples
singlet.unadjusted <- clean_sample_colnames(
  singlet.unadjusted
)

singlet.unadjusted <- add_id_ref(
  singlet.unadjusted
)

#----------------------------------------------------------------------
# Select required samples from each cohort
#----------------------------------------------------------------------

# Start with samples available in MO
mo.toadd <- select_new_samples(
  df = mo.unadjusted,
  required.ids = all.ids,
  existing.ids = character(0)
)

selected.ids <- setdiff(
  colnames(mo.toadd),
  "ID_REF"
)

# Add required samples not already obtained from MO
tnbc.toadd <- select_new_samples(
  df = tnbc.unadjusted,
  required.ids = all.ids,
  existing.ids = selected.ids
)

selected.ids <- c(
  selected.ids,
  setdiff(colnames(tnbc.toadd), "ID_REF")
)

# Add required samples not already obtained from MO or TNBC
erpher2n.toadd <- select_new_samples(
  df = erpher2n.unadjusted,
  required.ids = all.ids,
  existing.ids = selected.ids
)

selected.ids <- c(
  selected.ids,
  setdiff(colnames(erpher2n.toadd), "ID_REF")
)

# Add remaining samples from the singlet matrix
singlet.toadd <- select_new_samples(
  df = singlet.unadjusted,
  required.ids = all.ids,
  existing.ids = selected.ids
)

selected.ids <- c(
  selected.ids,
  setdiff(colnames(singlet.toadd), "ID_REF")
)

rm(
  mo.unadjusted,
  tnbc.unadjusted,
  erpher2n.unadjusted,
  singlet.unadjusted
)

cat("\nSamples obtained from each source:\n")
cat("MO:", ncol(mo.toadd) - 1, "\n")
cat("TNBC:", ncol(tnbc.toadd) - 1, "\n")
cat("ER+HER2-:", ncol(erpher2n.toadd) - 1, "\n")
cat("Singlet:", ncol(singlet.toadd) - 1, "\n")

#----------------------------------------------------------------------
# Confirm that all required samples were found
#----------------------------------------------------------------------

missing.ids <- setdiff(
  all.ids,
  selected.ids
)

if (length(missing.ids) > 0) {
  
  cat("\nMissing sample IDs:\n")
  print(missing.ids)
  
  train.ids <- setdiff(
    train.ids,
    missing.ids
  )
  
  test.ids <- setdiff(
    test.ids,
    missing.ids
  )
  
  cat("\nUpdated sample counts:\n")
  cat("Training samples:", length(train.ids), "\n")
  cat("Test samples:", length(test.ids), "\n")
  
  fwrite(
    data.table(train.ids),
    file = infile.0,
    col.names = FALSE
  )
  
  fwrite(
    data.table(test.ids),
    file = infile.1,
    col.names = FALSE
  )
}

#----------------------------------------------------------------------
# Summarize newly generated versus published cases
#----------------------------------------------------------------------

# Sample IDs contributed by each source after removing ID_REF
source.ids <- list(
  MO = setdiff(colnames(mo.toadd), "ID_REF"),
  TNBC = setdiff(colnames(tnbc.toadd), "ID_REF"),
  `ER+HER2-` = setdiff(colnames(erpher2n.toadd), "ID_REF"),
  Singlet = setdiff(colnames(singlet.toadd), "ID_REF")
)

# Create one source label per selected sample
sample.source <- data.frame(
  Sample = unlist(source.ids, use.names = FALSE),
  Source = rep(names(source.ids), lengths(source.ids)),
  stringsAsFactors = FALSE
)

# MO + singlet cases are newly generated; all other cases originate from published studies
sample.source$Case_origin <- ifelse(
  sample.source$Source %in% c("MO", "Singlet"),
  "New cases (MO cohort)",
  "Published studies"
)

# Add final train/test assignment
sample.source$Set <- ifelse(
  sample.source$Sample %in% train.ids,
  "Train",
  ifelse(
    sample.source$Sample %in% test.ids,
    "Test",
    NA_character_
  )
)

# Keep only samples included in the final train/test definitions
sample.source <- sample.source[
  !is.na(sample.source$Set),
  ,
  drop = FALSE
]

# Ensure consistent display order
sample.source$Case_origin <- factor(
  sample.source$Case_origin,
  levels = c("Published studies", "New cases (MO cohort)")
)

sample.source$Set <- factor(
  sample.source$Set,
  levels = c("Train", "Test")
)

cat("\n")
cat(paste(rep("=", 70), collapse = ""), "\n")
cat("CASE ORIGIN SUMMARY\n")
cat(paste(rep("=", 70), collapse = ""), "\n")

# Overall numbers, regardless of train/test allocation
overall.origin <- table(sample.source$Case_origin)

cat("\nOverall cohort:\n")
cat(
  "Published-study cases:",
  as.integer(overall.origin["Published studies"]),
  "\n"
)
cat(
  "New cases from MO cohort:",
  as.integer(overall.origin["New cases (MO cohort)"]),
  "\n"
)
cat(
  "Total cases:",
  nrow(sample.source),
  "\n"
)

# Train/test allocation
origin.by.set <- table(
  Origin = sample.source$Case_origin,
  Set = sample.source$Set
)

cat("\nCases by origin and train/test allocation:\n")
print(addmargins(origin.by.set))

# More detailed breakdown by original data source
source.by.set <- table(
  Source = sample.source$Source,
  Set = sample.source$Set
)

cat("\nDetailed source breakdown by train/test allocation:\n")
print(addmargins(source.by.set))

#----------------------------------------------------------------------
# Find CpGs shared by all source matrices
#----------------------------------------------------------------------

methylation.parts <- list(
  mo.toadd,
  tnbc.toadd,
  erpher2n.toadd,
  singlet.toadd
)

# Remove source matrices that contributed no samples
methylation.parts <- methylation.parts[
  sapply(methylation.parts, ncol) > 1
]

shared.cpgs <- Reduce(
  intersect,
  lapply(
    methylation.parts,
    function(x) x$ID_REF
  )
)

cat("\nShared CpGs:", length(shared.cpgs), "\n")

#----------------------------------------------------------------------
# Restrict all matrices to the shared CpGs
#----------------------------------------------------------------------

methylation.parts <- lapply(
  methylation.parts,
  subset_and_order,
  cpg.ids = shared.cpgs
)

# Confirm identical CpG order
stopifnot(
  all(
    sapply(
      methylation.parts,
      function(x) identical(
        x$ID_REF,
        methylation.parts[[1]]$ID_REF
      )
    )
  )
)

#----------------------------------------------------------------------
# Combine all methylation cohorts
#----------------------------------------------------------------------

methylation.all <- methylation.parts[[1]]

if (length(methylation.parts) > 1) {
  
  for (i in 2:length(methylation.parts)) {
    
    methylation.all <- cbind(
      methylation.all,
      methylation.parts[[i]][
        ,
        setdiff(names(methylation.parts[[i]]), "ID_REF"),
        drop = FALSE
      ]
    )
  }
}

rm(methylation.parts)

#----------------------------------------------------------------------
# Create train and test methylation matrices
#----------------------------------------------------------------------
dim(methylation.all)

train.methylation <- methylation.all[
  ,
  c("ID_REF", train.ids),
  drop = FALSE
]

test.methylation <- methylation.all[
  ,
  c("ID_REF", test.ids),
  drop = FALSE
]

cat(
  "\nTraining methylation matrix:",
  nrow(train.methylation),
  "CpGs x",
  ncol(train.methylation) - 1,
  "samples\n"
)

cat(
  "Test methylation matrix:",
  nrow(test.methylation),
  "CpGs x",
  ncol(test.methylation) - 1,
  "samples\n"
)

cat(
  "Missing values in training matrix:",
  sum(is.na(train.methylation)),
  "\n"
)

cat(
  "Missing values in test matrix:",
  sum(is.na(test.methylation)),
  "\n"
)

#----------------------------------------------------------------------
# Save output files
#----------------------------------------------------------------------

setDT(train.methylation)

setcolorder(
  train.methylation,
  c(
    "ID_REF",
    sort(setdiff(names(train.methylation), "ID_REF"))
  )
)

fwrite(
  train.methylation,
  file = outfile.1,
  na = "NA"
)


setDT(test.methylation)

setcolorder(
  test.methylation,
  c(
    "ID_REF",
    sort(setdiff(names(test.methylation), "ID_REF"))
  )
)

fwrite(
  test.methylation,
  file = outfile.2,
  na = "NA"
)

cat("\nFiles saved:\n")
cat(outfile.1, "\n")
cat(outfile.2, "\n")

################################################################################
################################################################################

if (LOGGING) {
  sink(type = "message")
  sink(type = "output")
  close(log_con)
}