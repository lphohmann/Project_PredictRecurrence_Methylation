#!/usr/bin/env Rscript
################################################################################
# Test-set characteristics by MeRS and Clinical risk groups (5y / 8y)
# Four OVERLAPPING groups: MeRS High, MeRS Low, Clinical High, Clinical Low.
# Base R plots, all in one multipage PDF (4 plots per page).
################################################################################
rm(list = ls())
setwd("~/PhD_Workspace/Project_PredictRecurrence_Methylation/")
source("./Src/common_utility_functions.R")

install_and_load("readr")

args <- commandArgs(trailingOnly = TRUE)
COHORT_NAME <- if (length(args) >= 1) args[1] else "ERpHER2n"
HORIZONS <- if (COHORT_NAME == "TNBC") 5 else c(5, 8)
SCRIPT_NAME <- "9_Testset_RiskGroup_Characteristics"
INFILE_PREDICTIONS <- file.path("./Output", COHORT_NAME,
                                "4_FinalModel_Testset_Predictions", "testset_predictions.RData")
INFILE_CLINICAL <- "./Data/Clinical/test_clinical.csv"
COHORT_TEST_IDS <- c(
  TNBC = "./Data/Set_definitions/Sample_sets/Test_subcohorts/TNBC_test_ids.csv",
  ERpHER2n = "./Data/Set_definitions/Sample_sets/Test_subcohorts/ERpHER2n_test_ids.csv",
  All = "./Data/Set_definitions/Sample_sets/Test_subcohorts/All_test_ids.csv"
)
current_output_dir <- file.path("./Output", COHORT_NAME, SCRIPT_NAME)
dir.create(current_output_dir, recursive = TRUE, showWarnings = FALSE)

################################################################################
# 1. Load and align annotations
################################################################################
load(INFILE_PREDICTIONS)  # fgr_data; rownames = Sample IDs

test_ids <- readr::read_csv(COHORT_TEST_IDS[[COHORT_NAME]],
                            col_names = FALSE, show_col_types = FALSE)[[1]]
clinical_full <- load_clinical_data(test_ids, INFILE_CLINICAL)
idx <- match(rownames(fgr_data), clinical_full$Sample)
if (anyNA(idx)) stop("Some fgr_data samples could not be matched to clinical_full$Sample")
annotation <- clinical_full[idx, , drop = FALSE]
stopifnot(identical(as.character(annotation$Sample), rownames(fgr_data)))

for (t in HORIZONS) {
  cols <- paste0("group_", c("mrs", "clin"), "_", t, "y")
  annotation[cols] <- fgr_data[, cols, drop = FALSE]
}

continuous_vars <- c("Age", "Size.mm", "ROR_score")
categorical_vars <- c("LN", "NHG", "ROR_groups", "NCN.PAM50")
labels <- c(Age = "Age (years)", "Size.mm" = "Tumor size (mm)",
            ROR_score = "ROR score", LN = "Lymph node status",
            NHG = "Histological grade", ROR_groups = "ROR risk group",
            "NCN.PAM50" = "PAM50 subtype")
group_levels <- c("MeRS High", "MeRS Low", "Clinical High", "Clinical Low")
group_names <- c("MeRS\nHigh", "MeRS\nLow", "Clinical\nHigh", "Clinical\nLow")
group_cols <- c("#D8D8D8", "#F0F0F0", "#AFAFAF", "#D0D0D0")

################################################################################
# 2. Small base R plotting utilities
################################################################################
make_group_data <- function(data, horizon) {
  mrs <- data
  clin <- data
  mrs$RiskGroup <- c("High risk" = "MeRS High", "Low risk" = "MeRS Low")[
    data[[paste0("group_mrs_", horizon, "y")]]]
  clin$RiskGroup <- c("High risk" = "Clinical High", "Low risk" = "Clinical Low")[
    data[[paste0("group_clin_", horizon, "y")]]]
  out <- rbind(mrs, clin)
  out$RiskGroup <- factor(out$RiskGroup, levels = group_levels)
  out
}

# PAM50 colours (matched case-insensitively, so LumA / luma / LUMA all work).
# Anything not listed (e.g. "Normal", "Unknown") falls back to grey.
pam50_cols <- c(luma = "darkblue", lumb = "lightblue", her2 = "purple",
                basal = "red", normal="green", unknown = "grey60")

get_category_cols <- function(variable, categories) {
  if (variable == "NCN.PAM50") {
    cols <- pam50_cols[tolower(categories)]
    cols[is.na(cols)] <- "grey60"
    unname(cols)
  } else {
    gray.colors(length(categories), start = 0.25, end = 0.88)
  }
}

# Boxplots with nonmissing sample counts on the top axis.
plot_continuous <- function(data, variable, horizon) {
  x <- split(data[[variable]], data$RiskGroup, drop = FALSE)
  x <- lapply(x, function(v) v[!is.na(v)])
  bp <- boxplot(x, col = group_cols, names = group_names,
                ylab = labels[[variable]], las = 1, outline = TRUE)
  title(main = paste0(labels[[variable]], " | ", horizon, "y"), line = 2.3)
  axis(3, at = seq_along(bp$n), labels = bp$n, tick = FALSE, line = -0.5)
  #mtext("n", side = 3, at = 0.55, line = -0.5, cex = 0.7)
}

# Stacked 100% bars; top axis shows group n with nonmissing values.
plot_categorical <- function(data, variable, horizon) {
  present <- !is.na(data[[variable]]) & !is.na(data$RiskGroup)
  categories <- sort(unique(as.character(data[[variable]][present])))
  counts <- table(factor(as.character(data[[variable]][present]), levels = categories),
                  factor(data$RiskGroup[present], levels = group_levels))
  n <- colSums(counts)
  percentages <- sweep(counts, 2, ifelse(n == 0, 1, n), "/") * 100
  cols <- get_category_cols(variable, categories)
  bp <- barplot(percentages, col = cols, border = "white", ylim = c(0, 100),
                names.arg = group_names, ylab = "Percent of group", las = 1)
  title(main = paste0(labels[[variable]], " | ", horizon, "y"), line = 2.3)
  axis(3, at = bp, labels = n, tick = FALSE, line = -0.5)
  #mtext("n", side = 3, at = min(bp) - 0.6, line = -0.5, cex = 0.7)
  # Legend just outside the right edge of the plot region
  usr <- par("usr")
  legend(x = usr[2] + 0.03 * (usr[2] - usr[1]), y = usr[4],
         legend = categories, fill = cols, border = NA, bty = "n",
         cex = 0.8, xpd = TRUE, title = labels[[variable]], title.adj = 0)
}

################################################################################
# 3. One PDF, two pages per horizon (3 continuous + 4 categorical plots)
################################################################################
plot_file <- file.path(current_output_dir, "testset_riskgroup_characteristics.pdf")
pdf(plot_file, width = 13, height = 9, onefile = TRUE)
summary_rows <- list()

for (t in HORIZONS) {
  data_t <- make_group_data(annotation, t)
  cat("\n", t, "-year risk groups (overlapping):\n", sep = "")
  print(table(data_t$RiskGroup, useNA = "ifany"))
  
  write.csv(data_t, file.path(current_output_dir,
                              paste0("testset_characteristics_", t, "y.csv")),
            row.names = FALSE)
  
  # Page 1: three boxplots + LN status; Page 2: remaining categorical plots.
  par(mfrow = c(2, 2), mar = c(4, 4, 4, 7), oma = c(0, 0, 0, 0))
  for (v in continuous_vars) {
    plot_continuous(data_t, v, t)
    for (g in group_levels) {
      x <- data_t[[v]][!is.na(data_t$RiskGroup) & data_t$RiskGroup == g]
      x <- x[!is.na(x)]
      summary_rows[[length(summary_rows) + 1]] <- data.frame(
        horizon = t, variable = v, group = g, category = NA_character_,
        n = length(x),
        summary = if (length(x)) sprintf("%.1f [%.1f, %.1f]", median(x),
                                         quantile(x, 0.25), quantile(x, 0.75))
        else NA_character_)
    }
  }
  for (v in categorical_vars) {
    plot_categorical(data_t, v, t)
    for (g in group_levels) {
      x <- as.character(data_t[[v]][!is.na(data_t$RiskGroup) & data_t$RiskGroup == g])
      x <- x[!is.na(x)]
      for (category in names(table(x))) {
        k <- unname(table(x)[[category]])
        summary_rows[[length(summary_rows) + 1]] <- data.frame(
          horizon = t, variable = v, group = g, category = category, n = k,
          summary = sprintf("%d (%.1f%%)", k, 100 * k / length(x)))
      }
    }
  }
}

# --- Gene expression pages (same PDF, annotation untouched) ---
GENES <- c("ESR1","AR","PGR","FOXA1","FOXC1","CD274","ERBB2")
gex_env <- new.env()
load(path.expand("~/PhD_Workspace/Project_Basal/data/SCANB/2_transcriptomic/processed/All_LogScaled_gex.RData"),
     envir = gex_env)
gex <- gex_env[[ls(gex_env)[1]]]   # genes x samples

genes_found <- intersect(GENES, rownames(gex))
if (length(setdiff(GENES, genes_found)))
  warning("Genes not found: ", paste(setdiff(GENES, genes_found), collapse = ", "))

# Separate data frame: only Sample + risk group columns, plus the genes
expr_data <- annotation[, c("Sample", grep("^group_", colnames(annotation), value = TRUE))]
for (g in genes_found) {
  expr_data[[g]] <- as.numeric(unlist(gex[g, match(expr_data$Sample, colnames(gex))]))
  labels[g] <- paste0(g, " mRNA expression (log2)")
}

for (t in HORIZONS) {
  data_t <- make_group_data(expr_data, t)
  par(mfrow = c(2, 2), mar = c(4, 4, 4, 7), oma = c(0, 0, 0, 0))
  for (g in genes_found) plot_continuous(data_t, g, t)
}

# --- Metagene pages (same PDF, annotation untouched) ---
# Scores are computed here for ALL samples in the expression file (mean of the
# log-scaled gene values per module), using the module definitions from Project_Basal.
install_and_load("readxl")
metagene_def <- as.data.frame(read_excel(path.expand(
  "~/PhD_Workspace/Project_Basal/data/SCANB/2_transcriptomic/raw/metagene_definitions.XLSX")))
colnames(metagene_def) <- c("Module", "Gene", "Entrez_ID")

gex_m <- as.matrix(gex)         # genes x samples (loaded in the gene block above)
mg <- t(sapply(unique(metagene_def$Module), function(mod) {
  genes <- metagene_def$Gene[metagene_def$Module == mod]
  genes <- genes[genes %in% rownames(gex_m)]
  if (length(genes) == 0) return(rep(NA_real_, ncol(gex_m)))
  colMeans(gex_m[genes, , drop = FALSE], na.rm = TRUE)
}))
colnames(mg) <- colnames(gex_m) # metagenes x samples

METAGENES <- rownames(mg)       # <- all metagenes; or subset, e.g. c("Module_A", "Module_B")

cat("\nTest samples with expression data (metagenes):",
    sum(annotation$Sample %in% colnames(mg)), "of", nrow(annotation), "\n")

mg_found <- intersect(METAGENES, rownames(mg))
if (length(setdiff(METAGENES, mg_found)))
  warning("Metagenes not found: ", paste(setdiff(METAGENES, mg_found), collapse = ", "))

mg_data <- annotation[, c("Sample", grep("^group_", colnames(annotation), value = TRUE))]
for (m in mg_found) {
  mg_data[[m]] <- as.numeric(unlist(mg[m, match(mg_data$Sample, colnames(mg))]))
  labels[m] <- paste0(m, " metagene score")
}

for (t in HORIZONS) {
  data_t <- make_group_data(mg_data, t)
  par(mfrow = c(2, 2), mar = c(4, 4, 4, 7), oma = c(0, 0, 0, 0))
  for (m in mg_found) plot_continuous(data_t, m, t)
}
dev.off()

summary_table <- do.call(rbind, summary_rows)
write.csv(summary_table, file.path(current_output_dir, "group_characteristics_summary.csv"),
          row.names = FALSE)
cat("\nSaved: ", plot_file, "\n", sep = "")