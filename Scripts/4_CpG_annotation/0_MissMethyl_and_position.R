#!/usr/bin/env Rscript
################################################################################
# CpG Annotation: GO/KEGG enrichment (missMethyl) + genomic feature-class plot
# Final ER+HER2- model CpGs
# Author: Lennart Hohmann
################################################################################
# LIBRARIES
################################################################################
rm(list=ls())
setwd("~/PhD_Workspace/Project_PredictRecurrence_Methylation/")
source("./Src/common_utility_functions.R")


install_and_load("readr")
install_and_load("dplyr")
install_and_load("ggplot2")

suppressMessages({
  install_and_load("missMethyl")
  install_and_load("IlluminaHumanMethylationEPICanno.ilm10b4.hg19")
})

################################################################################
# INPUT / OUTPUT
################################################################################
COHORT_NAME <- "ERpHER2n"   # the final model only exists for this cohort
SCRIPT_NAME <- "0_MissMethyl_and_position"

TRAIN_CPGS      <- "./Data/Set_definitions/Feature_sets/cpg_ids_atac_overlap.txt"
INFILE_CPG_ANNO <- "./Data/Molecular/EPIC_probeAnnoObj.csv"   

FINAL_CPGS <- "./Output/ERpHER2n/2_FinalModel_Fitting/final_model_cpgs.RData"

current_output_dir <- file.path("./Output", COHORT_NAME, SCRIPT_NAME)
dir.create(current_output_dir, recursive = TRUE, showWarnings = FALSE)

outfile_go_plot    <- file.path(current_output_dir, "missMethyl_GO_enrichment.png")
outfile_kegg_plot  <- file.path(current_output_dir, "missMethyl_KEGG_enrichment.png")
outfile_posbarplot <- file.path(current_output_dir, "position_barplot.pdf")

################################################################################
# CPG SETS
################################################################################

# Selected CpGs: the final ER+HER2- deployed model (the 150)
sig_cpgs <- loadRData(FINAL_CPGS) 

# Background CpGs = the full ATAC-overlap candidate list every CoxNet model
# ever saw, i.e. the "tested universe" gometh's bias correction needs —
# no beta values or sample data required to get this, it's just the list
all_cpgs <- trimws(readLines(TRAIN_CPGS))
all_cpgs <- all_cpgs[all_cpgs != ""]

cat(sprintf("Selected CpGs (final model): %d\n", length(sig_cpgs)))
cat(sprintf("Background CpGs (all tested): %d\n", length(all_cpgs)))

################################################################################
# GO / KEGG ENRICHMENT (missMethyl, bias-corrected)
################################################################################

gst_go <- gometh(
  sig.cpg    = sig_cpgs,
  all.cpg    = all_cpgs,
  collection = "GO",
  array.type = "EPIC"
)

gst_kegg <- gometh(
  sig.cpg    = sig_cpgs,
  all.cpg    = all_cpgs,
  collection = "KEGG",
  array.type = "EPIC"
)

go_df   <- as.data.frame(gst_go)
kegg_df <- as.data.frame(gst_kegg)

cat("\nTop GO enrichment:\n")
print(head(go_df, 10))

cat("\nTop KEGG enrichment:\n")
print(head(kegg_df, 10))

plot_enrichment <- function(df, title, outfile, top_n = 10) {
  df <- as.data.frame(df)
  
  if ("TERM" %in% colnames(df)) {
    term_col <- "TERM"
  } else if ("Description" %in% colnames(df)) {
    term_col <- "Description"
  } else {
    stop("Cannot find a column with term names for plotting.")
  }
  
  top_df <- df %>%
    arrange(FDR) %>%
    head(top_n) %>%
    mutate(!!term_col := factor(.data[[term_col]], levels = rev(.data[[term_col]])))
  
  p <- ggplot(top_df, aes(x = !!sym(term_col), y = -log10(FDR))) +
    geom_col(fill = "steelblue") +
    coord_flip() +
    labs(title = title, x = "", y = "-log10(FDR)") +
    theme_minimal(base_size = 12) +
    theme(
      plot.title  = element_text(hjust = 0.5, face = "bold"),
      axis.text.y = element_text(size = 10)
    )
  
  ggsave(outfile, plot = p, width = 6, height = 4, dpi = 300)
}

plot_enrichment(go_df,   "GO Enrichment (missMethyl)",   outfile_go_plot)
plot_enrichment(kegg_df, "KEGG Enrichment (missMethyl)", outfile_kegg_plot)

cat("\nmissMethyl enrichment plots saved:\n")
cat("  GO:   ", outfile_go_plot, "\n")
cat("  KEGG: ", outfile_kegg_plot, "\n")

################################################################################
# GENOMIC FEATURE-CLASS POSITION PLOT 
################################################################################

cpg_anno <- read_csv(INFILE_CPG_ANNO, show_col_types = FALSE)
cpg_anno <- cpg_anno[cpg_anno$illuminaID %in% sig_cpgs, ]

counts_df <- as.data.frame(table(cpg_anno$featureClass))
colnames(counts_df) <- c("featureClass", "count")
counts_df <- counts_df[order(-counts_df$count), ]
counts_df$featureClass <- factor(counts_df$featureClass, levels = counts_df$featureClass)

p_pos <- ggplot(counts_df, aes(x = featureClass, y = count)) +
  geom_col(fill = "skyblue", color = "black") +
  labs(title = "CpG Annotation Feature Classes", x = "Feature Class", y = "Count") +
  theme_minimal(base_size = 12) +
  theme(
    plot.title  = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1)
  )

ggsave(outfile_posbarplot, plot = p_pos, width = 6, height = 4, dpi = 300)

cat(sprintf("Position bar plot saved to: %s\n", outfile_posbarplot))

################################################################################
# SAVE RESULTS OBJECT
################################################################################

cpg_annotation_results <- list(
  sig_cpgs            = sig_cpgs,
  go_results          = go_df,
  kegg_results        = kegg_df,
  featureClass_counts = counts_df
)

save(cpg_annotation_results,
     file = file.path(current_output_dir, "cpg_annotation_results.RData"))

cat("\nSaved cpg_annotation_results.RData\n")