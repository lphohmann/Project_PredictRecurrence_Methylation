#!/usr/bin/env Rscript
################################################################################
# CpG Union Summary — Variance-filtered / MRS-selected, across all cohorts
# Plus final deployed model CpGs (ER+HER2- only)
################################################################################

rm(list=ls())
setwd("~/PhD_Workspace/Project_PredictRecurrence_Methylation/")

COHORTS <- c("TNBC", "ERpHER2n", "All")

################################################################################
# PER-COHORT UNIONS
################################################################################

filtered_union_per_cohort <- list()
selected_union_per_cohort <- list()

for (cohort in COHORTS) {
  
  cat(sprintf("\n========== %s ==========\n", cohort))
  
  cohort_dir <- file.path("./Output", cohort, "0_nestedCV")
  
  # Nested CV results (outer_fold_results with penalized_fg$input_cpgs)
  load(file.path(cohort_dir, "outer_fold_results.RData"))     # -> nCV_results
  outer_fold_results <- nCV_results$outer_fold_results
  
  # Post-variance-filter CpGs per fold
  load(file.path(cohort_dir, "filtered_cpgs_per_fold.RData")) # -> filtered_cpgs_per_fold
  
  # Union: variance-filtered CpGs (per fold, before CoxNet)
  cpgs_filtered_union <- unique(unlist(filtered_cpgs_per_fold))
  filtered_union_per_cohort[[cohort]] <- cpgs_filtered_union
  
  cat(sprintf("Union of variance-filtered CpGs across %d folds: %d\n",
              length(filtered_cpgs_per_fold), length(cpgs_filtered_union)))
  
  # Union: CpGs selected into penalized Fine-Gray / MRS step (per fold)
  cpgs_selected_per_fold <- lapply(outer_fold_results, function(f) f$penalized_fg$input_cpgs)
  cpgs_selected_union <- unique(unlist(cpgs_selected_per_fold))
  selected_union_per_cohort[[cohort]] <- cpgs_selected_union
  
  cat(sprintf("Union of MRS-selected CpGs across %d folds: %d\n",
              length(cpgs_selected_per_fold), length(cpgs_selected_union)))
}

################################################################################
# UNION ACROSS ALL COHORTS
################################################################################

cat(sprintf("\n========== ACROSS ALL COHORTS ==========\n"))

cpgs_filtered_union_allcohorts <- unique(unlist(filtered_union_per_cohort))
cpgs_selected_union_allcohorts <- unique(unlist(selected_union_per_cohort))

cat(sprintf("Union of variance-filtered CpGs across all cohorts: %d\n",
            length(cpgs_filtered_union_allcohorts)))
cat(sprintf("Union of MRS-selected CpGs across all cohorts: %d\n",
            length(cpgs_selected_union_allcohorts)))

################################################################################
# FINAL DEPLOYED MODEL (ER+HER2- ONLY)
################################################################################

cat(sprintf("\n========== FINAL MODEL (ER+HER2-) ==========\n"))

# Post-variance-filter CpGs used when training the final model
load("./Output/ERpHER2n/2_FinalModel_Fitting/filtered_cpgs_finalmodel.RData")  # -> filtered_cpgs_finalmodel

cat(sprintf("Post-variance-filter CpGs, final model training: %d\n",
            length(filtered_cpgs_finalmodel)))

# Deployed model CpGs (the ones actually in the MRS)
load("./Output/ERpHER2n/2_FinalModel_Fitting/deployment_object.RData")        # -> deployment_object

cpgs_final_model <- deployment_object$mrs_params$required_cpgs

cat(sprintf("CpGs in final deployed ER+HER2- model: %d\n", length(cpgs_final_model)))

################################################################################
# UNION ACROSS ALL COHORTS + FINAL MODEL (= set to publish)
################################################################################

cpgs_filtered_union_allcohorts <- unique(c(cpgs_filtered_union_allcohorts,
                                           filtered_cpgs_finalmodel))
cpgs_selected_union_allcohorts <- unique(c(cpgs_selected_union_allcohorts,
                                           cpgs_final_model))

cat(sprintf("\nUnion of variance-filtered CpGs (all cohorts + final model): %d\n",
            length(cpgs_filtered_union_allcohorts)))
cat(sprintf("Union of MRS-selected CpGs (all cohorts + final model): %d\n",
            length(cpgs_selected_union_allcohorts)))

################################################################################
# SAVE
################################################################################

save(filtered_union_per_cohort, selected_union_per_cohort,
     cpgs_filtered_union_allcohorts, cpgs_selected_union_allcohorts,
     filtered_cpgs_finalmodel, cpgs_final_model,
     file = "./Output/cpg_unions_summary.RData")

# Quick standalone object for the final ER+HER2- model CpGs
save(cpgs_final_model, file = "./Output/ERpHER2n/2_FinalModel_Fitting/final_model_cpgs.RData")

################################################################################
# SAVE EVERYTHING
################################################################################

save(filtered_union_per_cohort, selected_union_per_cohort,
     cpgs_filtered_union_allcohorts, cpgs_selected_union_allcohorts,
     cpgs_final_model,
     file = "./Output/cpg_unions_summary.RData")