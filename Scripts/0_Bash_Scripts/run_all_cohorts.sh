#!/usr/bin/env bash

set -euo pipefail

PROJECT_DIR="$HOME/PhD_Workspace/Project_PredictRecurrence_Methylation"
R_SCRIPT="./Scripts/3_Modelling/0_nestedCV.R"
cd "$PROJECT_DIR"

COHORTS=(
  "TNBC"
  "ERpHER2n"
  "All"
)

for cohort in "${COHORTS[@]}"; do
  echo "============================================================"
  echo "Starting cohort: $cohort"
  echo "Started at: $(date)"
  echo "============================================================"

  Rscript "$R_SCRIPT" "$cohort"

  echo "============================================================"
  echo "Finished cohort: $cohort"
  echo "Finished at: $(date)"
  echo "============================================================"
  echo
done

echo "All cohort analyses completed successfully."
