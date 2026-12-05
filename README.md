# Methylation-Based Recurrence Risk Stratification in Early-Stage Breast Cancer

**Lund University & Institut Curie, 2025 – 2026**

Code for developing and evaluating prognostic models that use DNA methylation data to predict recurrence risk in early-stage breast cancer, with a focus on clinical applicability and external validation.

## Study overview

- **Endpoint:** recurrence-free interval (RFI), modelled with Fine-Gray subdistribution hazards (death without recurrence as competing event)
- **Subgroups:** TNBC, ER+/HER2−, and overall cohort
- **Predictor sets:** clinical-only, methylation-only (MeRS), and combined
- **Validation:** nested cross-validation, followed by an independent test set
- **Metrics:** C-index, time-dependent AUC, scaled Brier/IBS, calibration, benchmarked against a null (Aalen-Johansen) model

## Repository structure

```
.
├── Scripts/
│   ├── 0_Bash_Scripts/          # Run pipeline across cohorts
│   ├── 1_Data_preprocessing/    # Methylation and clinical data preparation
│   ├── 2_Cohort_description/    # Event distribution, Table 1, follow-up
│   ├── 3_Modelling/             # Nested CV, final models, test-set validation
│   └── 4_CpG_annotation/        # CpG enrichment and genomic position
├── Src/                         # Shared function libraries
├── renv.lock                    # Pinned R package versions
└── LICENSE
```

Scripts are numbered in the order they should be run.

| Folder | Content |
|---|---|
| `1_Data_preprocessing` | Merge methylation cohorts (shared CpGs), harmonise clinical data |
| `2_Cohort_description` | Event distribution, baseline tables, follow-up comparison |
| `3_Modelling` | Nested CV, final model fitting, test-set predictions, plots, signature annotation, risk-group characterisation |
| `4_CpG_annotation` | missMethyl enrichment and CpG position analysis |

Shared helpers are in `Src/` (`common_utility_functions.R`, `modelling_functions.R`, `plotting_functions.R`).

## Getting started

```bash
git clone https://github.com/<your-username>/Project_PredictRecurrence_Methylation.git
cd Project_PredictRecurrence_Methylation
```

Open R in the project directory (`.Rprofile` activates `renv`), then restore the package environment:

```r
renv::restore()
```

Run the scripts in numerical order, or run all cohorts with:

```bash
bash Scripts/0_Bash_Scripts/run_all_cohorts.sh
```

## Data availability

Patient-level data are not included in this repository due to privacy and data-governance restrictions. *(Add access instructions / accession numbers.)*

## Reproducibility

- Package versions are pinned with `renv`.
- Scaling parameters and model coefficients are learned on the training data only and applied unchanged to the test set.

## License

See [`LICENSE`](LICENSE).

## Contact

Lennart Hohmann, Lund University
