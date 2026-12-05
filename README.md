# Methylation-Based Recurrence Risk Stratification in Early-Stage Breast Cancer

Code for developing and evaluating prognostic models that use DNA methylation data to predict recurrence risk in early-stage breast cancer.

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
├── renv.lock                    # Pinned R package versions (restore with renv::restore())
└── LICENSE
```

Scripts are numbered in the order they should be run.

## Data availability

Patient-level data are not included in this repository due to privacy and data-governance restrictions. *(Add access instructions / accession numbers.)*

## License

See [`LICENSE`](LICENSE).
