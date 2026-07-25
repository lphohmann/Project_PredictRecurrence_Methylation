# DNA Methylation-Based Breast Cancer Recurrence Prediction

Code for developing and evaluating DNA methylation-based recurrence prediction
models in breast cancer subgroups.

## Project structure

- `Scripts/1_Data_preprocessing/`: clinical and methylation preprocessing
- `Scripts/2_Cohort_tables/`: cohort summary generation
- `Scripts/3_Modelling/`: nested cross-validation, final model fitting, and evaluation
- `Src/`: reusable modelling, plotting, and utility functions
- `Data/Set_definitions/Feature_sets/`: non-sensitive feature definitions

Patient-level data, sample identifiers, fitted models, and generated outputs are
not included in this repository.
