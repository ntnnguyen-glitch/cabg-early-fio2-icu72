# Early FiO2 after coronary artery bypass grafting and ongoing intensive care at 72 hours

R code for a retrospective landmark cohort study of adults admitted to the ICU after coronary artery bypass grafting. The exposure is the charted FiO2 in hours 3 to 6 after ICU arrival, conditional on the FiO2 in hours 0 to 2. Time zero is the first charted heart rate of the CVICU stay in MIMIC-IV and unit admission in eICU-CRD. The primary outcome is still being in the index ICU at 72 hours or in-hospital death by 72 hours. MIMIC-IV v3.1 and eICU-CRD v2.0 are analysed separately with the same code.

This repository contains code only. No patient-level data are included or produced inside it.

## Data access
Both databases require credentialed access through PhysioNet:
- MIMIC-IV v3.1: https://physionet.org/content/mimiciv/3.1/
- eICU-CRD v2.0: https://physionet.org/content/eicu-crd/2.0/

## Requirements
R 4.4 or later with DBI, duckdb, sandwich, mice, pROC, survival, ggplot2, patchwork, ragg, flextable and officer. The extraction reads the compressed csv files with DuckDB and needs about 12 GB of memory.

## Running
```sh
Rscript run_all.R /path/to/mimic-iv-3.1 /path/to/eicu-crd-2.0 /path/to/private_dir output
```
`private_dir` must be outside the repository. It receives one Parquet file per database with one row per CABG ICU stay. If both files exist, extraction is skipped.

| Script | Purpose |
|---|---|
| `R/00_functions.R` | Logistic fits with cluster-robust variance, pooling over imputed data sets (Rubin's rules), standardized risks, spline basis |
| `R/01_extract.R` | Cohort, time zero, hourly vital signs and FiO2, PEEP, arterial PaO2, creatinine, haemoglobin, lactate, vasoactive infusions, ventilation at hour 3, endotracheal tube in hours 3 to 6, body mass index, COPD and diabetes |
| `R/02_analysis.R` | Multiple imputation; primary, FiO2 band, secondary, competing-risk, complete-case, sensitivity, discrimination, subgroup and selection analyses |
| `R/03_tables.R` | Tables 1 and 2 and Supplementary Tables S2 to S6 |
| `R/04_figures.R` | Figures 1 to 3 and Supplementary Figure S1 |

`02_analysis.R` exits with status 3 after writing the primary estimates and the flow counts if the primary criterion is not met in both databases. See [analysis_plan.md](analysis_plan.md) for definitions and for the analyses added after the main analysis.

## Licence
MIT. See [LICENSE](LICENSE).
