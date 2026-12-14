# TRIPOD checklist

Transparent Reporting of a multivariable prediction model for Individual Prognosis Or Diagnosis (Collins et al., 2015). This project covers both development and validation (TRIPOD type 3: development, then validation in separate data). "Report" means [`report/report.html`](report/report.html).

| Item | Topic | Where it is addressed |
|---|---|---|
| 1 | Title identifies development and validation, population and outcome | README title; report title |
| 2 | Abstract / summary | README "The question" and "The answer"; report summary |
| 3a | Background and rationale | Report section 1 |
| 3b | Objectives | README "The question"; report section 1 |
| 4a | Source of data and study design | README "Data"; `R/01_data_preparation.R` step 1 |
| 4b | Dates of recruitment and follow-up | README "Data" (1974 to 1984); Table 1 (follow-up) |
| 5a | Setting | README "Data" (Mayo Clinic, trial and non-trial patients) |
| 5b | Eligibility criteria | README "Data"; `?survival::pbc` |
| 5c | Treatments received | README "Data" (D-penicillamine trial); discussed under limitations |
| 6a | Outcome definition and timing | `R/01_data_preparation.R` step 2 (death; transplant censored; 5-year horizon) |
| 6b | Blinding of outcome assessment | Not applicable: all-cause death is objective |
| 7a | Predictors and how they were measured | `R/01_data_preparation.R` step 4; report section 2 |
| 7b | Blinding of predictor assessment | Predictors measured at enrolment, before the outcome |
| 8 | Sample size | `R/02_sample_size.R`; `output/tables/table2_sample_size.csv` |
| 9 | Missing data | `R/05_external_validation.R` step 1 (multiple imputation, m = 20); complete-case sensitivity |
| 10a | Handling of predictors | `R/03_model_development.R` step 1 (splines, log transforms) |
| 10b | Model type, building and internal validation | `R/03_model_development.R`; `R/04_internal_validation.R` |
| 10c | Validation: how predictions were calculated | `R/05_external_validation.R` step 2 (frozen model) |
| 10d | Performance measures | C-statistic, calibration slope, observed/expected, calibration plot, net benefit |
| 10e | Model updating | Uniform shrinkage (`R/04_internal_validation.R` step 2); no updating in validation |
| 11 | Risk groups | Quarters of predicted risk, for display only (Figure 3) |
| 12 | Development versus validation differences | Table 1; README "Data" |
| 13a | Flow of participants and events | Table 1; README "Data" |
| 13b | Characteristics of participants | `output/tables/table1_cohorts.csv` |
| 13c | Comparison of development and validation data | Table 1 side by side |
| 14a | Number of participants and events in each analysis | Tables 1, 5 and 7 |
| 14b | Unadjusted associations | Not reported: predictors were pre-specified, not screened |
| 15a | Full model with all coefficients and baseline survival | `output/tables/table6_coefficients.csv`; `output/final_model.rds` |
| 15b | How to use the model | `predict_final()` in `R/05_external_validation.R` |
| 16 | Model performance with confidence intervals | `output/tables/table5_internal_validation.csv`, `table7_external_validation.csv` |
| 17 | Model updating results | Shrinkage factor 0.912 (Table 5) |
| 18 | Limitations | README "Limitations"; report section 4 |
| 19a | Interpretation of validation results | README "The answer"; report section 4 |
| 19b | Overall interpretation | Report section 4 |
| 20 | Potential clinical use | Decision curve (Figure 4); report section 4 |
| 21 | Supplementary information | All code, tables and figures in this repository |
| 22 | Funding | None |

Reference: Collins, G.S., Reitsma, J.B., Altman, D.G. and Moons, K.G.M. (2015) 'Transparent reporting of a multivariable prediction model for individual prognosis or diagnosis (TRIPOD): the TRIPOD statement', *BMJ*, 350, g7594.
