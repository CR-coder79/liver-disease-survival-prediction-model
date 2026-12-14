# Predicting 5-year mortality in primary biliary cholangitis: development and validation of a clinical prediction model in R

[![run-analysis](https://github.com/CR-coder79/liver-disease-survival-prediction-model/actions/workflows/run-analysis.yml/badge.svg)](https://github.com/CR-coder79/liver-disease-survival-prediction-model/actions/workflows/run-analysis.yml)
![R](https://img.shields.io/badge/R-%E2%89%A54.3-276DC3?logo=r&logoColor=white)
![Reporting](https://img.shields.io/badge/reporting-TRIPOD-2E5FAA)

## The question

Can routine blood tests and a clinical examination predict which patients with primary biliary cholangitis (PBC), a chronic liver disease, will die within 5 years, accurately enough to help decide who needs early referral for transplant assessment?

## The answer

**Yes.** A model using five pre-specified predictors (age, bilirubin, albumin, prothrombin time and oedema) separated high-risk from low-risk patients well and gave accurate absolute risks in a separate group of patients it had never seen:

| | Development cohort (312 trial patients) | Validation cohort (106 non-trial patients) |
|---|---|---|
| C-statistic | 0.845 apparent, **0.838** optimism-corrected | **0.785** (95% CI 0.709 to 0.860) |
| Calibration slope | **0.912** optimism-corrected | **1.01** (0.66 to 1.36) |
| Observed / expected 5-year risk | - | **1.01** (0.67 to 1.30) |

The honest headline is that the new model performed **about the same as the original 1989 Mayo risk score** (validation C-statistic 0.792), not better. Re-deriving a well-established score with modern methods confirmed that the Mayo score transfers well, and showed that flexible modelling of age and bilirubin added little. Both models gave more net benefit than treating everyone at risk thresholds above about 10%.

![Calibration plot](output/figures/fig2_calibration.png)

*Observed against predicted 5-year risk of death. The blue line is the optimism-corrected curve from the development cohort; the orange points are the four risk quarters of the validation cohort with 95% confidence intervals. Points on the dashed line are perfectly calibrated.*

## What I did to make sure the results are not over-optimistic

Most prediction models perform worse in new patients than in the data used to build them. Each step below is there to measure or reduce that problem.

1. **Sample size checked before modelling.** Using the criteria of Riley et al. (2020), the model needed 572 patients (229 deaths) to keep expected shrinkage above 0.9; only 312 (125 deaths, 15.6 per parameter) were available. Rather than ignore this, the expected overfitting (shrinkage about 0.83 under conservative assumptions) was used to plan step 5. [`R/02_sample_size.R`](R/02_sample_size.R)
2. **Predictors chosen in advance, not by the data.** The five predictors of the original Mayo model were fixed before any analysis. No stepwise selection was used, because it produces unstable models with biased coefficients.
3. **Continuous predictors kept continuous.** Age and log bilirubin were modelled with restricted cubic splines, so their effects could curve; nothing was cut into "high" and "low" groups. [`R/03_model_development.R`](R/03_model_development.R)
4. **Model assumptions tested.** Proportional hazards held overall (global p = 0.19); prothrombin time showed some evidence of a time-varying effect (p = 0.023), discussed under limitations.
5. **Bootstrap optimism correction and shrinkage.** The whole model was refitted in 500 bootstrap samples to estimate how optimistic the apparent performance was. All coefficients were then multiplied by the optimism-corrected calibration slope (0.912) and the baseline hazard was re-estimated. [`R/04_internal_validation.R`](R/04_internal_validation.R)
6. **Testing on separate patients.** The model was frozen and applied to the 106 eligible patients who did not join the trial, a group recruited differently from the development cohort. [`R/05_external_validation.R`](R/05_external_validation.R)
7. **Missing data handled with multiple imputation.** Two validation patients lacked prothrombin time; they were imputed 20 times with chained equations (including the outcome and the cumulative hazard), and results were pooled with Rubin's rules. A complete-case analysis gave almost identical results (C = 0.777).
8. **Calibration, not just discrimination.** Calibration slope, observed/expected ratio and a calibration plot were all reported, because a model can rank patients well and still give wrong absolute risks.
9. **Clinical usefulness.** Decision curve analysis compared the net benefit of using the model with treating everyone or no one. [`R/06_decision_curve.R`](R/06_decision_curve.R)
10. **A fair benchmark.** The published Mayo risk score was evaluated on the same patients, so the new model had to earn its place.
11. **Reported against TRIPOD.** Every item of the TRIPOD checklist is mapped to where it is addressed in [`TRIPOD_checklist.md`](TRIPOD_checklist.md).

## Data

The Mayo Clinic PBC data set (Fleming and Harrington, 1991), available in the R `survival` package as `pbc`. It contains 418 patients seen at the Mayo Clinic between 1974 and 1984: 312 took part in a randomised trial of D-penicillamine and 106 were eligible but did not take part. The outcome was death from any cause; liver transplantation was treated as censoring, with a sensitivity analysis treating it as an event (C = 0.760). No data files are stored in this repository because the data load directly from the package.

| | Development | Validation |
|---|---|---|
| Patients (deaths) | 312 (125) | 106 (36) |
| Risk of death by 5 years | 28.9% | 32.2% |
| Median age, years | 49.8 | 53.0 |
| Female | 88% | 92% |
| Median bilirubin, mg/dL | 1.4 | 1.4 |

## Results in more detail

| Figure | What it shows |
|---|---|
| [`fig1_predictor_shapes.png`](output/figures/fig1_predictor_shapes.png) | The effect of age is close to linear; the effect of bilirubin rises steeply at low values and flattens at high values, which is why it was modelled on the log scale with a spline. |
| [`fig2_calibration.png`](output/figures/fig2_calibration.png) | Predicted and observed risks agree closely in both cohorts. |
| [`fig3_survival_by_risk_group.png`](output/figures/fig3_survival_by_risk_group.png) | In the validation cohort, 96% of the lowest-risk quarter survived 5 years, against 31% of the highest-risk quarter. |
| [`fig4_decision_curve.png`](output/figures/fig4_decision_curve.png) | Both the new model and the Mayo score beat "treat everyone" and "treat no one" across clinically sensible thresholds. |

All numerical results are in [`output/tables`](output/tables), and a full write-up is in [`report/report.html`](report/report.html) ([view it rendered](https://htmlpreview.github.io/?https://github.com/CR-coder79/liver-disease-survival-prediction-model/blob/main/report/report.html)).

## Limitations

- **The development cohort was smaller than recommended** for the number of parameters; shrinkage corrected for this, but a larger cohort would give more stable coefficients.
- **The validation cohort is small** (106 patients, 36 deaths), so the C-statistic and calibration slope have wide confidence intervals. External validation guidance suggests at least 100 events (Collins et al., 2016).
- **The validation is "temporal and participation" external validation, not geographic:** both cohorts came from the same clinic and era. Performance in modern patients treated with ursodeoxycholic acid is unknown, and the data date from 1974 to 1984.
- **Transplant was treated as censoring,** which assumes transplanted patients had the same risk as those who were not. A competing-risks model would be a natural extension.
- **Prothrombin time showed a possible time-varying effect,** so 5-year predictions may slightly misstate its contribution.
- **No patient in the validation cohort had oedema despite diuretics,** so that category was not tested there.

## How to reproduce

```r
# 1. Install the packages (once)
install.packages(c("survival", "rms", "mice", "ggplot2", "patchwork", "scales", "polspline", "testthat"))

# 2. From the project folder, run the whole analysis (about 2 minutes)
source("run_all.R")

# 3. Run the unit tests
testthat::test_dir("tests/testthat")
```

The exact package versions used are recorded in [`output/session_info.txt`](output/session_info.txt). The analysis is re-run automatically by GitHub Actions on every push (see the badge at the top).

## Project structure

```
liver-disease-survival-prediction-model/
├── README.md                   <- this file
├── TRIPOD_checklist.md         <- where each TRIPOD item is addressed
├── run_all.R                   <- runs every step in order
├── install_packages.R          <- installs the packages needed
├── R/
│   ├── 00_functions.R          <- sample size, risk, net benefit helpers
│   ├── 01_data_preparation.R   <- cohorts, outcome, Table 1
│   ├── 02_sample_size.R        <- Riley et al. (2020) criteria
│   ├── 03_model_development.R  <- Cox model with splines, assumptions
│   ├── 04_internal_validation.R<- bootstrap optimism correction, shrinkage
│   ├── 05_external_validation.R<- validation cohort, imputation, Mayo benchmark
│   └── 06_decision_curve.R     <- net benefit
├── tests/testthat/             <- unit tests for the helper functions
├── output/
│   ├── tables/                 <- every result as CSV
│   └── figures/                <- every figure as PNG
├── report/                     <- R Markdown report and rendered HTML
└── .github/workflows/          <- automatic re-run of the analysis
```

## References

- Collins, G.S., Ogundimu, E.O. and Altman, D.G. (2016) 'Sample size considerations for the external validation of a multivariable prognostic model: a resampling study', *Statistics in Medicine*, 35(2), pp. 214-226.
- Collins, G.S., Reitsma, J.B., Altman, D.G. and Moons, K.G.M. (2015) 'Transparent reporting of a multivariable prediction model for individual prognosis or diagnosis (TRIPOD): the TRIPOD statement', *BMJ*, 350, g7594.
- Dickson, E.R., Grambsch, P.M., Fleming, T.R., Fisher, L.D. and Langworthy, A. (1989) 'Prognosis in primary biliary cirrhosis: model for decision making', *Hepatology*, 10(1), pp. 1-7.
- Fleming, T.R. and Harrington, D.P. (1991) *Counting Processes and Survival Analysis*. New York: Wiley.
- Harrell, F.E., Lee, K.L. and Mark, D.B. (1996) 'Multivariable prognostic models: issues in developing models, evaluating assumptions and adequacy, and measuring and reducing errors', *Statistics in Medicine*, 15(4), pp. 361-387.
- Riley, R.D., Ensor, J., Snell, K.I.E. et al. (2020) 'Calculating the sample size required for developing a clinical prediction model', *BMJ*, 368, m441.
- Royston, P., Altman, D.G. and Sauerbrei, W. (2006) 'Dichotomizing continuous predictors in multiple regression: a bad idea', *Statistics in Medicine*, 25(1), pp. 127-141.
- Steyerberg, E.W. (2019) *Clinical Prediction Models: A Practical Approach to Development, Validation, and Updating*. 2nd edn. Cham: Springer.
- Vickers, A.J. and Elkin, E.B. (2006) 'Decision curve analysis: a novel method for evaluating prediction models', *Medical Decision Making*, 26(6), pp. 565-574.
- Vickers, A.J., Cronin, A.M., Elkin, E.B. and Gonen, M. (2008) 'Extensions to decision curve analysis, a novel method for evaluating diagnostic tests, prediction models and molecular markers', *BMC Medical Informatics and Decision Making*, 8, 53.
- White, I.R. and Royston, P. (2009) 'Imputing missing covariate values for the Cox model', *Statistics in Medicine*, 28(15), pp. 1982-1998.

---
*Author: Charley Rigg, MSc Health Data Science, University of Liverpool. [GitHub](https://github.com/CR-coder79) · [LinkedIn](https://www.linkedin.com/in/charley-rigg-b64152318)*
