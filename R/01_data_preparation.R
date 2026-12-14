# =============================================================================
# 01_data_preparation.R - Load the Mayo Clinic PBC data and set up the cohorts
# =============================================================================

library(survival)


# =============================================================================
# STEP 1 - Load the data
# =============================================================================
# What I did: Loaded the Mayo Clinic primary biliary cholangitis (PBC) data,
#   which comes with the survival package.
# Why: It is a real, openly available clinical data set with long follow-up,
#   and it contains two separate groups of patients, which allows the model to
#   be built on one group and tested on the other.

pbc_raw <- survival::pbc

# Issues I came across: none; the data set has 418 rows and 20 columns.
# How I checked the results: nrow() and the first rows were checked against
#   the package documentation (?pbc).
stopifnot(nrow(pbc_raw) == 418)


# =============================================================================
# STEP 2 - Define the outcome
# =============================================================================
# What I did: Made the outcome death from any cause, with time in years.
#   Patients who had a liver transplant were censored at the date of
#   transplant, and so were patients still alive at the end of follow-up.
# Why: Death is the outcome the original Mayo model was built to predict.
#   Treating transplant as censoring is the usual approach for this data set,
#   but it assumes transplanted patients would have had the same risk as
#   those who stayed under observation; this is discussed as a limitation and
#   tested in 05_external_validation.R.

pbc_data <- pbc_raw
pbc_data$time_years <- pbc_data$time / 365.25
attr(pbc_data$time_years, "units") <- "Year"
pbc_data$died <- as.integer(pbc_data$status == 2)
pbc_data$transplant <- as.integer(pbc_data$status == 1)


# =============================================================================
# STEP 3 - Split into development and validation cohorts
# =============================================================================
# What I did: Used the 312 patients who took part in the randomised trial of
#   D-penicillamine as the development cohort, and the 106 patients who were
#   eligible but did not take part as the validation cohort.
# Why: The two groups were recruited in different ways, so testing on the
#   non-trial patients checks whether the model works beyond the people it was
#   built on, which a random split of one group would not.

pbc_data$cohort <- ifelse(is.na(pbc_data$trt), "validation", "development")


# =============================================================================
# STEP 4 - Prepare the predictors
# =============================================================================
# What I did: Kept the five predictors chosen in advance (see README):
#   age, serum bilirubin, serum albumin, prothrombin time and oedema. Oedema
#   was coded as a factor with three levels.
# Why: These are the predictors of the original Mayo risk score (Dickson et
#   al., 1989), chosen from clinical knowledge before any modelling, which
#   avoids data-driven selection such as stepwise regression.

pbc_data$oedema <- factor(pbc_data$edema, levels = c(0, 0.5, 1),
                          labels = c("None", "Untreated or resolved", "Despite diuretics"))
predictors <- c("age", "bili", "albumin", "protime", "oedema")

development <- pbc_data[pbc_data$cohort == "development", ]
validation <- pbc_data[pbc_data$cohort == "validation", ]

# Issues I came across: no patient in the validation cohort had oedema despite
#   diuretics, so that category cannot be tested there. Two validation
#   patients are missing prothrombin time; they are handled in
#   05_external_validation.R by multiple imputation.
# How I checked the results: the cohort sizes and numbers of deaths match the
#   documentation (312 and 106 patients; 125 and 36 deaths).
stopifnot(nrow(development) == 312, nrow(validation) == 106)
stopifnot(sum(development$died) == 125, sum(validation$died) == 36)


# =============================================================================
# STEP 5 - Describe the two cohorts
# =============================================================================
# What I did: Summarised each cohort with medians and interquartile ranges,
#   counts and percentages, and the Kaplan-Meier risk of death by 5 years.
# Why: Readers need to see how similar the two cohorts are before judging how
#   well the model transfers from one to the other.

summarise_cohort <- function(d) {
  q <- function(x) sprintf("%.1f (%.1f to %.1f)", median(x, na.rm = TRUE),
                           quantile(x, 0.25, na.rm = TRUE), quantile(x, 0.75, na.rm = TRUE))
  km5 <- observed_risk(d$time_years, d$died, 5)
  c(Patients = nrow(d),
    `Deaths (%)` = sprintf("%d (%.0f%%)", sum(d$died), 100 * mean(d$died)),
    `Transplants (%)` = sprintf("%d (%.0f%%)", sum(d$transplant), 100 * mean(d$transplant)),
    `Risk of death by 5 years (95% CI)` = sprintf("%.1f%% (%.1f to %.1f)", 100 * km5[1], 100 * km5[2], 100 * km5[3]),
    `Follow-up, years` = q(d$time_years),
    `Age, years` = q(d$age),
    `Female (%)` = sprintf("%d (%.0f%%)", sum(d$sex == "f"), 100 * mean(d$sex == "f")),
    `Bilirubin, mg/dL` = q(d$bili),
    `Albumin, g/dL` = q(d$albumin),
    `Prothrombin time, s` = q(d$protime),
    `Any oedema (%)` = sprintf("%d (%.0f%%)", sum(d$oedema != "None"), 100 * mean(d$oedema != "None")),
    `Missing prothrombin time` = sum(is.na(d$protime)))
}

table_1 <- data.frame(Characteristic = names(summarise_cohort(development)),
                      Development = summarise_cohort(development),
                      Validation = summarise_cohort(validation), row.names = NULL)
write.csv(table_1, "output/tables/table1_cohorts.csv", row.names = FALSE)
print(table_1)
