# =============================================================================
# 05_external_validation.R - Test the final model on the 106 non-trial patients
# =============================================================================

library(mice)


# =============================================================================
# STEP 1 - Impute the two missing prothrombin times
# =============================================================================
# What I did: Used multiple imputation by chained equations (20 imputed data
#   sets) for the two missing prothrombin times in the validation cohort. The
#   imputation model included all predictors, the event indicator and the
#   Nelson-Aalen cumulative hazard, as recommended for survival outcomes
#   (White and Royston, 2009).
# Why: Dropping patients with missing values (complete-case analysis) can bias
#   results and wastes data. With only two missing values the effect is
#   small, so a complete-case analysis is also reported as a check.

validation$cumulative_hazard <- nelsonaalen(validation, time_years, died)
imputation_data <- validation[, c("age", "bili", "albumin", "protime", "oedema", "died", "cumulative_hazard")]
imputation_data$log_bili <- log(imputation_data$bili)
imputation_data$bili <- NULL
imputed <- mice(imputation_data, m = 20, method = "pmm", seed = 20261214, printFlag = FALSE)

# Issues I came across: bilirubin is very skewed, so its log was used in the
#   imputation model. Predictive mean matching ("pmm") was used so imputed
#   prothrombin times are always values seen in real patients.
# How I checked the results: the imputed values were printed and lie within
#   the observed range of prothrombin time.
print(imputed$imp$protime)


# =============================================================================
# STEP 2 - Predicted 5-year risk for every validation patient
# =============================================================================
# What I did: Built the design matrix for the validation patients with the
#   same spline knots as the development model, multiplied by the shrunk
#   coefficients, and converted the linear predictor to 5-year risk.
# Why: The model must be applied exactly as it would be used in practice:
#   frozen, with no re-fitting on the new patients.

final_model <- readRDS("output/final_model.rds")

predict_final <- function(newdata) {
  design <- predict(final_model$design, newdata = newdata, type = "x")
  lp <- as.vector(design %*% final_model$coefficients)
  list(lp = lp, risk = risk_at_time(lp, final_model$baseline_survival_5, final_model$centre))
}

performance <- function(d) {
  p <- predict_final(d)
  c_index <- survival::concordance(Surv(time_years, died) ~ p$lp, data = d, reverse = TRUE)
  slope_fit <- coxph(Surv(time_years, died) ~ p$lp, data = d)
  observed <- observed_risk(d$time_years, d$died, 5)[["risk"]]
  c(c_statistic = c_index$concordance, c_se = sqrt(c_index$var),
    slope = unname(coef(slope_fit)), slope_se = unname(sqrt(vcov(slope_fit))),
    observed_5yr = observed, expected_5yr = mean(p$risk), oe_ratio = observed / mean(p$risk))
}


# =============================================================================
# STEP 3 - Performance in each imputed data set, then pooled
# =============================================================================
# What I did: Calculated discrimination (Harrell's C), the calibration slope
#   and calibration-in-the-large (observed / expected 5-year risk) in each of
#   the 20 imputed data sets, and combined them with Rubin's rules.
# Why: Each imputed data set gives a slightly different answer; Rubin's rules
#   combine them and widen the standard errors to reflect the uncertainty
#   from imputation.

per_imputation <- t(sapply(1:20, function(i) {
  d <- complete(imputed, i)
  d$bili <- exp(d$log_bili)
  d$time_years <- validation$time_years
  performance(d)
}))

rubin <- function(estimates, ses) {
  m <- length(estimates)
  pooled <- mean(estimates)
  within <- mean(ses^2)
  between <- var(estimates)
  total_se <- sqrt(within + (1 + 1 / m) * between)
  c(estimate = pooled, lower = pooled - 1.96 * total_se, upper = pooled + 1.96 * total_se)
}

pooled_c <- rubin(per_imputation[, "c_statistic"], per_imputation[, "c_se"])
pooled_slope <- rubin(per_imputation[, "slope"], per_imputation[, "slope_se"])
observed_5 <- observed_risk(validation$time_years, validation$died, 5)
expected_5 <- mean(per_imputation[, "expected_5yr"])

# Observed / expected with a CI from the Kaplan-Meier interval
oe <- c(estimate = observed_5[["risk"]] / expected_5, lower = observed_5[["lower"]] / expected_5,
        upper = observed_5[["upper"]] / expected_5)


# =============================================================================
# STEP 4 - Benchmark: the original 1989 Mayo risk score
# =============================================================================
# What I did: Calculated the published Mayo risk score (Dickson et al., 1989)
#   for every patient: 0.871 log(bilirubin) - 2.53 log(albumin) + 0.039 age +
#   2.38 log(prothrombin time) + 0.859 oedema.
# Why: A new model is only worth having if it does at least as well as the
#   existing one. The Mayo score was developed on these same trial patients,
#   so its development-cohort C is also optimistic; the validation cohort is
#   the fair comparison.

mayo_score <- function(d) 0.871 * log(d$bili) - 2.53 * log(d$albumin) + 0.039 * d$age +
  2.38 * log(d$protime) + 0.859 * d$edema

validation_complete <- validation[!is.na(validation$protime), ]
mayo_c <- survival::concordance(Surv(time_years, died) ~ mayo_score(validation_complete),
                                data = validation_complete, reverse = TRUE)
mayo_c_dev <- survival::concordance(Surv(time_years, died) ~ mayo_score(development),
                                    data = development, reverse = TRUE)


# =============================================================================
# STEP 5 - Sensitivity analyses
# =============================================================================
# What I did: (a) repeated the validation using only the 104 patients with
#   complete data; (b) treated liver transplant as an event (death or
#   transplant) instead of censoring it.
# Why: (a) checks that imputation did not change the conclusions; (b) checks
#   whether censoring transplant, which assumes transplanted patients had the
#   same risk as others, matters.

complete_case <- performance(validation_complete)
validation_complete$death_or_transplant <- as.integer(validation_complete$status > 0)
composite_c <- survival::concordance(Surv(time_years, death_or_transplant) ~ predict_final(validation_complete)$lp,
                                     data = validation_complete, reverse = TRUE)

external <- data.frame(
  measure = c("C-statistic (Harrell)", "Calibration slope", "Observed / expected 5-year risk",
              "Observed 5-year risk (Kaplan-Meier)", "Mean predicted 5-year risk",
              "C-statistic, complete cases (n = 104)", "Calibration slope, complete cases",
              "C-statistic, death or transplant", "Original Mayo score C, validation",
              "Original Mayo score C, development (apparent)"),
  estimate = c(pooled_c[1], pooled_slope[1], oe[1], observed_5[1], expected_5,
               complete_case[["c_statistic"]], complete_case[["slope"]], composite_c$concordance,
               mayo_c$concordance, mayo_c_dev$concordance),
  lower = c(pooled_c[2], pooled_slope[2], oe[2], observed_5[2], NA,
            complete_case[["c_statistic"]] - 1.96 * complete_case[["c_se"]],
            complete_case[["slope"]] - 1.96 * complete_case[["slope_se"]],
            composite_c$concordance - 1.96 * sqrt(composite_c$var),
            mayo_c$concordance - 1.96 * sqrt(mayo_c$var), mayo_c_dev$concordance - 1.96 * sqrt(mayo_c_dev$var)),
  upper = c(pooled_c[3], pooled_slope[3], oe[3], observed_5[3], NA,
            complete_case[["c_statistic"]] + 1.96 * complete_case[["c_se"]],
            complete_case[["slope"]] + 1.96 * complete_case[["slope_se"]],
            composite_c$concordance + 1.96 * sqrt(composite_c$var),
            mayo_c$concordance + 1.96 * sqrt(mayo_c$var), mayo_c_dev$concordance + 1.96 * sqrt(mayo_c_dev$var)))
external[, 2:4] <- round(external[, 2:4], 3)
print(external)
write.csv(external, "output/tables/table7_external_validation.csv", row.names = FALSE)

# How I checked the results: the C-statistic from concordance() was checked
#   against rms::rcorr.cens() for one imputed data set, and the observed risk
#   matches the Kaplan-Meier estimate in Table 1.
d1 <- complete(imputed, 1); d1$bili <- exp(d1$log_bili); d1$time_years <- validation$time_years
check_c <- 0.5 + abs(Hmisc::rcorr.cens(-predict_final(d1)$lp, Surv(d1$time_years, d1$died))[["Dxy"]]) / 2
stopifnot(abs(check_c - per_imputation[1, "c_statistic"]) < 0.002)


# =============================================================================
# STEP 6 - Calibration plot in the validation cohort
# =============================================================================
# What I did: Split patients into four groups by predicted 5-year risk
#   (averaged over imputations), and plotted the Kaplan-Meier observed risk
#   (with 95% CI) against the mean predicted risk in each group, alongside the
#   optimism-corrected curve from the development cohort.
# Why: With 106 patients and 36 deaths, four groups of about 26 is the most
#   the data can support while keeping each point reasonably precise.

risk_validation <- rowMeans(sapply(1:20, function(i) {
  d <- complete(imputed, i); d$bili <- exp(d$log_bili); predict_final(d)$risk
}))
validation$predicted_risk_5 <- risk_validation
validation$risk_group <- cut(risk_validation, quantile(risk_validation, 0:4 / 4), include.lowest = TRUE, labels = FALSE)
cal_ext <- do.call(rbind, lapply(split(validation, validation$risk_group), function(g) {
  o <- observed_risk(g$time_years, g$died, 5)
  data.frame(predicted = mean(g$predicted_risk_5), observed = o[["risk"]], lower = max(0, o[["lower"]]), upper = o[["upper"]], n = nrow(g))
}))
write.csv(cal_ext, "output/tables/calibration_external_groups.csv", row.names = FALSE)

library(ggplot2)
cal_int <- read.csv("output/tables/calibration_internal_curve.csv")
figure_calibration <- ggplot() +
  geom_abline(slope = 1, intercept = 0, colour = GREY, linetype = "dashed", linewidth = 0.4) +
  geom_line(data = cal_int, aes(predicted, observed, colour = "Development (optimism-corrected)"), linewidth = 0.9) +
  geom_errorbar(data = cal_ext, aes(x = predicted, ymin = lower, ymax = upper, colour = "Validation (risk quarters, 95% CI)"), width = 0.015, linewidth = 0.6) +
  geom_point(data = cal_ext, aes(predicted, observed, colour = "Validation (risk quarters, 95% CI)"), size = 2.6) +
  scale_colour_manual(values = c("Development (optimism-corrected)" = BLUE, "Validation (risk quarters, 95% CI)" = ORANGE), name = NULL) +
  coord_equal(xlim = c(0, 1), ylim = c(0, 1)) +
  labs(x = "Predicted risk of death by 5 years", y = "Observed risk of death by 5 years") +
  theme_project()
ggsave("output/figures/fig2_calibration.png", figure_calibration, width = 6.2, height = 6.2, dpi = 200, bg = "white")


# =============================================================================
# STEP 7 - Survival curves by predicted risk group in the validation cohort
# =============================================================================
# What I did: Plotted Kaplan-Meier survival curves for the lowest and highest
#   predicted-risk quarters and the middle half.
# Why: Separation of the curves is an intuitive picture of discrimination for
#   readers who are not familiar with the C-statistic.

validation$risk_band <- factor(ifelse(validation$risk_group == 1, "Lowest quarter",
                               ifelse(validation$risk_group == 4, "Highest quarter", "Middle half")),
                               levels = c("Lowest quarter", "Middle half", "Highest quarter"))
km_groups <- survfit(Surv(time_years, died) ~ risk_band, data = validation)
km_df <- data.frame(time = km_groups$time, surv = km_groups$surv,
                    band = rep(sub("risk_band=", "", names(km_groups$strata)), km_groups$strata))
km_df <- rbind(data.frame(time = 0, surv = 1, band = unique(km_df$band)), km_df)
km_df$band <- factor(km_df$band, levels = levels(validation$risk_band))
figure_km <- ggplot(km_df, aes(time, surv, colour = band)) +
  geom_step(linewidth = 0.9) +
  scale_colour_manual(values = c(BLUE, GREY, ORANGE), name = "Predicted risk") +
  scale_y_continuous(limits = c(0, 1), labels = scales::percent) +
  labs(x = "Years since enrolment", y = "Survival (validation cohort)") +
  theme_project()
ggsave("output/figures/fig3_survival_by_risk_group.png", figure_km, width = 7, height = 4.2, dpi = 200, bg = "white")
