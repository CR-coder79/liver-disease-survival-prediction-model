# =============================================================================
# 04_internal_validation.R - How optimistic is the model, and how to fix it
# =============================================================================


# =============================================================================
# STEP 1 - Bootstrap optimism correction
# =============================================================================
# What I did: Re-fitted the whole model in 500 bootstrap samples, tested each
#   one on the original data, and subtracted the average optimism from the
#   apparent performance (Harrell, Lee and Mark, 1996).
# Why: A model always looks better on the data used to build it. The
#   bootstrap estimates how much better, without throwing away any patients
#   as a separate test set, which a cohort of this size cannot afford.

set.seed(20261214)
bootstrap_validation <- validate(fit, method = "boot", B = 500)
print(bootstrap_validation)

c_from_dxy <- function(dxy) 0.5 + abs(dxy) / 2
apparent_c <- c_from_dxy(bootstrap_validation["Dxy", "index.orig"])
corrected_c <- c_from_dxy(bootstrap_validation["Dxy", "index.corrected"])
calibration_slope <- bootstrap_validation["Slope", "index.corrected"]

internal <- data.frame(
  measure = c("C-statistic (Harrell)", "Calibration slope", "Nagelkerke R-squared"),
  apparent = c(apparent_c, 1, bootstrap_validation["R2", "index.orig"]),
  optimism = c(apparent_c - corrected_c, 1 - calibration_slope, bootstrap_validation["R2", "optimism"]),
  corrected = c(corrected_c, calibration_slope, bootstrap_validation["R2", "index.corrected"]))
internal[, 2:4] <- round(internal[, 2:4], 3)
print(internal)
write.csv(internal, "output/tables/table5_internal_validation.csv", row.names = FALSE)

# Issues I came across: in about 1% of bootstrap samples the model failed to
#   converge, because only 20 patients had oedema despite diuretics and some
#   resamples contain very few of them; validate() drops those samples and
#   reports how many it used. rms reports Somers' Dxy rather than the C-statistic;
#   for a Cox model C = 0.5 + |Dxy| / 2. The calibration slope is 1 by
#   definition on the development data, so all of its "optimism" comes from
#   the bootstrap.
# How I checked the results: the apparent C from validate() was compared with
#   survival::concordance() on the same model (below).
apparent_c_check <- survival::concordance(Surv(time_years, died) ~ predict(fit), data = development, reverse = TRUE)$concordance
stopifnot(abs(apparent_c_check - apparent_c) < 0.002)


# =============================================================================
# STEP 2 - Shrink the coefficients
# =============================================================================
# What I did: Multiplied every coefficient by the optimism-corrected
#   calibration slope, then re-estimated the baseline hazard with the shrunk
#   linear predictor held fixed (an offset).
# Why: A slope below 1 means the original predictions are too extreme (high
#   risks too high, low risks too low). Uniform shrinkage pulls them back,
#   which is the standard correction when a sample is smaller than ideal
#   (Steyerberg, 2019). Step 3 of 02_sample_size.R predicted this would be
#   needed.

shrinkage <- calibration_slope
shrunk_coefficients <- coef(fit) * shrinkage
linear_predictor_dev <- as.vector(fit$x %*% shrunk_coefficients)
baseline_fit <- coxph(Surv(time_years, died) ~ offset(linear_predictor_dev), data = development)
baseline_curve <- survfit(baseline_fit, newdata = data.frame(linear_predictor_dev = 0))
baseline_survival_5 <- summary(baseline_curve, times = 5)$surv

final_model <- list(coefficients = shrunk_coefficients, baseline_survival_5 = baseline_survival_5,
                    centre = 0, shrinkage = shrinkage, design = fit)
saveRDS(final_model, "output/final_model.rds")

coefficient_table <- data.frame(term = names(coef(fit)), original = round(coef(fit), 4),
                                shrunk = round(shrunk_coefficients, 4), row.names = NULL)
write.csv(coefficient_table, "output/tables/table6_coefficients.csv", row.names = FALSE)
cat(sprintf("Shrinkage factor: %.3f; baseline 5-year survival: %.4f\n", shrinkage, baseline_survival_5))

# How I checked the results: the mean predicted 5-year risk in the
#   development cohort was compared with the Kaplan-Meier risk (below);
#   after re-estimating the baseline they should be close.
risk_dev <- risk_at_time(linear_predictor_dev, baseline_survival_5, 0)
cat(sprintf("Development: mean predicted 5-year risk %.3f vs Kaplan-Meier %.3f\n",
            mean(risk_dev), observed_risk(development$time_years, development$died, 5)[["risk"]]))


# =============================================================================
# STEP 3 - Optimism-corrected calibration curve at 5 years
# =============================================================================
# What I did: Used the bootstrap again to draw a smooth calibration curve of
#   observed against predicted 5-year mortality, corrected for optimism.
# Why: The calibration slope is a single number; the curve shows where in the
#   risk range the model over- or under-predicts.

set.seed(20261214)
calibration_internal <- calibrate(fit, u = 5, B = 500, cmethod = "hare")
cal_int <- data.frame(predicted = 1 - calibration_internal[, "pred"],
                      observed = 1 - calibration_internal[, "calibrated.corrected"])
write.csv(cal_int, "output/tables/calibration_internal_curve.csv", row.names = FALSE)

# Issues I came across: calibrate() works on survival probabilities, so they
#   were turned into risks (1 - survival) to match the rest of the project.
