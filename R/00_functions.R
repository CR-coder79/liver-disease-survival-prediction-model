# =============================================================================
# 00_functions.R - Helper functions used by the analysis scripts
# =============================================================================
# What I did: Wrote small functions for the parts of the analysis that are not
#   covered by an existing R package: the minimum sample size calculation for a
#   survival prediction model, predicted risk at a fixed time point, the
#   Kaplan-Meier observed risk, and the net benefit used in decision curve
#   analysis.
# Why: Keeping these in one file means each one can be tested on its own (see
#   tests/testthat) and reused by the analysis scripts without copying code.


# -----------------------------------------------------------------------------
# Minimum sample size for a survival prediction model (Riley et al., 2020)
# -----------------------------------------------------------------------------
# What I did: Coded the three criteria from Riley et al. (2020) for a model
#   with a time-to-event outcome. Criterion 1 limits overfitting (expected
#   shrinkage of at least 0.9), criterion 2 keeps the gap between apparent and
#   adjusted Nagelkerke R-squared small (0.05 or less), and criterion 3 makes
#   sure the overall risk at the chosen time point is estimated to within 0.05.
# Why: The pmsampsize package does this, but it is not installed here, and
#   writing it out shows exactly where the numbers come from.

max_r2_cox_snell <- function(events, n) {
  log_lik_null <- events * log(events / n) - events
  1 - exp(2 * log_lik_null / n)
}

sample_size_survival <- function(parameters, rate, mean_follow_up, time_point,
                                 r2_nagelkerke = 0.15, shrinkage = 0.9,
                                 r2_gap = 0.05, margin = 0.05) {
  # The maximum R-squared depends on n, so it is calculated for a reference
  # sample of 1,000 people; it depends only on the event rate and follow-up.
  reference_n <- 1000
  reference_events <- reference_n * rate * mean_follow_up
  max_r2 <- max_r2_cox_snell(reference_events, reference_n)
  r2_cs <- r2_nagelkerke * max_r2

  # Criterion 1: expected uniform shrinkage of at least 0.9
  n1 <- parameters / ((shrinkage - 1) * log(1 - r2_cs / shrinkage))

  # Criterion 2: small optimism in Nagelkerke R-squared
  shrinkage_2 <- r2_cs / (r2_cs + r2_gap * max_r2)
  n2 <- parameters / ((shrinkage_2 - 1) * log(1 - r2_cs / shrinkage_2))

  # Criterion 3: precise estimate of overall risk at the time point
  risk <- 1 - exp(-rate * time_point)
  n3 <- NA
  for (n in 10:5000) {
    events <- n * rate * mean_follow_up
    lower_rate <- rate * exp(-1.96 / sqrt(events))
    upper_rate <- rate * exp(1.96 / sqrt(events))
    lower_risk <- 1 - exp(-lower_rate * time_point)
    upper_risk <- 1 - exp(-upper_rate * time_point)
    if (max(risk - lower_risk, upper_risk - risk) <= margin) {
      n3 <- n
      break
    }
  }

  required <- ceiling(max(n1, n2, n3))
  data.frame(criterion = c("1 Shrinkage >= 0.9", "2 R-squared optimism <= 0.05",
                           "3 Overall risk within +/- 0.05", "Minimum required"),
             n = c(ceiling(n1), ceiling(n2), n3, required),
             events = round(c(ceiling(n1), ceiling(n2), n3, required) * rate * mean_follow_up),
             anticipated_r2_cs = r2_cs, max_r2_cs = max_r2)
}


# -----------------------------------------------------------------------------
# Predicted risk of the event by a fixed time point from a Cox model
# -----------------------------------------------------------------------------
# What I did: Risk at time t is 1 - S0(t) ^ exp(linear predictor - mean), where
#   S0(t) is the baseline survival at the average linear predictor.
# Why: Calibration and decision curves both need an absolute risk for every
#   person, not just a relative hazard.

risk_at_time <- function(linear_predictor, baseline_survival_t, centre) {
  1 - baseline_survival_t ^ exp(linear_predictor - centre)
}


# -----------------------------------------------------------------------------
# Observed risk by a time point (Kaplan-Meier), with a 95% CI
# -----------------------------------------------------------------------------

observed_risk <- function(time, event, time_point) {
  km <- survival::survfit(survival::Surv(time, event) ~ 1)
  s <- summary(km, times = time_point, extend = TRUE)
  c(risk = 1 - s$surv, lower = 1 - s$upper, upper = 1 - s$lower)
}


# -----------------------------------------------------------------------------
# Net benefit for decision curve analysis with censored data
# -----------------------------------------------------------------------------
# What I did: For a risk threshold pt, the people "treated" are those with a
#   predicted risk of at least pt. True and false positives are estimated with
#   the Kaplan-Meier risk among the treated, which handles censoring
#   (Vickers et al., 2008).
# Why: A model can be accurate and well calibrated and still not help
#   decisions; net benefit puts the benefit of finding true cases and the harm
#   of unnecessary treatment on the same scale.

net_benefit <- function(time, event, predicted_risk, time_point, thresholds) {
  n <- length(time)
  sapply(thresholds, function(pt) {
    treated <- predicted_risk >= pt
    proportion_treated <- mean(treated)
    if (proportion_treated == 0) return(0)
    risk_treated <- observed_risk(time[treated], event[treated], time_point)[["risk"]]
    true_positive <- risk_treated * proportion_treated
    false_positive <- (1 - risk_treated) * proportion_treated
    true_positive - false_positive * pt / (1 - pt)
  })
}

net_benefit_treat_all <- function(time, event, time_point, thresholds) {
  risk <- observed_risk(time, event, time_point)[["risk"]]
  risk - (1 - risk) * thresholds / (1 - thresholds)
}


# -----------------------------------------------------------------------------
# Shared colours and chart theme
# -----------------------------------------------------------------------------

BLUE <- "#2E5FAA"
ORANGE <- "#E08A2E"
GREY <- "#8C8C8C"

theme_project <- function() {
  ggplot2::theme_minimal(base_size = 11) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   panel.grid.major = ggplot2::element_line(colour = "#E6E6E6"),
                   legend.position = "top", plot.title.position = "plot")
}
