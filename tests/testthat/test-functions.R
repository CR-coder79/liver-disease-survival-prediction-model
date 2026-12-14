# =============================================================================
# Unit tests for the helper functions in R/00_functions.R
# =============================================================================
# What I did: Checked each helper against a value worked out by hand or a
#   result that must hold by definition.
# Why: The analysis depends on these functions, so a mistake in one would
#   silently change every result. Run with: testthat::test_dir("tests/testthat")

source("../../R/00_functions.R")
library(survival)

test_that("maximum Cox-Snell R-squared matches a hand calculation", {
  # 400 events in 1,000 people: lnL0 = 400 * log(0.4) - 400 = -766.52
  expected <- 1 - exp(2 * (400 * log(0.4) - 400) / 1000)
  expect_equal(max_r2_cox_snell(400, 1000), expected)
  expect_gt(max_r2_cox_snell(400, 1000), 0)
  expect_lt(max_r2_cox_snell(400, 1000), 1)
})

test_that("criterion 1 sample size gives the requested shrinkage when plugged back in", {
  result <- sample_size_survival(parameters = 8, rate = 0.07, mean_follow_up = 5.5, time_point = 5)
  n1 <- result$n[1]
  r2 <- result$anticipated_r2_cs[1]
  shrinkage_at_n1 <- uniroot(function(s) 8 / ((s - 1) * log(1 - r2 / s)) - n1, c(0.5, 0.9999))$root
  expect_equal(shrinkage_at_n1, 0.9, tolerance = 0.002)
  expect_equal(result$n[4], max(result$n[1:3]))
})

test_that("predicted risk is the baseline risk at the centre and rises with the linear predictor", {
  expect_equal(risk_at_time(0, 0.8, 0), 0.2)
  expect_gt(risk_at_time(1, 0.8, 0), risk_at_time(0, 0.8, 0))
  expect_equal(risk_at_time(log(2), 0.8, 0), 1 - 0.8^2)
})

test_that("observed risk equals 1 - Kaplan-Meier survival", {
  # No censoring: 4 of 10 people die before time 5, so the risk is 0.4
  time <- c(1, 2, 3, 4, 6, 7, 8, 9, 10, 11)
  event <- c(1, 1, 1, 1, 0, 0, 0, 0, 0, 0)
  expect_equal(observed_risk(time, event, 5)[["risk"]], 0.4)
})

test_that("net benefit behaves as theory says", {
  set.seed(1)
  time <- rexp(200, 0.1)
  event <- rbinom(200, 1, 0.8)
  thresholds <- c(0.1, 0.2, 0.3)
  # A model that predicts 100% risk for everyone treats everyone
  expect_equal(net_benefit(time, event, rep(1, 200), 5, thresholds),
               net_benefit_treat_all(time, event, 5, thresholds))
  # A model that predicts 0% risk for everyone treats no one
  expect_equal(net_benefit(time, event, rep(0, 200), 5, thresholds), c(0, 0, 0))
})
