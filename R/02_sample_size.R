# =============================================================================
# 02_sample_size.R - Is the development cohort big enough?
# =============================================================================
# What I did: Calculated the minimum sample size for the planned model using
#   the criteria of Riley et al. (2020), before fitting any model.
# Why: A prediction model built on too few events overfits: it looks good on
#   the data used to build it and performs worse on new patients. Checking this
#   first is the recommended practice (TRIPOD item 8).


# =============================================================================
# STEP 1 - Inputs for the calculation
# =============================================================================
# What I did: Counted the planned model parameters and took the event rate and
#   mean follow-up from the development cohort.
# Why: The calculation needs the number of parameters (not predictors): age and
#   bilirubin each use a restricted cubic spline with 3 knots (2 parameters),
#   albumin and prothrombin time are linear (1 each), and oedema has 3 levels
#   (2 parameters), so 8 in total.

planned_parameters <- 2 + 2 + 1 + 1 + 2
total_person_years <- sum(development$time_years)
event_rate <- sum(development$died) / total_person_years
mean_follow_up <- mean(development$time_years)

# Issues I came across: the calculation also needs the expected model
#   performance. No R-squared is reported for the original Mayo model, so I
#   used the conservative default suggested by Riley et al. (2020): a
#   Nagelkerke R-squared of 0.15.


# =============================================================================
# STEP 2 - Run the calculation
# =============================================================================

sample_size <- sample_size_survival(parameters = planned_parameters, rate = event_rate,
                                    mean_follow_up = mean_follow_up, time_point = 5,
                                    r2_nagelkerke = 0.15)
sample_size$available_n <- nrow(development)
sample_size$available_events <- sum(development$died)
print(sample_size)
write.csv(sample_size, "output/tables/table2_sample_size.csv", row.names = FALSE)

events_per_parameter <- sum(development$died) / planned_parameters
cat(sprintf("Events per parameter: %.1f\n", events_per_parameter))

# How I checked the results: the function is tested in tests/testthat against
#   hand calculations, and the inputs (rate and follow-up) were printed and
#   checked against the Kaplan-Meier summary.


# =============================================================================
# STEP 3 - Expected overfitting with the data available
# =============================================================================
# What I did: Solved the criterion 1 formula the other way round to find the
#   shrinkage expected with 312 patients.
# Why: The cohort is smaller than criterion 1 asks for, so some overfitting is
#   expected. Knowing how much tells us in advance that the final model's
#   coefficients should be shrunk (see 04_internal_validation.R).

expected_shrinkage <- uniroot(function(s) planned_parameters / ((s - 1) * log(1 - sample_size$anticipated_r2_cs[1] / s)) - nrow(development),
                              interval = c(0.5, 0.999))$root
cat(sprintf("Expected shrinkage with %d patients: %.3f\n", nrow(development), expected_shrinkage))

# Issues I came across: the development cohort (312 patients, 125 deaths)
#   meets criteria 2 and 3 but not criterion 1 (572 patients needed). This is
#   reported openly in the README and handled by shrinkage rather than ignored.
# How I checked the results: plugging the solved shrinkage back into the
#   formula returns 312.
