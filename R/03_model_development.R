# =============================================================================
# 03_model_development.R - Fit the Cox proportional hazards model
# =============================================================================

library(rms)


# =============================================================================
# STEP 1 - Fit the pre-specified model
# =============================================================================
# What I did: Fitted a Cox model for death with the five pre-specified
#   predictors. Age and log bilirubin were modelled with restricted cubic
#   splines (3 knots); albumin and prothrombin time were log-transformed, as
#   in the original Mayo model; oedema was a 3-level factor.
# Why: Splines let the effect of age and bilirubin bend if the data say so,
#   instead of forcing a straight line or cutting them into "high" and "low"
#   groups, which throws information away (Royston, Altman and Sauerbrei,
#   2006). No predictors were added or removed after looking at the data.

dd <- datadist(development[, c(predictors, "time_years", "died")])
options(datadist = "dd")

fit <- cph(Surv(time_years, died) ~ rcs(age, 3) + rcs(log(bili), 3) + log(albumin) +
             log(protime) + oedema,
           data = development, x = TRUE, y = TRUE, surv = TRUE, time.inc = 5)
print(fit)

# Issues I came across: cph() needs a datadist object to describe the
#   predictors for later plots and summaries, otherwise Predict() fails.
# How I checked the results: the model used 312 patients and 125 events, and
#   the coefficients for log albumin, log prothrombin time and oedema have the
#   same signs as the published Mayo model.
stopifnot(fit$stats[["Events"]] == 125)


# =============================================================================
# STEP 2 - Test whether each predictor and each spline is needed
# =============================================================================
# What I did: Used Wald tests (anova) for each predictor and for the
#   non-linear part of each spline.
# Why: This is a description of the fitted model, not a selection step; all
#   predictors stay in whatever the p-values say.

wald_tests <- anova(fit)
print(wald_tests)
wald_table <- data.frame(term = rownames(wald_tests), chi_square = round(wald_tests[, "Chi-Square"], 2),
                         df = wald_tests[, "d.f."], p_value = signif(wald_tests[, "P"], 3), row.names = NULL)
write.csv(wald_table, "output/tables/table3_wald_tests.csv", row.names = FALSE)


# =============================================================================
# STEP 3 - Check the proportional hazards assumption
# =============================================================================
# What I did: Tested the Schoenfeld residuals for each term and overall.
# Why: A Cox model assumes each predictor's effect on the hazard is constant
#   over time; if this fails, risk predictions at 5 years can be biased.

ph_test <- cox.zph(fit, transform = "km")
print(ph_test)
ph_table <- data.frame(term = rownames(ph_test$table), chi_square = round(ph_test$table[, "chisq"], 2),
                       df = ph_test$table[, "df"], p_value = signif(ph_test$table[, "p"], 3), row.names = NULL)
write.csv(ph_table, "output/tables/table4_proportional_hazards.csv", row.names = FALSE)

# How I checked the results: the global test and each term were read from the
#   table; any p-value below 0.05 is discussed in the README.


# =============================================================================
# STEP 4 - Plot the shape of each continuous predictor's effect
# =============================================================================
# What I did: Plotted the log relative hazard across the range of age and
#   bilirubin, with 95% confidence bands.
# Why: Splines are hard to read from coefficients, so a picture of each shape
#   is the clearest way to show what the model learned.

library(ggplot2)
shape_age <- as.data.frame(Predict(fit, age))
shape_bili <- as.data.frame(Predict(fit, bili))

plot_shape <- function(d, x, xlab) {
  ggplot(d, aes(.data[[x]], yhat)) +
    geom_ribbon(aes(ymin = lower, ymax = upper), fill = BLUE, alpha = 0.15) +
    geom_line(colour = BLUE, linewidth = 0.9) +
    geom_hline(yintercept = 0, colour = GREY, linewidth = 0.4) +
    labs(x = xlab, y = "Log relative hazard of death") +
    theme_project()
}
figure_shapes <- patchwork::wrap_plots(plot_shape(shape_age, "age", "Age (years)"),
                                       plot_shape(shape_bili, "bili", "Serum bilirubin (mg/dL)"))
ggsave("output/figures/fig1_predictor_shapes.png", figure_shapes, width = 9, height = 3.8, dpi = 200, bg = "white")
