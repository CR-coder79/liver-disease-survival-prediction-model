# =============================================================================
# 06_decision_curve.R - Would using the model help clinical decisions?
# =============================================================================


# =============================================================================
# STEP 1 - Net benefit across risk thresholds
# =============================================================================
# What I did: Calculated the net benefit of using the model to decide who to
#   "treat" (for example, refer early for transplant assessment) at risk
#   thresholds from 5% to 60%, and compared it with treating everyone and
#   treating no one.
# Why: Good discrimination and calibration do not guarantee that a model
#   improves decisions. Decision curve analysis (Vickers and Elkin, 2006)
#   answers that directly. The threshold is the risk at which a clinician
#   would act; a model is useful where its curve is above both defaults.

thresholds <- seq(0.05, 0.60, by = 0.01)
nb_model <- net_benefit(validation$time_years, validation$died, validation$predicted_risk_5, 5, thresholds)
nb_all <- net_benefit_treat_all(validation$time_years, validation$died, 5, thresholds)
nb_mayo <- {
  # Mayo scores are converted to 5-year risk with the baseline cumulative
  # hazard re-estimated in the development cohort (at a score of zero), so
  # both strategies are compared on the same absolute-risk scale.
  # Breslow estimator written out directly: at each death time up to 5 years,
  # add deaths / sum of exp(score) over everyone still at risk.
  dev_lp <- mayo_score(development)
  death_times <- sort(unique(development$time_years[development$died == 1 & development$time_years <= 5]))
  h0_5 <- sum(sapply(death_times, function(t) {
    sum(development$died == 1 & development$time_years == t) / sum(exp(dev_lp[development$time_years >= t]))
  }))
  mayo_risk_validation <- 1 - exp(-h0_5 * exp(mayo_score(validation_complete)))
  net_benefit(validation_complete$time_years, validation_complete$died, mayo_risk_validation, 5, thresholds)
}

decision <- data.frame(threshold = thresholds, model = nb_model, mayo_1989 = nb_mayo,
                       treat_all = nb_all, treat_none = 0)
write.csv(round(decision, 4), "output/tables/table8_decision_curve.csv", row.names = FALSE)
cat(sprintf("Mean predicted 5-year risk, Mayo score: %.3f (observed %.3f)\n",
            mean(mayo_risk_validation), observed_risk(validation_complete$time_years, validation_complete$died, 5)[["risk"]]))

# Issues I came across: my first two versions took the Mayo baseline from
#   survfit() and basehaz(), which handle an offset-only model in a way that
#   gave Mayo 5-year risks far from the observed risk (a mean of 100% in one
#   version). Writing the Breslow estimator out by hand fixed this, and the
#   printed check below confirms the mean predicted risk is now sensible. The Mayo comparison uses the
#   104 complete cases.
# How I checked the results: at a threshold near 0, net benefit for "treat
#   all" equals the observed 5-year risk, and the model's net benefit
#   approaches it, as theory says it should.


# =============================================================================
# STEP 2 - Plot the decision curve
# =============================================================================

library(ggplot2)
decision_long <- rbind(
  data.frame(threshold = thresholds, nb = nb_model, strategy = "New model (shrunk)"),
  data.frame(threshold = thresholds, nb = nb_mayo, strategy = "Original Mayo score (1989)"),
  data.frame(threshold = thresholds, nb = nb_all, strategy = "Treat everyone"),
  data.frame(threshold = thresholds, nb = 0, strategy = "Treat no one"))
decision_long$strategy <- factor(decision_long$strategy, levels = c("New model (shrunk)", "Original Mayo score (1989)", "Treat everyone", "Treat no one"))
figure_dca <- ggplot(decision_long, aes(threshold, nb, colour = strategy, linetype = strategy)) +
  geom_line(linewidth = 0.9) +
  scale_colour_manual(values = c(BLUE, ORANGE, GREY, "#4D4D4D"), name = NULL) +
  scale_linetype_manual(values = c("solid", "solid", "dashed", "dotted"), name = NULL) +
  scale_x_continuous(labels = scales::percent) +
  coord_cartesian(ylim = c(-0.05, 0.35)) +
  labs(x = "Risk threshold for acting (5-year risk of death)", y = "Net benefit") +
  theme_project() + guides(colour = guide_legend(nrow = 2))
ggsave("output/figures/fig4_decision_curve.png", figure_dca, width = 7.5, height = 4.6, dpi = 200, bg = "white")
