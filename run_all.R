# =============================================================================
# run_all.R - Run the whole analysis from start to finish
# =============================================================================
# What I did: Ran each script in order, from a clean environment.
# Why: One command reproduces every table and figure in the README and report.
#   Run from the project folder with:  Rscript run_all.R

dir.create("output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("output/figures", recursive = TRUE, showWarnings = FALSE)

source("R/00_functions.R")
source("R/01_data_preparation.R")
source("R/02_sample_size.R")
source("R/03_model_development.R")
source("R/04_internal_validation.R")
source("R/05_external_validation.R")
source("R/06_decision_curve.R")

writeLines(capture.output(sessionInfo()), "output/session_info.txt")
cat("\nDone: tables are in output/tables and figures in output/figures.\n")
