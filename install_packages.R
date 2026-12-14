# =============================================================================
# install_packages.R - Install the R packages this project needs
# =============================================================================
# What I did: Listed every package used, and installed any that are missing.
# Why: Anyone cloning the repository can set up their R in one step.

needed <- c("survival", "rms", "Hmisc", "mice", "ggplot2", "patchwork", "scales",
            "polspline", "testthat", "rmarkdown", "knitr")
missing <- needed[!needed %in% rownames(installed.packages())]
if (length(missing) > 0) install.packages(missing, repos = "https://cloud.r-project.org")

# How I checked the results: every package loads without error.
invisible(lapply(needed, library, character.only = TRUE))
cat("All packages installed.\n")
