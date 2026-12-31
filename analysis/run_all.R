# run_all.R
# Runs the whole analysis, from the raw data to every table and figure of the paper.
# How to run: open the project folder in R, then source("analysis/run_all.R")

scripts <- c("01_data.R", "02_coverage.R", "03_models.R", "04_decomposition.R",
             "05_further_sensitivity.R", "06_assumption_checks.R")

for (script in scripts) {
  start <- Sys.time()
  source(here::here("analysis", script), local = new.env())
  minutes <- round(as.numeric(difftime(Sys.time(), start, units = "mins")), 1)
  message(script, " finished in ", minutes, " minutes")
}
