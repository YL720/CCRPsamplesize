# Development planning with synthetic predictors. The small simulation
# settings illustrate the workflow. Increase them for a design analysis.
library(CCRPsamplesize)

# 1. Compare three candidate subcohort sizes with the same replicate seeds.
pred <- cc_predictors(type = "normal", n_par = 3)
dev <- cc_dev_size(
  "binary", n_cohort = 5000, n_cases = 500, cstat = 0.75,
  predictors = pred, sizes = c(250, 1000, 2500),
  assurance = 0.80, band = c(0.9, 1.1),
  B = 100, n_target = 5000, seed = 42, cores = 1, verbose = FALSE
)
print(dev$search[, c("m", "assurance", "nonfinite")])
print(dev$sizes[, c("m", "confirm_assurance", "lo95", "hi95")])

# 2. Omit sizes to let the bisection search choose which sizes to evaluate.
# Ask for a separate benchmark with everyone measured.
search <- cc_dev_size(
  "binary", n_cohort = 5000, n_cases = 500, cstat = 0.75,
  predictors = pred, all_measured = TRUE, B = 100, n_target = 5000,
  seed = 42, cores = 1, verbose = FALSE
)
print(search)

# 3. When a pilot is available, resample rows to preserve correlations.
# Here all three predictors are generated from scratch. The first is known
# in the full cohort and can be used to define the sampling strata.
set.seed(42)
pilot <- data.frame(age = rnorm(500, 55, 10), x = rnorm(500), y = rnorm(500))
rows <- cc_predictors(pilot, type = "rows")
stratified_dev <- cc_dev_size(
  "binary", n_cohort = 5000, n_cases = 500, cstat = 0.75,
  predictors = rows, strata = list(column = 1, breaks = c(-Inf, 55, Inf)),
  sizes = c(250, 1000, 2500), B = 100, n_target = 5000,
  seed = 42, cores = 1, verbose = FALSE
)
print(stratified_dev$search[, c("m", "assurance", "nonfinite")])

# 4. For time-to-event studies, a C statistic and an event proportion
# give an approximate Cox-Snell R-squared for full-cohort planning.
print(cc_cstat_to_rsq(cstat = 0.72, n_events = 500, n = 5000))
