# External validation with entirely synthetic inputs.
# Run after installing CCRPsamplesize. Small K and B keep this example quick.
library(CCRPsamplesize)

# 1. Suppose a cohort of 10,000 includes 1,000 cases. Only the model's
# anticipated C statistic is available. Compare two sampling strategies.
ref <- cc_ref_cohort(
  "binary", N = 10000, n_cases = 1000, cstat = 0.75, K = 5, seed = 42
)
widths <- c(oe = 0.20, slope = 0.20, cstat = 0.10, snb = 0.20)
classic <- cc_val_size(ref, ci_width = widths)
partial <- cc_val_size(ref, ci_width = widths, case_frac = 0.5)
comparison <- data.frame(
  metric = classic$metrics$metric,
  width = classic$metrics$target_width,
  all_outside_cases = classic$metrics$n_subcohort,
  half_outside_cases = partial$metrics$n_subcohort
)
print(comparison, row.names = FALSE)

# For a simple random subcohort of size m, the expected number of cases
# already in it is m * D / N. Only outside cases add to the assay count.
m <- with(classic$metrics, n_subcohort[metric == "slope"])
expected_assays <- m + sum(ref$Dh) * (1 - m / ref$N)
print(c(subcohort = m, expected_assays = expected_assays))

# 2. Higher precision may be unattainable even if everyone is measured.
strict <- cc_val_size(ref, ci_width = c(slope = 0.10))
print(strict$metrics[, c("target_width", "width_all_measured", "feasible")])

# 3. Use named counts to match each stratum regardless of factor order.
stratified <- cc_ref_cohort(
  "binary", cstat = 0.75, strata = rep(c("low", "high"), c(6000, 4000)),
  n_cases = c(low = 300, high = 700), K = 5, seed = 42
)
by_group <- cc_val_size(stratified, ci_width = c(slope = 0.20))
print(by_group$allocation)

# 4. Estimate how often a study meets its width target. Check status before
# using a crossing and round a fractional planning size up to a whole person.
sim <- cc_val_sim(
  ref, ci_width = c(slope = 0.20), prob = 0.80, B = 50, nboot = 100,
  seed = 7, cores = 1, verbose = FALSE
)
print(sim$sizes[, c("m_closed", "m_mean", "m_prob", "status")])
if (sim$sizes$status == "reached") {
  print(c(planning_size = ceiling(sim$sizes$m_prob)))
}
print(sim$points[, c("m", "share_within_target", "interval_unavailable")])

# 5. Time-to-event example. Scores are on the complementary log-log scale.
# A 10% risk at five years can coexist with fewer observed events as some
# participants leave the study before year five.
set.seed(12)
lp_dev <- rnorm(2000, -2.8, 0.9)
follow_up <- runif(3000, 3, 7)
tte <- cc_ref_cohort(
  "tte", lp_dev = lp_dev, N = 10000, n_cases = 900, risk = 0.10,
  t0 = 5, censoring = follow_up, K = 5, seed = 12
)
print(cc_val_size(tte))
