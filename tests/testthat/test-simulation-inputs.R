ns <- asNamespace("CCRPsamplesize")

test_that("one censoring time means fixed follow-up throughout the simulation", {
  expect_equal(ns$.draw_censoring(10, 25L), rep(10, 25L))
  expect_equal(ns$.draw_censoring(2.5, 25L), rep(2.5, 25L))
  set.seed(13)
  observed <- ns$.draw_censoring(c(4, 6, 9), 50L)
  set.seed(13)
  expect_identical(observed, sample(c(4, 6, 9), 50L, replace = TRUE))

  reference <- function(times) {
    cc_ref_cohort("tte", N = 1500, n_cases = 150, cstat = 0.72, t0 = 10,
                  risk = 0.10, censoring = times, K = 2, seed = 12)
  }
  fixed <- reference(10)
  repeated <- reference(c(10, 10))
  expect_equal(fixed$Vfull, repeated$Vfull)
  expect_equal(fixed$parts, repeated$parts)
  full <- function(x) cc_val_fullcohort(x, B = 4, seed = 4, verbose = FALSE)$draws
  expect_equal(full(fixed), full(repeated))
  expect_length(ls(ns$.full_state, all.names = TRUE), 0L)

  sim <- function(x) {
    cc_val_sim(x, ci_width = c(slope = 0.5), B = 6, nboot = 0, prob = 0.8,
               factors = c(0.8, 1, 1.4, 2), extend = numeric(0), seed = 4,
               keep_draws = TRUE, verbose = FALSE)$draws$main
  }
  expect_equal(sim(fixed), sim(repeated))
  expect_length(ls(ns$.sim_state, all.names = TRUE), 0L)

  develop <- function(times) {
    cc_dev_size("tte", n_cohort = 1500, n_cases = 150, cstat = 0.72,
                predictors = cc_predictors(type = "normal", n_par = 2),
                t0 = 10, censoring = times, B = 6, n_target = 1500,
                sizes = 750, confirm = FALSE, seed = 12, verbose = FALSE)
  }
  expect_equal(develop(10)$slopes, develop(c(10, 10))$slopes)
  expect_length(ls(ns$.dev_state, all.names = TRUE), 0L)
})

test_that("generators capture only the data needed to generate predictors", {
  pilot <- data.frame(x = 1:10, z = rep(0:1, 5))
  marginal <- cc_predictors(pilot, type = "marginal")
  rows <- cc_predictors(pilot, type = "rows")
  normal <- cc_predictors(type = "normal", n_par = 2)
  expect_identical(ls(environment(marginal$gen), all.names = TRUE), "spec")
  expect_identical(ls(environment(rows$gen), all.names = TRUE), "Xp")
  expect_identical(ls(environment(normal$gen), all.names = TRUE), "p")
  expect_equal(dim(unserialize(serialize(marginal, NULL))$gen(8)), c(8L, 2L))
})

test_that("the size search stops between consecutive integers", {
  ev <- ns$bisect_run(2L, 50L, 0.80, function(m) list(m = m, A = 1))
  expect_equal(min(vapply(ev, function(x) x$m, integer(1))), 3L)
})

test_that("simulation grids are ordered before interpolation", {
  ref <- cc_ref_cohort("binary", N = 2000, n_cases = 200, cstat = 0.75, K = 2)
  simulate_grid <- function(x, extend = numeric(0)) {
    cc_val_sim(ref, ci_width = c(slope = 0.45), B = 8, nboot = 0, prob = 0.8,
               factors = x, extend = extend, seed = 7, verbose = FALSE)
  }
  grid <- c(0.6, 0.8, 1, 1.5, 2)
  expect_identical(simulate_grid(c(rev(grid), 1))$points, simulate_grid(grid)$points)
  expect_error(simulate_grid(numeric(0)), "factors")
  expect_error(simulate_grid(grid, -1), "extend")
})
