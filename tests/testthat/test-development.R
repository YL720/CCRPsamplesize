ns <- asNamespace("CCRPsamplesize")
pm3 <- function() cc_predictors(type = "marginal", marginals = list(age = c(mean = 52, sd = 10), female = 0.6, diabetes = 0.08))
age4 <- list(column = 1, breaks = c(-Inf, 45, 52, 59, Inf))
# the default search of the binary example, run once and shared by two tests
dev_default <- local({ z <- NULL; function() { if (is.null(z)) z <<- cc_dev_size("binary", n_cohort = 6000, n_cases = 420, cstat = 0.75,
  predictors = cc_predictors(type = "normal", n_par = 3), B = 40, n_target = 6000, lower = 200, seed = 7, verbose = FALSE); z } })

test_that("case-mix input: three levels of knowledge", {
  set.seed(1)
  pilot <- data.frame(age = rnorm(300, 52, 10), female = rbinom(300, 1, 0.6),
                      smoking = factor(sample(c("never", "former", "current"), 300, TRUE, c(.6, .1, .3)), levels = c("never", "former", "current")))
  p1 <- cc_predictors(type = "normal", n_par = 4); expect_equal(p1$p, 4L); expect_equal(dim(p1$gen(10)), c(10L, 4L))
  p3 <- cc_predictors(pilot, "rows"); expect_equal(p3$p, 4L)                      # age, female, two smoking indicators
  X <- p3$gen(50); Xp <- unname(model.matrix(~ ., pilot)[, -1])
  expect_true(all(apply(X, 1, function(r) any(colSums(t(Xp) == r) == 4))))          # every generated row is a pilot row
  p2 <- cc_predictors(pilot, "marginal"); expect_equal(p2$p, 4L)
  set.seed(2); X2 <- p2$gen(20000)
  # each margin on its own (a joint comparison would be dominated by the mean of age)
  expect_equal(mean(X2[, 1]), mean(pilot$age), tolerance = 0.005); expect_equal(sd(X2[, 1]), sd(pilot$age), tolerance = 0.03)
  target <- c(mean(pilot$female), mean(pilot$smoking == "former"), mean(pilot$smoking == "current"))
  expect_true(all(abs(colMeans(X2[, 2:4]) - target) < 0.012))
  expect_true(all(X2[, 2:4] %in% c(0, 1))); expect_true(all(X2[, 3] + X2[, 4] <= 1))   # one smoking category per person
  expect_lt(abs(cor(X2[, 1], X2[, 2])), 0.03)                                        # generated independently
  pm <- cc_predictors(type = "marginal", marginals = list(age = c(mean = 52, sd = 10), female = 0.6, smoking = c(never = .6, former = .1, current = .3)))
  expect_equal(pm$p, 4L); set.seed(3); X3 <- pm$gen(20000)
  expect_true(all(abs(colMeans(X3[, 2:4]) - c(0.6, 0.1, 0.3)) < 0.012)); expect_equal(sd(X3[, 1]), 10, tolerance = 0.03)
  expect_error(cc_predictors(type = "normal"), "n_par"); expect_error(cc_predictors(type = "rows"), "pilot")
  expect_output(print(p3), "pilot study of 300")
})

test_that("case-mix input: what would make every fit fail is refused", {
  set.seed(1)
  pilot <- data.frame(age = rnorm(200, 52, 10), smoking = factor(sample(c("never", "current"), 200, TRUE), levels = c("never", "current", "unknown")))
  expect_equal(cc_predictors(pilot, "rows")$p, 2L); expect_equal(cc_predictors(pilot, "marginal")$p, 2L)     # the unused level is dropped
  expect_error(cc_predictors(transform(pilot, k = 1), "rows"), "constant")
  expect_error(cc_predictors(transform(pilot, k = 1), "marginal"), "constant")
  expect_error(cc_predictors(transform(pilot, k = factor("a")), "rows"), "constant")
  expect_error(cc_predictors(type = "marginal", marginals = list(a = c(mean = 1, sd = 0))), "positive")
  expect_error(cc_predictors(type = "marginal", marginals = list(a = c(x = 0.5, y = 0.5, z = 0))), "positive category frequencies")
  expect_error(cc_predictors(type = "marginal", marginals = list(a = 1)), "strictly between 0 and 1")
})

test_that("reading rules: first passing is the smallest evaluated size reaching the target", {
  ms <- c(500, 1000, 2000, 4000); SL <- cbind(rep(c(1, 2), c(60, 40)), rep(c(1, 2), c(75, 25)), rep(c(1, 2), c(82, 18)), rep(c(1, 2), c(90, 10)))
  As <- colMeans(SL >= 0.9 & SL <= 1.1)
  r <- ns$.dev_rules(ms, As, SL, 0.80, 100L, 100L, 10000L, c(0.9, 1.1), 1L, all = TRUE)
  expect_equal(unname(r$rule_m["first_passing"]), 2000)
  expect_gt(r$rule_m[["interpolation"]], 1000); expect_lte(r$rule_m[["interpolation"]], 2000)
  expect_true(is.na(ns$.dev_rules(ms, As, SL, 0.95, 100L, 100L, 10000L, c(0.9, 1.1), 1L, all = FALSE)$rule_m[["first_passing"]]))
})

test_that("a development draw: stratum sizes by largest remainders; all, or a fixed number, of the outside cases", {
  set.seed(3); Nc <- 3000L; code <- sample(1:3, Nc, TRUE, c(.5, .3, .2)); is_case <- rbinom(Nc, 1, 0.1) == 1; Nh <- tabulate(code, 3)
  set.seed(9); d <- ns$.dev_draw(code, is_case, 400L, 3L, 1, Nc)
  expect_equal(length(unique(d$sub)), 400L); expect_identical(tabulate(code[d$sub], 3), ns$alloc_strata(400, Nh / Nc))
  expect_setequal(d$cs, which(is_case)); expect_identical(d$Dh, tabulate(code[is_case], 3)); expect_identical(d$N0h, Nh - d$Dh)
  expect_identical(d$n0h, tabulate(code[d$sub[!is_case[d$sub]]], 3)); expect_identical(d$dh, d$Dh)
  set.seed(9); h <- ns$.dev_draw(code, is_case, 400L, 3L, 0.5, Nc)
  expect_identical(h$sub, d$sub)                                                      # the same subcohort; then the outside cases are sampled
  inside <- intersect(which(is_case), h$sub); outside <- setdiff(which(is_case), h$sub)
  expect_true(all(inside %in% h$cs)); expect_equal(sum(outside %in% h$cs), round(0.5 * length(outside)))
  expect_true(all(h$cs %in% which(is_case))); expect_identical(h$dh, tabulate(code[h$cs], 3))
  one <- ns$.dev_draw(rep(1L, Nc), is_case, Nc, 1L, 0.5, Nc)                         # everyone in the subcohort: every case is measured
  expect_setequal(one$cs, which(is_case)); expect_equal(one$n0h, sum(!is_case))
})

test_that("development size, binary outcome: runs, is reproducible and does not depend on the number of workers", {
  skip_on_cran()
  pr <- cc_predictors(type = "normal", n_par = 3); d <- dev_default()
  expect_s3_class(d, "cc_dev_size"); expect_equal(d$reference$cstat, 0.75, tolerance = 2e-3)
  expect_true(all(diff(d$search$m) > 0)); expect_true(all(d$search$assurance >= 0 & d$search$assurance <= 1))
  expect_true(all(d$search$m >= 200 & d$search$m <= 6000)); expect_equal(d$search$nonfinite, rep(0, nrow(d$search)))
  if (!is.na(d$n_subcohort)) { expect_equal(d$n_subcohort, min(d$search$m[d$search$assurance >= 0.80]))
    expect_true(is.finite(d$sizes$confirm_assurance[1])) } else expect_true(6000 %in% d$search$m)
  again <- cc_dev_size("binary", n_cohort = 6000, n_cases = 420, cstat = 0.75, predictors = pr, B = 40, n_target = 6000, lower = 200,
                       seed = 7, verbose = FALSE)
  expect_identical(again$search, d$search); expect_identical(again$sizes, d$sizes)
  two <- cc_dev_size("binary", n_cohort = 6000, n_cases = 420, cstat = 0.75, predictors = pr, B = 40, n_target = 6000, lower = 200,
                     seed = 7, cores = 2, verbose = FALSE)
  expect_identical(two$search, d$search); expect_output(print(d), "development sizing")
})

test_that("other readings of the same search, and the assurance with every cohort member measured", {
  skip_on_cran()
  pr <- cc_predictors(type = "normal", n_par = 3); d <- dev_default()
  da <- cc_dev_size("binary", n_cohort = 6000, n_cases = 420, cstat = 0.75, predictors = pr, B = 40, n_target = 6000, lower = 200,
                    seed = 7, rules = "all", all_measured = TRUE, verbose = FALSE)
  expect_identical(da$search, d$search); expect_identical(da$sizes[1, ], d$sizes[1, ])          # the search and its first reading are unchanged
  expect_identical(da$sizes$rule, c("first_passing", "interpolation", "margin"))
  below <- d$search$m[d$search$m < d$n_subcohort & d$search$assurance < 0.80]
  expect_lte(da$sizes$m[2], da$sizes$m[1]); expect_gt(da$sizes$m[2], max(below))                 # interpolated between the bracketing sizes
  fin <- is.finite(da$sizes$m); expect_true(all(is.finite(da$sizes$confirm_assurance[fin])))
  expect_true(all(da$sizes$lo95[fin] <= da$sizes$confirm_assurance[fin] & da$sizes$confirm_assurance[fin] <= da$sizes$hi95[fin]))
  # everyone measured: the same replicates as a search at that size
  expect_false(6000 %in% d$search$m); expect_true(is.na(d$assurance_all_measured)); expect_length(da$slopes_all_measured, 40L)
  w <- cc_dev_size("binary", n_cohort = 6000, n_cases = 420, cstat = 0.75, predictors = pr, B = 40, n_target = 6000, sizes = 6000,
                   confirm = FALSE, seed = 7, verbose = FALSE)
  expect_identical(da$assurance_all_measured, w$search$assurance); expect_identical(da$slopes_all_measured, w$slopes[[1]])
  expect_gte(da$assurance_all_measured, max(d$search$assurance) - 0.1)
  expect_output(print(da), "other readings of the same search"); expect_output(print(da), "every cohort member measured")
})

test_that("given sizes are evaluated without a search; everyone measured is the largest sample", {
  skip_on_cran()
  pr <- cc_predictors(type = "normal", n_par = 3)
  d <- cc_dev_size("binary", n_cohort = 5000, n_cases = 400, cstat = 0.75, predictors = pr, B = 30, n_target = 5000, sizes = c(300, 5000),
                   confirm = FALSE, seed = 3, verbose = FALSE)
  expect_equal(d$search$m, c(300, 5000)); expect_equal(d$assurance_all_measured, d$search$assurance[2])
  expect_equal(d$search$mean_sampled_cases[1], d$search$mean_sampled_cases[2])     # all cases are measured at every size
  expect_lte(d$search$sd_slope[2], d$search$sd_slope[1]); expect_true(d$given_sizes)
  expect_output(print(d), "given sizes:")
  if (is.na(d$n_subcohort)) expect_output(print(d), "none of the given sizes") else expect_output(print(d), "smallest given size reaching the target")
})

test_that("with every cohort member measured the three designs give the same fits", {
  skip_on_cran()
  run <- function(...) cc_dev_size("binary", n_cohort = 4000, n_cases = 320, cstat = 0.72, predictors = pm3(), B = 12, n_target = 4000,
                                   sizes = 4000, confirm = FALSE, seed = 5, verbose = FALSE, ...)
  a0 <- run(); a1 <- run(strata = age4); a2 <- run(case_frac = 0.5)
  expect_true(all(is.finite(a0$slopes[[1]])))
  expect_equal(a1$slopes[[1]], a0$slopes[[1]], tolerance = 1e-8); expect_equal(a2$slopes[[1]], a0$slopes[[1]], tolerance = 1e-8)
})

test_that("stratified and generalised designs: what is sampled in each replicate", {
  skip_on_cran()
  run <- function(...) cc_dev_size("binary", n_cohort = 5000, n_cases = 400, cstat = 0.72, predictors = pm3(), B = 20, n_target = 5000,
                                   sizes = 600, confirm = FALSE, seed = 5, verbose = FALSE, ...)
  s <- run(strata = age4); ds <- s$diagnostics[[1]]
  expect_equal(s$n_strata, 4L); expect_true(all(is.finite(ds[, "slope"])))
  expect_true(all(ds[, "d_sampled"] == ds[, "cases"]))                               # all cases measured
  expect_true(all(ds[, "n0_sub"] < 600 & ds[, "n0_sub"] > 600 - ds[, "cases"]))      # the subcohort of 600 holds some of the cases
  expect_true(all(ds[, "min_n0h"] >= 60))                                            # every age band is represented (about a quarter each)
  g <- run(case_frac = 0.5); dg <- g$diagnostics[[1]]
  expect_identical(dg[, "cases"], ds[, "cases"])                                     # the same cohorts: the design does not enter their generation
  inside <- 600 - dg[, "n0_sub"]                                                     # cases that the subcohort happens to contain
  expect_equal(dg[, "d_sampled"], inside + round(0.5 * (dg[, "cases"] - inside)))    # these, and a fixed half of the cases outside it
  expect_equal(g$case_frac, 0.5); expect_output(print(g), "0.5 of the cases outside the subcohort measured")
})

test_that("a time-to-event outcome runs, also with a single predictor parameter", {
  skip_on_cran()
  set.seed(11); cens <- pmin(runif(2000, 4, 9), 8)
  t <- cc_dev_size("tte", n_cohort = 4000, n_cases = 320, cstat = 0.72, predictors = pm3(), censoring = cens, t0 = 5,
                   B = 20, n_target = 4000, sizes = c(800), confirm = FALSE, seed = 5, verbose = FALSE)
  expect_equal(t$reference$cstat, 0.72, tolerance = 5e-3); expect_equal(t$search$nonfinite, 0)
  expect_equal(t$search$mean_sampled_cases, 320, tolerance = 0.1)     # the scale of the event times reproduces the anticipated number of cases
  expect_equal(t$search$mean_slope, 1, tolerance = 0.1); expect_equal(t$shape, 1)
  t1 <- cc_dev_size("tte", n_cohort = 4000, n_cases = 320, cstat = 0.70, predictors = cc_predictors(type = "normal", n_par = 1),
                    censoring = cens, t0 = 5, B = 12, n_target = 4000, sizes = c(800), confirm = FALSE, seed = 5, verbose = FALSE)
  expect_equal(t1$search$nonfinite, 0); expect_equal(t1$search$mean_slope, 1, tolerance = 0.1)
})

test_that("inputs that do not fit together are refused", {
  f <- function(...) cc_dev_size(n_cohort = 5000, n_cases = 400, cstat = 0.72, predictors = pm3(), ...)
  expect_error(f("binary", t0 = 5), "time-to-event"); expect_error(f("binary", shape = 1.5), "time-to-event")
  expect_error(f(censoring = 1:10, t0 = 5), "time-to-event")                         # `outcome` left at its default
  expect_error(f("tte"), "t0")
  expect_error(f("binary", strata = list(column = 1, breaks = c(30, 45, 60, 80))), "-Inf and Inf")
  expect_error(f("binary", strata = list(column = 7, breaks = c(-Inf, 45, Inf))), "invalid `strata`")
  expect_error(cc_dev_size("binary", n_cohort = 5000, n_cases = 400, cstat = 0.72, predictors = cc_predictors(type = "normal", n_par = 3),
                           strata = list(column = 1, breaks = c(-Inf, 0, Inf))), "stratification")
  expect_error(f("binary", ratio = 1.2), "unused argument")                          # the stopping ratio of the search is fixed at 1.1
})
