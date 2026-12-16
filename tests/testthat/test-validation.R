ns <- asNamespace("CCRPsamplesize")
set.seed(101)
lp_dev <- rnorm(4000, -3, 0.9)
ref_b <- cc_ref_cohort("binary", lp_dev = lp_dev, N = 12000, n_cases = 700, K = 4, seed = 21)
# a cohort with two strata; development study with the same strata
st2 <- rep(c("young", "old"), c(7000, 5000)); sd2 <- rep(c("young", "old"), c(2500, 1500))
set.seed(102); lpd2 <- c(rnorm(2500, -3.4, 0.8), rnorm(1500, -2.6, 0.8))
set.seed(7); cens <- pmin(runif(3000, 6, 14), 12); lp_tte <- rnorm(3000, -3, 0.8)

test_that("reference cohort (binary) matches its inputs and is reproducible", {
  expect_s3_class(ref_b, "cc_ref_cohort")
  expect_equal(sum(ref_b$risk), 700, tolerance = 1e-3); expect_equal(ref_b$pt, 700 / 12000)
  expect_equal(unname(ref_b$truth[c("oe", "slope")]), c(0, 1))
  expect_true(all(ref_b$Vfull > 0)); expect_true(all(ref_b$lp %in% lp_dev))
  again <- cc_ref_cohort("binary", lp_dev = lp_dev, N = 12000, n_cases = 700, K = 4, seed = 21)
  expect_identical(again$lp, ref_b$lp); expect_identical(again$parts, ref_b$parts); expect_identical(again$Vfull, ref_b$Vfull)
  expect_output(print(ref_b), "Reference cohort")
})

test_that("an assumed calibration slope other than 1 changes the outcomes, not the model", {
  r9 <- cc_ref_cohort("binary", lp_dev = lp_dev, N = 12000, n_cases = 700, slope = 0.9, K = 4, seed = 21)
  expect_identical(r9$lp, ref_b$lp); expect_identical(r9$risk, ref_b$risk)
  expect_equal(unname(r9$truth["slope"]), 0.9); expect_equal(unname(r9$truth["oe"]), 0, tolerance = 1e-8)
  expect_lt(r9$truth[["cstat"]], ref_b$truth[["cstat"]])
})

test_that("C-only input reproduces the supplied C statistic", {
  rc <- cc_ref_cohort("binary", cstat = 0.75, N = 12000, n_cases = 700, K = 3, seed = 21)
  expect_equal(rc$truth[["cstat"]], 0.75, tolerance = 2e-4); expect_equal(sum(rc$risk), 700, tolerance = 1e-3)
  expect_error(cc_ref_cohort("binary", lp_dev = lp_dev, cstat = 0.75, N = 12000, n_cases = 700), "exactly one")
})

test_that("C-only input with strata reproduces the C statistic and the stratum outcome proportions or risks", {
  rc <- cc_ref_cohort("binary", cstat = 0.75, strata = st2, n_cases = c(old = 450, young = 250), K = 3, seed = 21)
  expect_equal(rc$truth[["cstat"]], 0.75, tolerance = 2e-4)
  expect_equal(as.numeric(tapply(rc$risk, st2, sum)[c("old", "young")]), c(450, 250), tolerance = 1e-3)
  risk_all <- (5000 * 0.09 + 7000 * 0.04) / 12000
  rt <- cc_ref_cohort("tte", cstat = 0.72, strata = st2, n_cases = c(old = 380, young = 250), risk = risk_all,
                      risk_by_stratum = c(young = 0.04, old = 0.09), censoring = cens, t0 = 10, K = 3, seed = 21)
  expect_equal(sd(rt$lp), (5.50 * 0.22 + 10.26 * 0.22^3) / sqrt(8 / pi), tolerance = 1e-4)     # Royston's D from C, as a standard deviation
  expect_equal(as.numeric(tapply(rt$risk, st2, mean)[c("old", "young")]), c(0.09, 0.04), tolerance = 1e-3)
  expect_equal(mean(rt$risk), risk_all, tolerance = 1e-6)
  expect_warning(cc_ref_cohort("tte", cstat = 0.72, strata = st2, n_cases = c(old = 380, young = 250), risk = 630 / 12000,
                               risk_by_stratum = c(young = 0.08, old = 0.12), censoring = cens, t0 = 10, K = 2, seed = 21), "risk_by_stratum")
  expect_error(cc_ref_cohort("tte", cstat = 0.72, strata = st2, n_cases = c(old = 380, young = 250), risk = risk_all, censoring = cens, t0 = 10),
               "risk_by_stratum")
})

test_that("stratified reference cohort resamples within strata", {
  r <- cc_ref_cohort("binary", lp_dev = lpd2, strata_dev = sd2, strata = st2, n_cases = c(old = 450, young = 250), K = 3, seed = 5)
  expect_identical(r$levels, c("old", "young")); expect_equal(r$H, 2L)
  expect_true(all(r$lp[st2 == "old"] %in% lpd2[sd2 == "old"])); expect_true(all(r$lp[st2 == "young"] %in% lpd2[sd2 == "young"]))
  expect_error(cc_ref_cohort("binary", lp_dev = lpd2, strata = st2, n_cases = c(450, 250)), "strata_dev")
  expect_error(cc_ref_cohort("binary", lp_dev = lpd2, strata_dev = sd2, strata = st2, n_cases = 700), "one entry per stratum")
})

test_that("per-stratum inputs are taken in the order of the levels, or matched to them by name", {
  mk <- function(n_cases, alloc) cc_ref_cohort("binary", lp_dev = lpd2, strata_dev = sd2, strata = st2, n_cases = n_cases, alloc = alloc, K = 3, seed = 5)
  r <- mk(c(old = 450, young = 250), c(old = 0.95, young = 0.05))
  expect_equal(r$Dh, c(450, 250)); expect_equal(r$spec$shares, c(0.95, 0.05)); expect_identical(r$spec$Nh, c(5000L, 7000L))
  r2 <- mk(c(young = 250, old = 450), c(young = 0.05, old = 0.95))                    # named, in the other order
  expect_identical(r2$Dh, r$Dh); expect_identical(r2$spec, r$spec); expect_identical(r2$parts, r$parts); expect_identical(r2$Vfull, r$Vfull)
  r3 <- mk(c(450, 250), c(0.95, 0.05))                                                 # unnamed, in the order of the levels
  expect_identical(r3$spec, r$spec); expect_identical(r3$parts, r$parts)
  expect_error(mk(c(a = 450, b = 250), "proportional"), "levels of `strata`")
  expect_error(mk(c(old = 5450, young = 250), "proportional"), "exceeds the size of a stratum")
  expect_error(mk(c(old = 450, young = 250), c(0.95, 0.05, 0.1)), "one finite entry per stratum")
})

test_that("inputs that do not fit together are refused or flagged", {
  expect_error(cc_ref_cohort("binary", lp_dev = lp_dev, N = 12000, n_cases = 700, risk = 0.06), "time-to-event")
  expect_error(cc_ref_cohort(lp_dev = lp_dev, N = 12000, n_cases = 700, t0 = 10), "time-to-event")          # `outcome` left at its default
  expect_error(cc_ref_cohort("binary", lp_dev = lp_dev, N = 12000, n_cases = 700, K = 2.5), "positive integer")
  expect_warning(cc_ref_cohort("tte", lp_dev = lp_tte, N = 6000, n_cases = 900, risk = 0.06, censoring = cens, t0 = 10, K = 2, seed = 9),
                 "differs by more than a quarter")
})

test_that("closed form: smallest size that meets the target, per measure", {
  v <- cc_val_size(ref_b, min_count_probability = 0)
  expect_s3_class(v, "cc_val_size"); expect_identical(v$metrics$metric, c("oe", "slope", "cstat", "snb"))
  for (i in which(v$metrics$feasible)) { k <- v$metrics$metric[i]; m <- v$metrics$n_subcohort[i]; tv <- (v$metrics$target_width[i] / 3.92)^2
    tot <- function(m) ref_b$Vfull[[k]] + ns$ccg_variance(ref_b$parts, ref_b$spec, m, 1)$total[[k]]
    expect_lte(tot(m), tv + 1e-14); if (m > 1) expect_gt(tot(m - 1), tv) }
  wide <- cc_val_size(ref_b, ci_width = 1.5 * c(oe = .2, slope = .2, cstat = .1, snb = .2), min_count_probability = 0)
  expect_true(all(wide$metrics$n_subcohort <= v$metrics$n_subcohort, na.rm = TRUE))
  half <- cc_val_size(ref_b, case_frac = 0.5, min_count_probability = 0)
  ok <- v$metrics$feasible & half$metrics$feasible
  expect_true(all(half$metrics$n_subcohort[ok] >= v$metrics$n_subcohort[ok]))
  expect_equal(v$metrics$full_share_of_target, v$metrics$V_full / (v$metrics$target_width / 3.92)^2)
  expect_output(print(v), "closed form")
})

test_that("a target below the full-cohort width is reported as not attainable", {
  v <- cc_val_size(ref_b, ci_width = c(slope = 0.01))
  expect_false(v$metrics$feasible); expect_true(is.na(v$metrics$n_subcohort)); expect_gt(v$metrics$width_all_measured, 0.01)
  expect_output(print(v), "not attained with any subcohort")
  expect_error(cc_val_size(ref_b, ci_width = c(0.2, 0.1)), "named")
})

test_that("allocation shares that exhaust a stratum cap the subcohort; a target not met at the cap is reported with the width there", {
  r <- cc_ref_cohort("binary", lp_dev = lpd2, strata_dev = sd2, strata = st2, n_cases = c(old = 450, young = 250), alloc = c(old = 0.95, young = 0.05),
                     K = 3, seed = 5)
  expect_equal(r$spec$m_cap, 5263)                                                     # the 5,000 older members are 95% of at most 5,263
  wall <- 3.92 * sqrt(r$Vfull[["slope"]])
  v <- cc_val_size(r, ci_width = c(slope = 1.02 * wall, cstat = 0.10))
  expect_identical(v$metrics$feasible, c(FALSE, TRUE)); expect_lt(v$metrics$full_share_of_target[1], 1)       # the whole cohort would be enough
  expect_gt(v$metrics$width_at_cap[1], v$metrics$target_width[1]); expect_equal(v$m_cap, 5263)
  expect_equal(unname(v$allocation["cstat", ]), ns$ccg_alloc(v$metrics$n_subcohort[2], r$spec$shares))
  expect_equal(colnames(v$allocation), c("old", "young")); expect_output(print(v), "largest admissible subcohort")
})

test_that("with one stratum the classic sampling term has the form (N/m - 1) G", {
  N <- ref_b$N
  v1 <- ns$ccg_variance(ref_b$parts, ref_b$spec, 500, 1)$total; v2 <- ns$ccg_variance(ref_b$parts, ref_b$spec, 2000, 1)$total
  expect_equal(unname(v1 / v2), rep((N / 500 - 1) / (N / 2000 - 1), 4), tolerance = 1e-10)
  expect_equal(unname(ns$ccg_variance(ref_b$parts, ref_b$spec, N, 1)$total), rep(0, 4))
})

test_that("time-to-event reference cohort and closed form run and are coherent", {
  r <- cc_ref_cohort("tte", lp_dev = lp_tte, N = 6000, n_cases = 330, risk = 0.06, censoring = cens, t0 = 10, K = 3, seed = 9)
  expect_equal(mean(r$risk), 0.06, tolerance = 1e-4); expect_true(all(r$q <= r$risk + 1e-12)); expect_identical(r$gen_lp, r$lp)
  expect_equal(unname(r$truth[c("oe", "slope")]), c(0, 1)); expect_true(all(r$Vfull > 0))
  v <- cc_val_size(r); expect_equal(nrow(v$metrics), 4L)
  expect_error(cc_ref_cohort("tte", lp_dev = rnorm(100), N = 6000, n_cases = 330, censoring = cens, t0 = 10), "risk")
})

test_that("simulation route: widths near the closed form, reproducible, and independent of the number of workers", {
  skip_on_cran()
  run <- function(...) cc_val_sim(ref_b, ci_width = c(cstat = 0.10, snb = 0.20), B = 60, factors = c(.5, .8, 1, 1.5, 2), extend = numeric(0),
                                  nboot = 50, seed = 3, verbose = FALSE, ...)
  sim <- run()
  expect_s3_class(sim, "cc_val_sim"); expect_equal(nrow(sim$sizes), 4L)          # two measures x two probabilities
  p1 <- sim$points[sim$points$m == sim$points$m_closed, ]
  expect_equal(p1$mean_ci_width, p1$width_closed, tolerance = 0.15)               # each sample's own interval against the closed form
  expect_true(all(sim$points$unusable_draws == 0))
  expect_true(all(sim$sizes$m_prob >= sim$sizes$m_mean, na.rm = TRUE))             # a probability of 0.8 or 0.9 needs at least the mean-width size
  expect_identical(run()$sizes, sim$sizes)
  expect_identical(run(cores = 2)$sizes, sim$sizes); expect_output(print(sim), "simulation route")
})

test_that("simulation route: a probability target beyond the first set of sizes is found in the second set", {
  skip_on_cran()
  sim <- cc_val_sim(ref_b, ci_width = c(cstat = 0.10), B = 60, prob = 0.90, factors = c(.5, .65, .8, .9, 1), extend = c(1.25, 1.5, 2, 3),
                    nboot = 30, seed = 3, verbose = FALSE)
  z <- sim$sizes
  expect_identical(z$status_main_sizes_only, "beyond simulated sizes"); expect_identical(z$status, "reached"); expect_identical(z$rule, "near6")
  ex <- sim$jobs[sim$jobs$source == "extra", ]
  expect_identical(ex$seed_job, 301:304); expect_equal(ex$m, round(z$m_closed * c(1.25, 1.5, 2, 3)))    # numbered from 301: their sampling seeds
  p <- sim$points; lo <- max(p$m[p$q90_ci_width > 0.10]); hi <- min(p$m[p$q90_ci_width <= 0.10])
  expect_gt(z$m_prob, lo); expect_lte(z$m_prob, hi)                                # between the sizes whose 0.90 quantiles bracket the target
  expect_gt(z$m_prob, z$m_closed); expect_equal(z$n_sizes, 9L); expect_equal(z$n_sizes_main, 5L)
})

test_that("only_case_frac reproduces the corresponding part of the complete run", {
  skip_on_cran()
  run <- function(...) cc_val_sim(ref_b, ci_width = c(cstat = 0.10), case_frac = c(1, 0.5), B = 40, factors = c(.5, .8, 1, 1.5, 2),
                                  extend = numeric(0), nboot = 20, seed = 3, verbose = FALSE, ...)
  full <- run(); only <- run(only_case_frac = 0.5)
  a <- full$sizes[full$sizes$cf == 0.5, ]; rownames(a) <- NULL; b <- only$sizes; rownames(b) <- NULL; expect_identical(b, a)
  pa <- full$points[full$points$cf == 0.5, ]; rownames(pa) <- NULL; pb <- only$points; rownames(pb) <- NULL; expect_identical(pb, pa)
  expect_identical(only$jobs$seed_job[only$jobs$run], 6:10)                        # the numbering, and so the seeds, of the complete layout
  expect_gt(a$m_closed[1], full$sizes$m_closed[full$sizes$cf == 1][1])             # half of the outside cases: more subcohort members
})

test_that("a measure whose closed form is not attainable is simulated around `centre`, by default up to the whole cohort", {
  skip_on_cran()
  w <- c(slope = 0.05, cstat = 0.10); expect_identical(cc_val_size(ref_b, ci_width = w)$metrics$feasible, c(FALSE, TRUE))
  s <- cc_val_sim(ref_b, ci_width = w, B = 20, factors = c(.5, .8, 1, 1.5, 2), extend = numeric(0), nboot = 0,
                  centre = data.frame(case_frac = 1, metric = "slope", m = 1000), seed = 3, verbose = FALSE)
  js <- s$jobs[s$jobs$metric == "slope", ]
  expect_equal(js$m, c(500, 800, 1000, 1500, 2000)); expect_true(all(is.na(js$m_closed)))
  expect_true(all(s$sizes$status[s$sizes$metric == "slope"] == "not reachable"))   # the full-cohort part alone exceeds the target
  expect_true(all(s$sizes$status[s$sizes$metric == "cstat"] == "reached"))
  d <- cc_val_sim(ref_b, ci_width = c(slope = 0.05), B = 20, factors = c(.5, .8, 1, 1.5, 2), extend = numeric(0), nboot = 0, seed = 3, verbose = FALSE)
  expect_equal(max(d$jobs$m), ref_b$N); expect_true(all(d$sizes$status == "not reachable"))
  expect_error(cc_val_sim(ref_b, ci_width = c(cstat = 0.10), centre = data.frame(case_frac = 1, metric = "slope", m = 1000), B = 5, verbose = FALSE),
               "every row of `centre`")
  expect_error(cc_val_sim(ref_b, ci_width = list(a = c(cstat = .10), b = c(cstat = .15)), centre = data.frame(case_frac = 1, metric = "cstat", m = 1000),
                          B = 5, verbose = FALSE), "tier")
})

test_that("status of a probability target, on constructed widths", {
  # widths wd(m) with 5% multiplicative noise; full-cohort part of constant width vf_w
  mk <- function(wd, vf_w = 0.005, m = c(100, 200, 400, 800, 1600), R = 40, tw = 0.1, mcl = 400) {
    set.seed(1); nj <- length(m)
    jobs <- data.frame(tier = "target", cf = 1, metric = "cstat", m_closed = mcl, factor = m / mcl, m = m, width_target = tw, m_centre = mcl,
                       source = "main", seed_job = seq_len(nj), run = TRUE, truth = 0.75, width_closed = NA_real_, stringsAsFactors = FALSE)
    W <- sapply(m, function(mm) wd(mm) * exp(rnorm(R, 0, 0.05)))
    vf <- matrix((vf_w / 3.92)^2, R, nj); vd <- (W / 3.92)^2 - vf; z <- matrix(0L, R, nj)
    list(jobs = jobs, r = seq_len(R), full = matrix(NA_real_, R, 4, dimnames = list(NULL, ns$MET)), cc = matrix(0.75, R, nj), vd = vd, vf = vf,
         meas = z, unus = z, nmsg = z, nwarn = z, fmsg = integer(R), D = rep(700, R))
  }
  st <- function(A, mcap = 1e5) ns$.sim_summary(A, NULL, prob = 0.8, nboot = 0L, mcap = mcap)$sizes
  z <- st(mk(function(m) 2 / sqrt(m)))                                             # the mean width is 0.1 at m = 400
  expect_identical(z$status, "reached"); expect_equal(z$m_mean, 400, tolerance = 0.02); expect_gt(z$m_prob, z$m_mean); expect_lt(z$m_prob, 480)
  z <- st(mk(function(m) 0.5 / sqrt(m)))                                           # within the target already at the smallest size
  expect_identical(z$status, "met at the smallest simulated size"); expect_true(is.na(z$m_prob))
  expect_identical(z$status_main_sizes_only, "met at the smallest simulated size")  # so that no larger sizes are simulated for it
  expect_identical(st(mk(function(m) 6 / sqrt(m)))$status, "beyond simulated sizes")
  expect_identical(st(mk(function(m) 6 / sqrt(m)), mcap = 1600)$status, "not reachable")                    # the largest admissible subcohort was simulated
  expect_identical(st(mk(function(m) sqrt(0.12^2 + (2 / sqrt(m))^2), vf_w = 0.12))$status, "not reachable")  # the full-cohort part alone exceeds the target
})

test_that("C statistic to Cox-Snell R-squared reproduces the worked example of Riley et al. (2019)", {
  z <- cc_cstat_to_rsq(0.69, 161, 1200)
  expect_equal(unname(round(z, 3)), c(1.115, 0.229, 0.328, 0.052))
  expect_error(cc_cstat_to_rsq(0.4, 10, 100), "cstat")
})

test_that("pseudo-observations and the cloglog calibration fits agree with independent calculations", {
  set.seed(1); n <- 150; x <- rnorm(n, -1.8, 0.9); te <- rexp(n, exp(x) / 10); cn <- pmin(rexp(n, 0.03), 10); tm <- pmin(te, cn); y <- te <= cn
  Fkm <- function(t, d) 1 - summary(survival::survfit(survival::Surv(t, d) ~ 1), times = 10, extend = TRUE)$surv
  brute <- n * Fkm(tm, y) - (n - 1) * vapply(seq_len(n), function(i) Fkm(tm[-i], y[-i]), numeric(1))
  expect_equal(ns$pseudo_F(tm, y, 10)$pseudo, brute, tolerance = 1e-9)
  set.seed(2); n <- 2000; x <- rnorm(n, -1.8, 0.9); te <- rexp(n, exp(x) / 10); cn <- pmin(rexp(n, 0.03), 10); tm <- pmin(te, cn); y <- te <= cn
  ps <- ns$pseudo_F(tm, y, 10)$pseudo; g <- ns$gee_cloglog(ps, x, "gaussian")
  f <- glm(ps ~ x, family = gaussian(link = "cloglog"), start = c(0, 1), control = glm.control(epsilon = 1e-12, maxit = 200))
  expect_equal(g[["slope"]], unname(coef(f)[2]), tolerance = 1e-6); expect_equal(g[["converged"]], 1)
  y0 <- te <= 10; b <- ns$gee_cloglog(as.numeric(y0), x, "binomial")
  f2 <- glm(y0 ~ x, family = binomial(link = "cloglog"), control = glm.control(epsilon = 1e-12, maxit = 200))
  expect_equal(b[["slope"]], unname(coef(f2)[2]), tolerance = 1e-6)
  expect_equal(ns$pseudo_F(pmin(te, 10), y0, 10)$pseudo, as.numeric(y0), tolerance = 1e-9)     # no censoring: the 0/1 outcomes
})

test_that("everyone measured: widths agree with the closed-form full-cohort part; binomial pseudo-observation slope is close to the Cox slope", {
  skip_on_cran()
  r <- cc_ref_cohort("tte", lp_dev = lp_tte, N = 6000, n_cases = 330, risk = 0.06, censoring = cens, t0 = 10, K = 3, seed = 9)
  f <- cc_val_fullcohort(r, B = 40, seed = 2, verbose = FALSE)
  expect_s3_class(f, "cc_val_fullcohort"); s <- f$summary; expect_equal(nrow(s), 7L)
  cox <- s[grepl("^Cox", s$how), ]; bin <- s[grepl("binomial", s$how), ]; gau <- s[grepl("Gaussian", s$how), ]
  expect_equal(cox$mean_estimate, 1, tolerance = 0.05); expect_equal(bin$mean_ci_width, cox$mean_ci_width, tolerance = 0.05)
  expect_gte(gau$mean_ci_width, bin$mean_ci_width)
  expect_equal(cox$mean_ci_width, unname(f$width_closed_form["slope"]), tolerance = 0.1)
  expect_equal(s$mean_ci_width[s$measure == "cstat"], unname(f$width_closed_form["cstat"]), tolerance = 0.1)
  expect_equal(s$n_expected_to_give_target, 6000 * (s$mean_ci_width / s$target_width)^2)
  fb <- cc_val_fullcohort(ref_b, B = 20, seed = 2, verbose = FALSE); expect_equal(nrow(fb$summary), 4L)
  expect_output(print(f), "every cohort member measured")
  expect_error(cc_val_fullcohort(ref_b, ci_width = list(c(oe = .2, slope = .2, cstat = .1, snb = .2)), B = 5, verbose = FALSE), "named")
  expect_error(cc_val_fullcohort(ref_b, ci_width = c(cstat = .1), B = 5, verbose = FALSE), "each of oe, slope, cstat and snb")
})
