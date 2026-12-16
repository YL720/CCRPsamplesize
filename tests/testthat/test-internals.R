# The compiled estimators and the ported helpers against independent calculations.
ns <- asNamespace("CCRPsamplesize")

test_that("weighted C statistic equals the pairwise definition with half credit for ties", {
  set.seed(1); n <- 300; lp <- round(rnorm(n), 1); y <- rbinom(n, 1, plogis(-1 + lp)) == 1; w <- runif(n, 0.5, 3)
  ci <- which(y); ni <- which(!y)
  num <- sum(outer(ci, ni, function(i, j) w[i] * w[j] * ((lp[i] > lp[j]) + 0.5 * (lp[i] == lp[j]))))
  expect_equal(ns$ccg_auc_cpp(lp, y, w), num / (sum(w[ci]) * sum(w[ni])), tolerance = 1e-12)
  expect_equal(ns$ccg_placements(lp, y, w)$C, ns$ccg_auc_cpp(lp, y, w), tolerance = 1e-12)
})

test_that("one-covariate weighted Cox slope equals coxph with Breslow ties", {
  set.seed(2); n <- 500; lp <- rnorm(n); te <- rexp(n, exp(0.8 * lp) / 10); cn <- runif(n, 2, 12)
  tm <- round(pmin(te, cn), 1) + 0.05; y <- te <= cn; w <- runif(n, 0.5, 4)
  fit <- survival::coxph(survival::Surv(tm, y) ~ lp, weights = w, ties = "breslow",
                         control = survival::coxph.control(timefix = FALSE, eps = 1e-10, iter.max = 50))
  expect_equal(ns$ccg_cox_cpp(tm, y, lp, w), unname(coef(fit)), tolerance = 1e-6)
  expect_equal(ns$ccg_cox_weighted(tm, y, lp, w), unname(coef(fit)), tolerance = 1e-6)
})

test_that("a monotone partial likelihood is reported as no finite estimate", {
  tm <- c(1, 2, 3, 4, 5, 6); y <- c(TRUE, TRUE, FALSE, FALSE, FALSE, FALSE); lp <- c(6, 5, 4, 3, 2, 1)
  expect_false(ns$cox_support_check(tm, y, lp)$finite_mle_exists)
  expect_true(is.na(suppressMessages(ns$ccg_cox_weighted(tm, y, lp))))
})

test_that("weighted logistic calibration fit equals glm.fit and detects separation", {
  set.seed(3); n <- 400; lp <- rnorm(n); y <- rbinom(n, 1, plogis(-0.5 + 0.9 * lp)); w <- runif(n, 0.5, 3)
  g <- suppressWarnings(glm.fit(cbind(1, lp), y, weights = w, family = binomial(), control = glm.control(epsilon = 1e-12, maxit = 100)))
  f <- ns$logfit(lp, y, w)
  expect_true(f$converged); expect_equal(c(f$a, f$b), unname(g$coefficients), tolerance = 1e-7)
  expect_false(ns$logfit(c(1, 2, 3, 4), c(0, 0, 1, 1))$converged)
})

test_that("largest-remainder allocation sums to the total and both implementations agree", {
  sh <- c(0.21, 0.33, 0.07, 0.39)
  for (m in c(1, 7, 50, 333, 1001)) {
    a <- ns$ccg_alloc(m, sh); expect_equal(sum(a), m); expect_true(all(abs(a - m * sh) < 1))
    expect_identical(a, ns$alloc_strata(m, sh))
  }
})

test_that("a case-cohort draw has the planned sizes and weights that add up to the cohort", {
  set.seed(4); n <- 5000; st <- sample(c("a", "b", "c"), n, TRUE); y <- rbinom(n, 1, 0.08) == 1
  sp <- ns$ccg_spec(st); m <- 600
  d <- ns$ccg_draw(11, sp, m, y, 1, "fixed")
  expect_true(d$usable); expect_identical(as.integer(d$mh), ns$ccg_alloc(m, sp$shares))
  ys <- y[d$sel]; code <- sp$code[d$sel]
  expect_true(all(y[setdiff(which(y), d$sel)] == FALSE) && all(which(y) %in% d$sel))          # every case measured
  expect_equal(as.numeric(tapply(d$w[!ys], code[!ys], sum)), as.numeric(table(sp$code[!y])))    # non-case weights add up per stratum
  expect_true(all(d$w[ys] == 1))
  h <- ns$ccg_draw(11, sp, m, y, 0.5, "fixed"); yh <- y[h$sel]; ch <- sp$code[h$sel]
  expect_lt(sum(yh), sum(y)); expect_equal(as.numeric(tapply(h$w[yh], ch[yh], sum)), as.numeric(table(sp$code[y])))
  expect_identical(ns$ccg_draw(11, sp, m, y, 0.5, "fixed")$sel, h$sel)                           # same seed, same sample
})

test_that("Kaplan-Meier risk, its influence values and Greenwood variance agree with survfit", {
  set.seed(5); n <- 400; te <- rexp(n, 0.05); cn <- runif(n, 3, 15); tm <- pmin(te, cn, 10); y <- te <= pmin(cn, 10)
  s <- summary(survival::survfit(survival::Surv(tm, y) ~ 1), times = 10, extend = TRUE)
  k <- ns$km_individual_if(tm, y)
  expect_equal(k$F, 1 - s$surv, tolerance = 1e-12); expect_equal(k$greenwood, s$std.err^2, tolerance = 1e-10)
  expect_equal(mean(k$psi), 0, tolerance = 1e-10); expect_equal(unname(ns$ccg_km(tm, y)["F"]), k$F, tolerance = 1e-12)
})

test_that("the bisection brackets the crossing of a known curve within the stopping ratio", {
  A <- function(m) pnorm(1.2 * log(m / 3000))                 # reaches 0.80 at 3000 * exp(qnorm(0.8) / 1.2)
  ev <- ns$bisect_run(100L, 100000L, 0.80, function(m) list(m = m, A = A(m)))
  ms <- vapply(ev, `[[`, 0, "m"); As <- vapply(ev, `[[`, 0, "A"); first <- min(ms[As >= 0.80]); truth <- 3000 * exp(qnorm(0.8) / 1.2)
  expect_gte(first, truth); expect_lte(first / truth, 1.1)
  expect_false(100000 %in% ms)                                 # the whole cohort is evaluated only when every midpoint fails
  ev0 <- ns$bisect_run(100L, 5000L, 0.80, function(m) list(m = m, A = 0.5))
  expect_true(5000 %in% vapply(ev0, `[[`, 0, "m"))
})
