#' Reference cohort for external validation, built from design-stage inputs
#'
#' At the design stage of a case-cohort validation study the cohort size, the
#' strata, the number of cases and the follow-up are known, but the expensive
#' predictors, and hence the linear predictor of the model to be validated,
#' are not. \code{cc_ref_cohort} builds a reference cohort from what is
#' known: a linear predictor is assigned to every cohort member, reference
#' outcomes are generated from it, and the two parts of the variance of each
#' performance measure are evaluated: the part that remains with every member
#' measured (full-cohort part) and the per-stratum quantities from which the
#' part due to subsampling is computed for any subcohort size.
#'
#' The linear predictor is supplied in one of two ways. With \code{lp_dev},
#' the values of the development study's participants are resampled with
#' replacement, within strata when \code{strata} is given. With \code{cstat}
#' alone, normally distributed values are generated whose spread reproduces
#' that C statistic: for a binary outcome the common within-stratum standard
#' deviation is solved so that the reference C equals \code{cstat}; for a
#' time-to-event outcome Harrell's C is converted to Royston's D,
#' \eqn{D = 5.50(C - 0.5) + 10.26(C - 0.5)^3}, and the overall standard
#' deviation is \eqn{D/\sqrt{8/\pi}}. Stratum means reproduce the stratum
#' risks. In both cases a common constant is added so that the mean predicted
#' risk equals the outcome proportion (binary) or the Kaplan-Meier risk at
#' \code{t0} (time-to-event).
#'
#' Reference outcomes: binary outcomes are independent Bernoulli draws;
#' event times are exponential with rate \eqn{\exp(LP)/t_0}, so that the risk
#' by \code{t0} is \eqn{1 - \exp\{-\exp(LP)\}}, and censoring times are drawn
#' with replacement from \code{censoring}. With \code{slope} different from 1
#' the outcomes are generated from \eqn{a + slope \times LP}, with \eqn{a}
#' chosen so that the mean true risk equals the mean predicted risk, while
#' the model's predictions are unchanged. The sampling part of the variance is
#' averaged over \code{K} outcome sets.
#'
#' Performance measures: \code{oe}, the logarithm of the ratio of observed to
#' expected events (observed: all cases of the cohort, or the Kaplan-Meier risk
#' of the whole cohort); \code{slope}, the calibration slope (logistic, or the
#' coefficient of the linear predictor in a weighted Cox model with follow-up
#' truncated at \code{t0}); \code{cstat}, the C statistic for cases observed
#' by \code{t0} against all other members; \code{snb}, the standardised net
#' benefit at a threshold equal to the outcome proportion (binary) or the
#' Kaplan-Meier risk (time-to-event).
#'
#' @param outcome \code{"binary"} or \code{"tte"} (time-to-event).
#' @param lp_dev Linear predictors of the development study's participants,
#'   on the logit scale (binary) or the complementary log-log scale of the
#'   risk by \code{t0} (time-to-event). Only their distribution is used.
#' @param strata_dev Stratum of each element of \code{lp_dev}; required when
#'   \code{strata} is given. Its values must be levels of \code{strata}.
#' @param cstat C statistic of the model, used when \code{lp_dev} is not
#'   supplied.
#' @param strata Stratum of every member of the validation cohort (a variable
#'   known for everyone). \code{NULL} for one stratum (classic design).
#' @param N Cohort size; needed only when \code{strata} is \code{NULL}.
#' @param alloc \code{"proportional"}, or allocation shares of the subcohort,
#'   one positive number per stratum: in the order of the levels of
#'   \code{strata} (for a character variable, alphabetical order), or named
#'   by the levels.
#' @param n_cases Number of cases observed by \code{t0} in the validation
#'   cohort: one number, or one per stratum, in the order of the levels of
#'   \code{strata} or named by the levels.
#' @param risk Time-to-event only: Kaplan-Meier risk at \code{t0} in the
#'   validation cohort.
#' @param risk_by_stratum Time-to-event with \code{cstat} and more than one
#'   stratum only: Kaplan-Meier risk at \code{t0} in each stratum, in the
#'   order of the levels of \code{strata} or named by the levels. Their mean
#'   over the cohort should agree with \code{risk}.
#' @param censoring Time-to-event only: follow-up times of the cohort members
#'   without an event. A single value gives fixed follow-up for everyone.
#'   Longer vectors are resampled with replacement.
#' @param t0 Time-to-event only: prediction horizon.
#' @param slope Calibration slope assumed for the reference outcomes
#'   (default 1).
#' @param K Number of reference outcome sets over which the sampling part of
#'   the variance is averaged.
#' @param seed Integer. The linear predictors are drawn with this seed and
#'   outcome set \code{k} with \code{seed + 1 + 100 * k}. The function calls
#'   \code{set.seed}, so the state of the random number generator of the
#'   session is determined by \code{seed} afterwards.
#'
#' @return An object of class \code{cc_ref_cohort}: a list with the linear
#'   predictor \code{lp}, predicted risk \code{risk}, probability \code{q} of
#'   being an observed case by \code{t0}, the threshold \code{pt}, the
#'   reference values of the four measures \code{truth}, the full-cohort
#'   variances \code{Vfull}, the per-stratum variance components \code{parts},
#'   the design specification \code{spec} and the inputs.
#' @seealso \code{\link{cc_val_size}}, \code{\link{cc_val_sim}}
#' @examples
#' set.seed(1)
#' lp_dev <- rnorm(5000, -3, 0.9)                 # simulated development scores
#' ref <- cc_ref_cohort("binary", lp_dev = lp_dev, N = 20000, n_cases = 1200, K = 5)
#' ref
#' cc_val_size(ref)
#' @export
cc_ref_cohort <- function(outcome = c("binary", "tte"),
                          lp_dev = NULL, strata_dev = NULL, cstat = NULL,
                          strata = NULL, N = NULL, alloc = "proportional",
                          n_cases, risk = NULL, risk_by_stratum = NULL,
                          censoring = NULL, t0 = NULL,
                          slope = 1, K = 20L, seed = 6001L) {
  outcome <- match.arg(outcome)
  if (outcome == "binary" && (!is.null(risk) || !is.null(risk_by_stratum) || !is.null(censoring) || !is.null(t0)))
    stop("`risk`, `censoring` and `t0` belong to a time-to-event outcome: set outcome = \"tte\"")
  if (is.null(lp_dev) == is.null(cstat)) stop("supply exactly one of `lp_dev` and `cstat`")
  if (is.null(strata)) {
    if (is.null(N) || length(N) != 1L || !is.finite(N) || N < 4 || N != round(N)) stop("`N` must be the cohort size when `strata` is NULL")
    st <- factor(rep("all", N))
  } else {
    if (anyNA(strata)) stop("`strata` must be complete")
    st <- droplevels(if (is.factor(strata)) strata else factor(strata)); N <- length(st)
  }
  H <- nlevels(st); lev <- levels(st)
  # one entry per stratum, in the order of the levels of `strata`; a named vector is matched to the levels by name
  by_level <- function(x, what) {
    if (!is.numeric(x) || length(x) != H || any(!is.finite(x))) stop(sprintf("`%s` must have one finite entry per stratum (%d)", what, H))
    if (!is.null(names(x)) && H > 1L) {
      if (!setequal(names(x), lev)) stop(sprintf("the names of `%s` must be the levels of `strata`: %s", what, paste(lev, collapse = ", ")))
      x <- x[lev] }
    unname(x)
  }
  shares <- if (identical(alloc, "proportional")) NULL else by_level(alloc, "alloc")
  if (missing(n_cases) || !is.numeric(n_cases) || !length(n_cases) || any(!is.finite(n_cases)) || any(n_cases < 0) || any(n_cases != round(n_cases)))
    stop("`n_cases` must be the number of cases, overall or per stratum")
  if (length(n_cases) != H) stop("`n_cases` must have one entry per stratum (one number when `strata` is NULL)")
  Dh <- as.numeric(by_level(n_cases, "n_cases")); Dv <- sum(Dh)
  if (Dv < 2 || Dv > N - 2) stop("at least two cases and two non-cases are required")
  if (length(slope) != 1L || !is.finite(slope) || slope <= 0) stop("`slope` must be a positive number")
  if (length(K) != 1L || !is.finite(K) || K < 1 || K != round(K)) stop("`K` must be a positive integer")
  K <- as.integer(K)
  seed <- .check_seed(seed)
  if (seed > .Machine$integer.max - 1L - 100L * K) stop("`seed` is too large")
  if (outcome == "tte") {
    if (is.null(t0) || length(t0) != 1L || !is.finite(t0) || t0 <= 0) stop("`t0` is required for a time-to-event outcome")
    if (is.null(risk) || length(risk) != 1L || !is.finite(risk) || risk <= 0 || risk >= 1) stop("`risk` (Kaplan-Meier risk at t0) is required for a time-to-event outcome")
    if (is.null(censoring) || !is.numeric(censoring) || !length(censoring) || any(!is.finite(censoring)) || any(censoring < 0))
      stop("`censoring` must be the follow-up times of the cohort members without an event")
  }
  spec <- ccg_spec(st, shares)
  if (any(Dh > spec$Nh)) stop("`n_cases` exceeds the size of a stratum (entries are taken in the order of the levels of `strata`, or by name)")
  pt <- if (outcome == "binary") Dv / N else risk
  # root finding with a message that says which input cannot be matched (the calls and hence the roots are unchanged)
  uroot <- function(f, interval, what, ...) tryCatch(uniroot(f, interval, ...)$root, error = function(e) stop(what, call. = FALSE))

  # ---- linear predictor of the model, before the common shift ----
  if (!is.null(lp_dev)) {
    if (!is.numeric(lp_dev) || any(!is.finite(lp_dev))) stop("`lp_dev` must be finite")
    if (H == 1L) sdv <- factor(rep(lev, length(lp_dev)), levels = lev) else {
      if (is.null(strata_dev) || length(strata_dev) != length(lp_dev) || anyNA(strata_dev) || !all(as.character(strata_dev) %in% lev))
        stop("`strata_dev` must give, for every element of `lp_dev`, a stratum that is a level of `strata`")
      sdv <- factor(as.character(strata_dev), levels = lev)
    }
    lp0 <- numeric(N); set.seed(seed)
    for (h in lev) { i <- which(st == h); pool <- lp_dev[sdv == h]
      if (!length(pool)) stop("no development linear predictor in stratum ", h)
      lp0[i] <- pool[sample.int(length(pool), length(i), replace = TRUE)] }
    sd_input <- NA_real_
  } else {
    if (length(cstat) != 1L || !is.finite(cstat) || cstat <= 0.5 || cstat >= 1) stop("`cstat` must lie between 0.5 and 1")
    set.seed(seed); z <- rnorm(N)
    if (outcome == "binary") {
      Fh <- Dh / spec$Nh
      mu_for <- function(s) vapply(seq_len(H), function(h) { ix <- spec$idx_h[[h]]
        uroot(function(m) mean(plogis(m + s * z[ix])) - Fh[h], c(-25, 10),
              "a stratum outcome proportion cannot be matched with `cstat` input (is there a stratum without cases?)", tol = 1e-10) }, numeric(1))
      fc <- function(s) { mu <- mu_for(s); l <- mu[spec$code] + s * z; p <- plogis(l); unname(fixed_lp_metrics(l, p, p, pt)$target["cstat"]) }
      if (fc(.02) >= cstat) stop("the stratum means alone give a C statistic above `cstat`")
      sig <- uroot(function(s) fc(s) - cstat, c(.02, 4), "`cstat` cannot be reproduced by a normal linear predictor in this cohort", tol = 1e-5)
      lp0 <- mu_for(sig)[spec$code] + sig * z
    } else {
      sigJ <- (5.50 * (cstat - .5) + 10.26 * (cstat - .5)^3) / sqrt(8 / pi)
      if (H == 1L) { sig <- sigJ; lp0 <- sigJ * z } else {
        if (is.null(risk_by_stratum)) stop("`risk_by_stratum` is required for `cstat` input with more than one stratum")
        risk_by_stratum <- by_level(risk_by_stratum, "risk_by_stratum")
        if (any(risk_by_stratum <= 0 | risk_by_stratum >= 1)) stop("`risk_by_stratum` must lie strictly between 0 and 1")
        if (abs(sum(spec$Nh * risk_by_stratum) / N - risk) > 0.1 * risk)
          warning("the mean of `risk_by_stratum` over the cohort differs from `risk` by more than 10%; the stratum risks of the reference cohort are shifted to match `risk`")
        mu_for <- function(s) vapply(seq_len(H), function(h) { ix <- spec$idx_h[[h]]
          uroot(function(m) mean(-expm1(-exp(m + s * z[ix]))) - risk_by_stratum[h], c(-25, 10),
                "a stratum risk cannot be matched with `cstat` input", tol = 1e-10) }, numeric(1))
        fs <- function(s) { mu <- mu_for(s); sd(mu[spec$code] + s * z) }
        if (fs(.01) >= sigJ) stop("the spread between strata alone exceeds the standard deviation implied by `cstat`")
        sig <- uroot(function(s) fs(s) - sigJ, c(.01, sigJ), "`cstat` cannot be reproduced by a normal linear predictor in this cohort", tol = 1e-5)
        lp0 <- mu_for(sig)[spec$code] + sig * z
      }
    }
    sd_input <- sig
  }

  # ---- common shift, reference outcomes, the two parts of the variance ----
  b <- slope
  if (outcome == "binary") {
    lp <- lp0
    a <- uroot(function(a) sum(plogis(a + lp)) - Dv, c(-15, 15),
               "the number of cases cannot be matched: check that the linear predictor is on the logit scale"); p <- plogis(a + lp)
    if (b == 1) q <- p else {
      a2 <- uroot(function(a2) mean(plogis(a2 + b * lp)) - mean(p), c(-20, 20), "the mean risk cannot be matched under the assumed `slope`", tol = 1e-12)
      q <- plogis(a2 + b * lp) }
    fx <- fixed_lp_metrics(lp, p, q, pt)
    vf <- c(oe = sum(q * (1 - q)) / sum(q)^2, slope = solve(crossprod(cbind(1, lp) * sqrt(q * (1 - q))))[2, 2], fx$V)[MET]
    pp <- vector("list", K)
    for (k in seq_len(K)) { set.seed(seed + 1L + 100L * k); y <- as.logical(rbinom(N, 1, q))
      pp[[k]] <- ccg_components(binary_influence(y, lp, p, pt, q = q), y, spec) }
    truth <- c(oe = log(mean(q) / mean(p)), slope = b, fx$target)[MET]; gen_lp <- NULL; info <- NULL; admin <- NULL
  } else {
    Dexp <- risk * N; admin <- censoring
    cshift <- uroot(function(c) sum(1 - exp(-exp(lp0 + c))) - Dexp, c(-30, 10),
                    "the risk at t0 cannot be matched: check that the linear predictor is on the complementary log-log scale of the risk by t0")
    lp <- lp0 + cshift
    p <- 1 - exp(-exp(lp))
    if (b == 1) { tv <- lp; pr <- p } else {
      a2 <- uroot(function(a2) mean(-expm1(-exp(a2 + b * lp))) - mean(p), c(-20, 20), "the mean risk cannot be matched under the assumed `slope`", tol = 1e-12)
      tv <- a2 + b * lp; pr <- -expm1(-exp(tv)) }
    q <- ccg_observed_probability(tv, admin, t0, 1024)
    if (abs(Dv - sum(q)) > max(0.25 * sum(q), 3 * sqrt(sum(q))))
      warning(sprintf("`n_cases` (%g) differs by more than a quarter from the number of cases observed by `t0` that `risk` and `censoring` imply (%.0f): check that they refer to the same cohort", Dv, sum(q)))
    pp <- vector("list", K); info <- matrix(NA_real_, K, 4, dimnames = list(NULL, c("D", "beta", "D_over_I", "Vlog_OE")))
    for (k in seq_len(K)) { set.seed(seed + 1L + 100L * k); cn <- .draw_censoring(admin, N); te <- rexp(N, exp(tv) / t0)
      tm <- pmin(te, cn, t0); y <- te <= pmin(cn, t0)
      bh <- ccg_cox_weighted(tm, y, lp); inf <- ccg_cox_parts(tm, as.integer(y), lp, beta = bh)$information
      kap <- (1 - mean(y)) / mean(y) * pt / (1 - pt); psi <- ccg_influence(tm, y, lp, p, pt, kap, beta = b)
      pp[[k]] <- ccg_components(psi, y, spec); info[k, ] <- c(sum(y), bh, sum(y) / inf, ccg_km(tm, y)["Vlog"]) }
    fx <- fixed_lp_metrics(lp, p, q, pt); between <- sum((pr - mean(pr))^2) / (N^2 * mean(pr)^2)
    vf <- c(oe = mean(info[, "Vlog_OE"]) - between, slope = mean(info[, "D_over_I"] / info[, "D"]), fx$V)[MET]
    truth <- c(oe = log(mean(pr) / mean(p)), slope = b, fx$target)[MET]; gen_lp <- tv
  }
  structure(list(outcome = outcome, N = N, H = H, levels = lev, lp = lp, risk = p, q = q, gen_lp = gen_lp, pt = pt,
                 t0 = if (outcome == "tte") t0 else NULL, admin = admin, truth = truth, spec = spec, parts = avgparts(pp),
                 Vfull = vf, Dh = Dh, K = K, slope = b, cstat_input = if (is.null(lp_dev)) cstat else NA_real_,
                 lp_sd_input = sd_input, info = info, seed = seed, call = match.call()),
            class = "cc_ref_cohort")
}

.check_seed <- function(seed) {
  if (length(seed) != 1L || !is.finite(seed) || seed != round(seed) || seed < 0 || seed > 2e9) stop("`seed` must be one non-negative integer")
  as.integer(seed)
}
