#' Cox-Snell R-squared anticipated from a C statistic (time-to-event outcome)
#'
#' Before a subcohort is sized, the whole cohort should be large enough for
#' the intended model. For development this is assessed with the criteria of
#' Riley et al. (2019), implemented in the \pkg{pmsampsize} package. For a
#' time-to-event outcome \code{pmsampsize} needs the anticipated Cox-Snell
#' \eqn{R^2}; when only a C statistic is anticipated it can be converted as in
#' Riley et al. (2019, Part II, Section 3.3 and the worked example of
#' Section 5.2): Royston's D from the C statistic,
#' \eqn{D = 5.50(C - 0.5) + 10.26(C - 0.5)^3} (Jinks et al.);
#' \eqn{R^2_D = (\pi/8) D^2 / (\pi^2/6 + (\pi/8) D^2)} as a proxy for Royston's
#' \eqn{R^2}; O'Quigley's \eqn{R^2} from it; and
#' \eqn{R^2_{CS} = 1 - (1 - R^2_{OQ})^{E/n}}, with \eqn{E/n} the proportion of
#' participants with an event.
#'
#' @param cstat Anticipated C statistic.
#' @param n_events,n Number of events and number of participants (only their
#'   ratio is used).
#' @return A named vector: \code{D}, \code{R2_D}, \code{R2_OQ}, \code{R2_CS}.
#' @references Riley RD, Snell KIE, Ensor J, et al. Minimum sample size for
#'   developing a multivariable prediction model: Part II - binary and
#'   time-to-event outcomes. Stat Med 2019;38:1276-1296.
#' @examples
#' # worked example of Riley et al. (2019): C 0.69, 161 events among 1,200
#' cc_cstat_to_rsq(0.69, 161, 1200)          # R2_CS 0.052
#' @export
cc_cstat_to_rsq <- function(cstat, n_events, n) {
  if (length(cstat) != 1L || !is.finite(cstat) || cstat <= 0.5 || cstat >= 1) stop("`cstat` must lie between 0.5 and 1")
  if (!is.finite(n_events) || !is.finite(n) || n_events <= 0 || n_events > n) stop("`n_events` and `n` must be positive, with n_events <= n")
  D <- 5.50 * (cstat - 0.5) + 10.26 * (cstat - 0.5)^3; R2D <- (pi / 8) * D^2 / (pi^2 / 6 + (pi / 8) * D^2)
  R2OQ <- -(pi^2 / 6) * R2D / ((1 - pi^2 / 6) * R2D - 1)
  c(D = D, R2_D = R2D, R2_OQ = R2OQ, R2_CS = 1 - (1 - R2OQ)^(n_events / n))
}

#' Is the whole cohort large enough for validation? Simulation with everyone measured
#'
#' Simulates validation studies in which every member of the reference cohort
#' is measured, and reports the mean width of the 95\% confidence interval of
#' each performance measure, following the simulation procedure of Riley et
#' al. (2022, Figure 1). If the mean width exceeds the target with everyone
#' measured, no subcohort can meet it. (For a binary outcome the closed-form
#' criteria of Riley et al. 2021, implemented in \pkg{pmvalsampsize}, can be
#' used instead.)
#'
#' Each repetition generates the outcomes of all cohort members from the
#' reference cohort and estimates the four measures of
#' \code{\link{cc_ref_cohort}} with their variance estimates from that
#' dataset. For a time-to-event outcome the calibration slope is also
#' estimated as in Riley et al. (2022): pseudo-observations of the risk at
#' \code{t0} (exact leave-one-out Kaplan-Meier) are regressed on the linear
#' predictor with a complementary log-log link, with robust standard errors
#' treating individuals as independent. Two working variances are fitted:
#' Gaussian, as in the program published with that paper, and binomial. With
#' a rare outcome the Gaussian working variance can give a much wider
#' interval than the binomial one, which is close to the Cox calibration
#' slope.
#'
#' @param ref A reference cohort from \code{\link{cc_ref_cohort}}.
#' @param ci_width Named target widths for all four measures (\code{oe},
#'   \code{slope}, \code{cstat}, \code{snb}), or a named list of several such
#'   sets.
#' @param B Number of repetitions.
#' @param cores Number of worker processes.
#' @param seed An integer from 1 to 20, or a list with element \code{outcome}:
#'   repetition \code{r} uses seed \code{outcome + r} (the same outcomes as
#'   repetition \code{r} of \code{\link{cc_val_sim}} with the same seed). The
#'   function calls \code{set.seed}.
#' @param verbose Print progress.
#' @return An object of class \code{cc_val_fullcohort}: a list with
#'   \code{summary}, one row per measure, estimator and set of widths (mean
#'   estimate, mean standard error, mean interval width and its 0.80 and 0.90
#'   quantiles, whether the mean width meets the target, the share of
#'   repetitions within the target, and the cohort size expected to give the
#'   target, \eqn{N (\mathrm{mean\ width}/\mathrm{target})^2}), and
#'   \code{draws}, the per-repetition estimates and variances.
#' @references Riley RD, Collins GS, Ensor J, et al. Minimum sample size
#'   calculations for external validation of a clinical prediction model with
#'   a time-to-event outcome. Stat Med 2022;41:1280-1295.
#' @examples
#' \donttest{
#' set.seed(7); cens <- pmin(runif(3000, 6, 14), 12)
#' ref <- cc_ref_cohort("tte", lp_dev = rnorm(3000, -3, 0.8), N = 6000, n_cases = 330, risk = 0.06,
#'                      censoring = cens, t0 = 10, K = 3)
#' cc_val_fullcohort(ref, B = 50)
#' }
#' @export
cc_val_fullcohort <- function(ref, ci_width = c(oe = 0.20, slope = 0.20, cstat = 0.10, snb = 0.20), B = 1000L,
                              cores = 1L, seed = 1L, verbose = TRUE) {
  if (!inherits(ref, "cc_ref_cohort")) stop("`ref` must come from cc_ref_cohort()")
  tiers <- if (is.list(ci_width)) ci_width else list(target = ci_width)
  if (is.null(names(tiers)) || any(names(tiers) == "") || anyDuplicated(names(tiers))) stop("a list of width sets must be named")
  for (w in tiers) if (is.null(names(w)) || anyDuplicated(names(w)) || !setequal(names(w), MET) || any(!is.finite(w)) || any(w <= 0))
    stop("each set in `ci_width` must give one positive width for each of oe, slope, cstat and snb")
  B <- as.integer(B); stopifnot(B >= 2L, B <= 99999L, cores >= 1)
  base <- if (is.list(seed)) as.integer(seed$outcome) else {
    if (length(seed) != 1L || !is.finite(seed) || seed != round(seed) || seed < 1 || seed > 20) stop("`seed` must be an integer from 1 to 20, or a list with `outcome`")
    as.integer(seed * 1e8 + 9e7) }
  state <- list(outcome = ref$outcome, W = ref[c("N", "lp", "risk", "q", "pt", "t0", "admin", "gen_lp")], base = base)
  cl <- .sim_cluster(cores); on.exit(.sim_cluster_stop(cl), add = TRUE); tic <- proc.time()[3]
  if (is.null(cl)) {
    on.exit(.clear_worker_state(.full_state), add = TRUE)
    .full_set_state(state)
    res <- lapply(seq_len(B), .full_rep)
  } else {
    parallel::clusterCall(cl, .full_set_state, state); res <- parallel::parLapplyLB(cl, seq_len(B), .full_rep) }
  X <- do.call(rbind, res); N <- ref$N
  if (verbose) cat(sprintf("everyone measured (%s): n = %d, %d repetitions in %.1f min\n", ref$outcome, N, B, (proc.time()[3] - tic) / 60))
  stopifnot(all(X[, "vd_check"] == 0))
  row <- function(measure, how, est, se, ok, key, truth) {
    w <- 3.92 * se[ok]; do.call(rbind, lapply(names(tiers), function(tr) { t0 <- unname(tiers[[tr]][key])
      data.frame(measure = measure, how = how, tier = tr, target_width = t0, R = B, usable = sum(ok), truth = truth, mean_estimate = mean(est[ok]),
                 sd_estimate = sd(est[ok]), mean_se = mean(se[ok]), mean_ci_width = mean(w), q80_ci_width = unname(quantile(w, .8)),
                 q90_ci_width = unname(quantile(w, .9)), enough_on_average = mean(w) <= t0, share_within_target = mean(w <= t0),
                 n_expected_to_give_target = N * (mean(w) / t0)^2, cases_at_that_n = mean(X[, "D"]) * (mean(w) / t0)^2, stringsAsFactors = FALSE) })) }
  all1 <- rep(TRUE, B); tr <- ref$truth
  out <- NULL
  if (ref$outcome == "tte") {
    ok_g <- X[, "g_conv"] == 1 & is.finite(X[, "g_se"]); ok_b <- X[, "b_conv"] == 1 & is.finite(X[, "b_se"])
    out <- rbind(row("slope", "pseudo-observations, cloglog, Gaussian working variance (Riley et al. 2022, published program)", X[, "g_slope"], X[, "g_se"], ok_g, "slope", tr[["slope"]]),
                 row("slope", "pseudo-observations, cloglog, binomial working variance", X[, "b_slope"], X[, "b_se"], ok_b, "slope", tr[["slope"]]))
  }
  out <- rbind(out,
    row("slope", if (ref$outcome == "tte") "Cox calibration slope, robust variance" else "logistic calibration slope, robust variance", X[, "slope"], sqrt(X[, "v_slope"]), all1, "slope", tr[["slope"]]),
    if (ref$outcome == "tte") row("oe", "Kaplan-Meier risk over mean predicted risk, Greenwood variance", X[, "oe"], sqrt(X[, "v_oe_green"]), all1, "oe", tr[["oe"]]),
    row("oe", "influence-function variance (as in cc_val_sim)", X[, "oe"], sqrt(X[, "v_oe"]), all1, "oe", tr[["oe"]]),
    row("cstat", "observed cases against the rest", X[, "cstat"], sqrt(X[, "v_cstat"]), all1, "cstat", tr[["cstat"]]),
    row("snb", "threshold equal to the outcome proportion (Kaplan-Meier risk)", X[, "snb"], sqrt(X[, "v_snb"]), all1, "snb", tr[["snb"]]))
  rownames(out) <- NULL
  structure(list(summary = out, draws = X, outcome = ref$outcome, N = N, B = B, mean_cases = mean(X[, "D"]),
                 width_closed_form = 3.92 * sqrt(ref$Vfull), call = match.call()), class = "cc_val_fullcohort")
}

#' @export
print.cc_val_fullcohort <- function(x, ...) {
  cat("Validation with every cohort member measured (", x$outcome, ")\n", sep = "")
  cat(sprintf("  cohort %d | mean number of observed cases %.1f | %d repetitions\n", x$N, x$mean_cases, x$B))
  tab <- x$summary[, c("measure", "how", "tier", "target_width", "mean_estimate", "mean_ci_width", "enough_on_average", "share_within_target", "n_expected_to_give_target")]
  tab$how <- substr(tab$how, 1, 52); tab$mean_estimate <- round(tab$mean_estimate, 4); tab$mean_ci_width <- round(tab$mean_ci_width, 4)
  tab$share_within_target <- round(tab$share_within_target, 3); tab$n_expected_to_give_target <- round(tab$n_expected_to_give_target)
  if (length(unique(tab$tier)) == 1L) tab$tier <- NULL
  print(tab, row.names = FALSE)
  invisible(x)
}

.full_state <- new.env(parent = emptyenv())
.full_set_state <- function(x) { for (n in names(x)) assign(n, x[[n]], envir = .full_state); NULL }

# pseudo-observations of F(t0): exact leave-one-out Kaplan-Meier (event times must be distinct)
pseudo_F <- function(time, case, t0) {
  n <- length(time); ev <- sort(time[case & time <= t0]); K <- length(ev); stopifnot(K >= 1, !anyDuplicated(ev))
  nrisk <- n - findInterval(ev, sort(time), left.open = TRUE)       # number with time >= each event time
  stopifnot(all(nrisk >= 2))
  a <- log1p(-1 / nrisk); b <- log1p(-1 / (nrisk - 1)); A <- c(0, cumsum(a)); Bc <- c(0, cumsum(b))
  k <- findInterval(pmin(time, t0), ev)                             # event times at which the person is still at risk
  logSi <- (A[K + 1] - A[k + 1]) + Bc[k + 1]                        # later events: risk sets unchanged; earlier: one fewer at risk
  own <- case & time <= t0; logSi[own] <- logSi[own] - b[k[own]]    # the person's own event drops out
  Fall <- -expm1(A[K + 1]); list(F = Fall, pseudo = n * Fall - (n - 1) * (-expm1(logSi)))
}
# calibration model on pseudo-observations: cloglog link, Fisher scoring, robust variance, individuals independent
gee_cloglog <- function(ps, x, working, start = c(0, 1), maxit = 200L, tol = 1e-10) {
  X <- cbind(1, x); be <- start; conv <- FALSE; it <- 0L
  parts <- function(be) { H <- exp(drop(X %*% be)); mu <- -expm1(-H); dmu <- H * exp(-H)
    v <- if (working == "gaussian") rep(1, length(mu)) else mu * (1 - mu); list(mu = mu, dmu = dmu, v = v) }
  for (it in seq_len(maxit)) { p <- parts(be)
    step <- tryCatch(drop(solve(crossprod(X * (p$dmu^2 / p$v), X), crossprod(X, p$dmu * (ps - p$mu) / p$v))), error = function(e) c(NA, NA))
    if (anyNA(step) || any(!is.finite(step))) break
    be <- be + step; if (max(abs(step)) < tol) { conv <- TRUE; break } }
  p <- parts(be); Ai <- tryCatch(solve(crossprod(X * (p$dmu^2 / p$v), X)), error = function(e) matrix(NA_real_, 2, 2))
  g <- X * (p$dmu * (ps - p$mu) / p$v); V <- Ai %*% crossprod(g) %*% Ai
  be <- unname(be); c(slope = be[2], se = sqrt(unname(V[2, 2])), intercept = be[1], converged = as.numeric(conv), iterations = it)
}

# one repetition with everyone measured
.full_rep <- function(r) {
  outcome <- .full_state$outcome; W <- .full_state$W
  set.seed(.full_state$base + r); nmsg <- 0L
  NM <- c("D", "F", "oe", "slope", "cstat", "snb", "v_oe_green", "v_oe", "v_slope", "v_slope_model", "v_cstat", "v_snb", "vd_check",
          "g_slope", "g_se", "g_conv", "b_slope", "b_se", "b_conv", "nmsg")
  res <- withCallingHandlers({
    w1 <- rep(1, W$N); code <- rep(1L, W$N); Nh <- W$N
    if (outcome == "binary") {
      y <- as.logical(rbinom(W$N, 1, W$q)); Fr <- mean(y); phiO <- as.numeric(y) / Fr - 1
      est <- binary_est(y, W$lp, W$risk, W$pt, O = sum(y), N = W$N); tm <- NULL; green <- NA_real_; ps <- rep(NA_real_, 6)
    } else {
      cn <- .draw_censoring(W$admin, W$N); te <- rexp(W$N, exp(W$gen_lp) / W$t0); tm <- pmin(te, cn, W$t0); y <- te <= pmin(cn, W$t0)
      km <- km_individual_if(tm, y); Fr <- km$F; phiO <- km$psi / Fr; kap <- (1 - mean(y)) / mean(y) * W$pt / (1 - W$pt)
      est <- ccg_estimates(tm, y, W$lp, W$risk, Fr, W$pt, kap, fast_cox = TRUE); green <- km$greenwood / Fr^2
      pf <- pseudo_F(tm, y, W$t0); stopifnot(abs(pf$F - Fr) < 1e-10)
      g <- gee_cloglog(pf$pseudo, W$lp, "gaussian"); b <- gee_cloglog(pf$pseudo, W$lp, "binomial")
      ps <- c(g["slope"], g["se"], g["converged"], b["slope"], b["se"], b["converged"])
    }
    Dh <- sum(y)
    sp <- weighted_sample_precision(w1, y, W$lp, W$risk, est, code, Dh, Nh, W$pt)
    ss <- weighted_slope_precision(outcome, tm, y, W$lp, w1, est["slope"], code, Dh, Nh)
    meanp <- mean(W$risk); pp <- (W$risk - meanp) / meanp
    v_oe <- (sum(phiO^2) + sum(pp^2) - 2 * sum(phiO * pp)) / W$N^2
    c(sum(y), Fr, est["oe"], est["slope"], est["cstat"], est["snb"], green, v_oe, ss$Vfull_iid, ss$Vfull_model, sp$Vfull["cstat"], sp$Vfull["snb"],
      sum(sp$Vd) + ss$Vdesign, ps)
  }, message = function(e) { nmsg <<- nmsg + 1L; invokeRestart("muffleMessage") },
     warning = function(e) { nmsg <<- nmsg + 1L; invokeRestart("muffleWarning") })
  setNames(c(unname(res), nmsg), NM)
}
