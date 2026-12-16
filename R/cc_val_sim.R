#' Subcohort size for external validation: simulation route
#'
#' The simulation route works on the same reference cohort as the closed
#' form. In each repetition the reference outcomes are regenerated, a
#' case-cohort sample is drawn at subcohort size \eqn{m}, each performance
#' measure is estimated with the design weights, and its 95\% confidence
#' interval is computed from that sample alone (the part of the variance due
#' to subsampling and the full-cohort part are both estimated from the
#' sampled data). Two sizes are read from the simulated widths:
#' \itemize{
#'   \item \emph{mean width}: the size at which the mean interval width over
#'     repetitions meets the target (Snell et al. 2021; Riley et al. 2022);
#'   \item \emph{probability}: the size at which a single study's interval is
#'     no wider than the target with probability \code{prob}, i.e. at which
#'     the \code{prob} quantile of the widths meets the target.
#' }
#' Sizes are first placed at \code{factors} times the closed-form size of each
#' measure. Where the probability target is not met within these sizes and
#' is not already ruled out, larger sizes (\code{extend} times the closed-form
#' size, up to the largest admissible subcohort) are simulated as well.
#'
#' The mean-width size is where a quadratic fit of the logarithm of the mean
#' width on \eqn{\log m} over the first set of sizes meets the target. The
#' probability size uses the same fit on the quantile of the widths when it
#' meets the target within the first set of sizes (rule \code{"main"});
#' otherwise a quadratic over the six sizes nearest to the crossing found by
#' log-linear interpolation (rule \code{"near6"}). Intervals for the sizes are
#' percentiles over bootstrap resamples of whole repetitions.
#'
#' A probability target is \code{"not reachable"} when the quantile of the
#' widths still exceeds the target at the largest admissible subcohort, or
#' when the quantile of the full-cohort part of the sample's own interval
#' alone exceeds it at the largest simulated size; it is \code{"beyond
#' simulated sizes"} when neither holds and no crossing was found; and
#' \code{"met at the smallest simulated size"} when no crossing was found
#' because the quantile of the widths is within the target already at the
#' smallest simulated size (this happens when the closed-form size is set by
#' the sampled-cell rule of \code{\link{cc_val_size}} and not by precision).
#'
#' The closed-form size around which the sizes are placed, \code{m_closed}, is
#' always that of \code{cc_val_size} with its default settings (a fixed number
#' of outside cases per stratum; sampled-cell rule with probability 0.99).
#' Draws in which a non-empty outcome-by-stratum cell has fewer than two
#' sampled members are unusable and are left out; their number is reported
#' per size (\code{unusable_draws}) and should be looked at when strata are
#' small.
#'
#' @param ref A reference cohort from \code{\link{cc_ref_cohort}}.
#' @param ci_width Named target widths (see \code{\link{cc_val_size}}), or a
#'   named list of several such sets (for example a strict and a wide set);
#'   every set is simulated. The names of the list appear in the column
#'   \code{tier} of the result; a single set is called \code{"target"}.
#' @param case_frac Fraction(s) of the cases outside the subcohort that are
#'   measured.
#' @param B Number of repetitions.
#' @param prob Probabilities for the probability reading.
#' @param factors,extend Multiples of the closed-form size at which the
#'   subcohort sizes are placed in the first and in the second set.
#'   The multipliers in each set are sorted and duplicates are removed.
#' @param centre Optional data frame with columns \code{tier} (may be left
#'   out when \code{ci_width} is a single set), \code{case_frac},
#'   \code{metric} and \code{m}: the size around which the sizes are placed
#'   for a measure whose closed form says the target is not attainable. By
#'   default half the largest admissible subcohort is used, so that the sizes
#'   reach the whole cohort. Every row must match a set of widths, a case
#'   fraction and a measure of the call.
#' @param nboot Number of bootstrap resamples for the intervals.
#' @param cores Number of worker processes.
#' @param seed An integer from 1 to 20, or a list with elements
#'   \code{outcome} and \code{sample}: repetition \code{r} generates its
#'   outcomes with seed \code{outcome + r} and draws the sample of job
#'   \code{j} with seed \code{sample + 100000 * (j - 1) + r}. Jobs of the
#'   first set are numbered in the order of the sets of widths, case
#'   fractions, measures and sizes; jobs of the second set from 301. An
#'   integer \code{seed} stands for \code{outcome = seed * 1e8 + 9e7} and
#'   \code{sample = seed * 1e8}. The function calls \code{set.seed}.
#' @param full_cohort Should the four measures also be estimated with every
#'   member measured in each repetition (reported as
#'   \code{full_cohort_mean_estimate})?
#' @param only_case_frac Advanced: simulate only these case fractions while
#'   keeping, for the first set of sizes, the numbering of the jobs, and
#'   hence the seeds, of the complete layout. (The second set is numbered
#'   over the groups actually extended, so its seeds differ from a run with
#'   all case fractions.)
#' @param keep_draws Keep the per-repetition estimates and variances in the
#'   result.
#' @param verbose Print progress.
#'
#' @return An object of class \code{cc_val_sim}: a list with \code{sizes}
#'   (one row per set of widths, case fraction, measure and probability:
#'   closed-form size \code{m_closed}; mean-width size \code{m_mean} with
#'   interval; probability size \code{m_prob} with interval, \code{rule} and
#'   \code{status}), \code{points} (one row per simulated size: mean width,
#'   quantiles of the width, share of repetitions within the target,
#'   coverage of the interval, counts of unusable draws and of numerical
#'   messages), \code{jobs} and \code{dropped}, the sizes left out because
#'   their allocation would give some stratum fewer than two members.
#' @references Snell KIE, Archer L, Ensor J, et al. External validation of
#'   clinical prediction models: simulation-based sample size calculations
#'   were more reliable than rules-of-thumb. J Clin Epidemiol 2021;135:79-89.
#'
#'   Riley RD, Collins GS, Ensor J, et al. Minimum sample size calculations
#'   for external validation of a clinical prediction model with a
#'   time-to-event outcome. Stat Med 2022;41:1280-1295.
#' @seealso \code{\link{cc_ref_cohort}}, \code{\link{cc_val_size}}
#' @examples
#' \donttest{
#' set.seed(1)
#' ref <- cc_ref_cohort("binary", lp_dev = rnorm(5000, -3, 0.9), N = 20000, n_cases = 1200, K = 5)
#' sim <- cc_val_sim(ref, ci_width = c(cstat = 0.10), B = 100, nboot = 200)
#' sim$sizes
#' }
#' @export
cc_val_sim <- function(ref, ci_width = c(oe = 0.20, slope = 0.20, cstat = 0.10, snb = 0.20), case_frac = 1,
                       B = 1000L, prob = c(0.80, 0.90),
                       factors = c(.5, .65, .8, .9, 1, 1.1, 1.25, 1.5, 2), extend = c(2.5, 3, 4, 5, 6, 8),
                       centre = NULL, nboot = 1000L, cores = 1L, seed = 1L, full_cohort = TRUE,
                       only_case_frac = NULL, keep_draws = FALSE, verbose = TRUE) {
  if (!inherits(ref, "cc_ref_cohort")) stop("`ref` must come from cc_ref_cohort()")
  tiers <- if (is.list(ci_width)) ci_width else list(target = ci_width)
  if (is.null(names(tiers)) || anyDuplicated(names(tiers))) stop("a list of width sets must be named")
  for (w in tiers) if (is.null(names(w)) || !all(names(w) %in% MET) || anyDuplicated(names(w)) || any(!is.finite(w)) || any(w <= 0))
    stop("`ci_width` must be named positive widths for oe, slope, cstat, snb")
  B <- as.integer(B); stopifnot(length(B) == 1L, B >= 1L, B <= 99999L, all(case_frac > 0 & case_frac <= 1), !anyDuplicated(case_frac),
                               all(prob > 0 & prob < 1), all(is.finite(factors) & factors > 0), cores >= 1)
  seeds <- if (is.list(seed)) { stopifnot(all(c("outcome", "sample") %in% names(seed))); lapply(seed[c("outcome", "sample")], as.integer) } else {
    if (length(seed) != 1L || !is.finite(seed) || seed != round(seed) || seed < 1 || seed > 20) stop("`seed` must be an integer from 1 to 20, or a list with `outcome` and `sample`")
    list(outcome = as.integer(seed * 1e8 + 9e7), sample = as.integer(seed * 1e8)) }
  if (!length(factors) || !is.numeric(factors)) stop("Provide at least one positive numeric value in 'factors'")
  if (length(extend) && (!is.numeric(extend) || any(!is.finite(extend) | extend <= 0)))
    stop("Use positive finite values in 'extend' or numeric(0)")
  # Interpolation requires neighbouring sizes in increasing order.
  factors <- sort(unique(factors))
  if (length(extend)) extend <- sort(unique(extend))
  run_cf <- if (is.null(only_case_frac)) case_frac else { stopifnot(all(only_case_frac %in% case_frac)); only_case_frac }
  sp <- ref$spec; JOB_OFFSET <- 300L
  if (!is.null(centre)) {
    if (!is.data.frame(centre) || !all(c("case_frac", "metric", "m") %in% names(centre))) stop("`centre` must be a data frame with columns case_frac, metric, m (and tier)")
    if (is.null(centre$tier)) { if (length(tiers) > 1L) stop("`centre` needs a column `tier` when `ci_width` is a list of several sets"); centre$tier <- rep(names(tiers), nrow(centre)) }
    centre$tier <- as.character(centre$tier); centre$metric <- as.character(centre$metric)
    okc <- centre$tier %in% names(tiers) & centre$case_frac %in% case_frac & is.finite(centre$m) & centre$m >= 1
    okc <- okc & vapply(seq_len(nrow(centre)), function(i) okc[i] && centre$metric[i] %in% names(tiers[[centre$tier[i]]]), logical(1))
    if (!all(okc) || anyDuplicated(centre[, c("tier", "case_frac", "metric")]))
      stop("every row of `centre` must name a set of widths, a case fraction and a measure of this call, once, with a size m >= 1")
  }

  # ---- first set of sizes: per width set, case fraction and measure, around the closed-form size ----
  jobs <- list(); dropped <- list()
  for (tr in names(tiers)) for (cf in case_frac) {
    pl <- ccg_solve(ref$parts, sp, ref$Vfull, tiers[[tr]], cf, "fixed", count_Dh = ref$Dh)
    for (k in MET[MET %in% names(tiers[[tr]])]) {
      m0 <- pl$n_subcohort[pl$metric == k]; feas <- isTRUE(pl$feasible[pl$metric == k]) && is.finite(m0)
      mc <- if (feas) m0 else {
        cc <- if (is.null(centre)) NA_real_ else centre$m[centre$tier == tr & centre$case_frac == cf & centre$metric == k]
        if (length(cc) == 1L && is.finite(cc)) cc else sp$m_cap / 2 }
      if (!feas) m0 <- NA
      m <- pmin(sp$m_cap, pmax(1L, as.integer(round(mc * factors)))); keep <- !duplicated(m)
      ok2 <- vapply(m, function(mm) min(ccg_alloc(mm, sp$shares)) >= 2, logical(1))
      if (any(keep & !ok2)) dropped[[length(dropped) + 1L]] <- data.frame(tier = tr, cf = cf, metric = k, m = m[keep & !ok2])
      keep <- keep & ok2
      jobs[[length(jobs) + 1L]] <- data.frame(tier = rep(tr, sum(keep)), cf = rep(cf, sum(keep)), metric = rep(k, sum(keep)), m_closed = rep(m0, sum(keep)),
                                              factor = factors[keep], m = m[keep], width_target = rep(unname(tiers[[tr]][k]), sum(keep)),
                                              m_centre = rep(mc, sum(keep)), source = rep("main", sum(keep)), stringsAsFactors = FALSE)
    }
  }
  jobs <- do.call(rbind, jobs); rownames(jobs) <- NULL
  if (!nrow(jobs)) stop("no admissible subcohort size to simulate: at every candidate size the allocation gives some stratum fewer than two members")
  if (nrow(jobs) >= JOB_OFFSET) stop("too many sizes: reduce the number of width sets, case fractions or factors")
  jobs$seed_job <- seq_len(nrow(jobs)); jobs$run <- jobs$cf %in% run_cf
  if (!any(jobs$run)) stop("no admissible subcohort size to simulate for the requested case fractions")
  jobs$truth <- unname(ref$truth[jobs$metric])
  jobs$width_closed <- vapply(seq_len(nrow(jobs)), function(j) 3.92 * sqrt(ref$Vfull[[jobs$metric[j]]] +
    ccg_variance(ref$parts, sp, jobs$m[j], jobs$cf[j])$total[[jobs$metric[j]]]), numeric(1))
  if (verbose) cat(sprintf("simulation route (%s): %d sizes in the first set, %d repetitions, %d worker(s)\n", ref$outcome, sum(jobs$run), B, cores))

  W <- ref[c("N", "lp", "risk", "q", "pt", "t0", "admin", "gen_lp")]
  cl <- .sim_cluster(cores); on.exit(.sim_cluster_stop(cl), add = TRUE)
  A <- .sim_run(cl, ref$outcome, W, jobs, sp, seeds, B, fullmax = if (full_cohort) B else 0L, verbose = verbose)

  # ---- groups whose probability target lies beyond the first set of sizes: second set ----
  s1 <- .sim_summary(A, NULL, prob, nboot = 0L, mcap = sp$m_cap)
  ext <- unique(s1$sizes[s1$sizes$status_main_sizes_only == "beyond simulated sizes", c("tier", "cf", "metric")])
  E <- NULL
  if (nrow(ext)) {
    ejobs <- .sim_ext_jobs(jobs, ext, names(tiers), case_frac, sp, extend, ref, JOB_OFFSET)
    if (!is.null(ejobs)) {
      if (verbose) cat(sprintf("probability target beyond the first set for %d group(s): %d larger sizes\n", nrow(ext), nrow(ejobs)))
      E <- .sim_run(cl, ref$outcome, W, ejobs, sp, seeds, B, fullmax = 0L, verbose = verbose)
      stopifnot(identical(A$r, E$r), identical(A$D, E$D))
    }
  }
  out <- .sim_summary(A, E, prob, nboot = as.integer(nboot), mcap = sp$m_cap)
  if (any(out$points$interval_unavailable >= B))
    warning(sprintf("at %d of the simulated sizes no repetition gave a usable sample and interval (see `points`, columns `unusable_draws` and `interval_unavailable`); the sizes reported for those measures rest on the other simulated sizes only",
                    sum(out$points$interval_unavailable >= B)))
  res <- list(sizes = out$sizes, points = out$points, jobs = rbind(jobs, if (!is.null(E)) E$jobs), dropped = if (length(dropped)) do.call(rbind, dropped),
              outcome = ref$outcome, N = ref$N, B = B, prob = prob, seeds = seeds, call = match.call())
  if (keep_draws) res$draws <- list(main = A, extra = E)
  structure(res, class = "cc_val_sim")
}

# second set of sizes: `extend` times the grid centre, above the largest size of the first set, for the groups in `ext`
# (data frame with tier, cf, metric); the groups are taken in the order of the first set and the jobs are numbered from
# job_offset + 1, which fixes their sampling seeds
.sim_ext_jobs <- function(jobs, ext, tier_names, case_frac, sp, extend, ref, job_offset = 300L) {
  ex <- list()
  for (tr in tier_names) for (cf in case_frac) for (k in MET) {
    if (!any(ext$tier == tr & ext$cf == cf & ext$metric == k)) next
    g <- jobs[jobs$tier == tr & jobs$cf == cf & jobs$metric == k, ]; mc <- g$m_centre[1L]
    m <- pmin(sp$m_cap, pmax(1L, as.integer(round(mc * extend)))); keep <- !duplicated(m) & m > max(g$m)
    ok2 <- vapply(m, function(mm) min(ccg_alloc(mm, sp$shares)) >= 2, logical(1)); keep <- keep & ok2
    if (any(keep)) ex[[length(ex) + 1L]] <- data.frame(tier = rep(tr, sum(keep)), cf = rep(cf, sum(keep)), metric = rep(k, sum(keep)),
      m_closed = rep(g$m_closed[1L], sum(keep)), factor = extend[keep], m = m[keep], width_target = rep(g$width_target[1L], sum(keep)),
      m_centre = rep(mc, sum(keep)), source = rep("extra", sum(keep)), stringsAsFactors = FALSE)
  }
  if (!length(ex)) return(NULL)
  ejobs <- do.call(rbind, ex); rownames(ejobs) <- NULL; stopifnot(nrow(ejobs) <= 199L)
  ejobs$seed_job <- job_offset + seq_len(nrow(ejobs)); ejobs$run <- TRUE; ejobs$truth <- unname(ref$truth[ejobs$metric])
  ejobs$width_closed <- vapply(seq_len(nrow(ejobs)), function(j) 3.92 * sqrt(ref$Vfull[[ejobs$metric[j]]] +
    ccg_variance(ref$parts, sp, ejobs$m[j], ejobs$cf[j])$total[[ejobs$metric[j]]]), numeric(1))
  ejobs
}

# ---- workers ---------------------------------------------------------------------------------------------------------------
.sim_state <- new.env(parent = emptyenv())
.sim_set_state <- function(x) { for (n in names(x)) assign(n, x[[n]], envir = .sim_state); NULL }
.sim_cluster <- function(cores) {
  if (cores <= 1L) return(NULL)
  cl <- parallel::makeCluster(cores)
  # the workers must see the library that holds this package before any package function is sent to them; this first
  # function is given the global environment so that sending it does not itself require the package on the worker
  init <- function(lp) { .libPaths(lp); NULL }; environment(init) <- globalenv()
  parallel::clusterCall(cl, init, .libPaths())
  cl
}
.sim_cluster_stop <- function(cl) if (!is.null(cl)) try(parallel::stopCluster(cl), silent = TRUE)

# one design variance term: stratified simple random sampling within outcome-by-stratum cells
cell_variance <- function(psi, code, y, Dh, Nh) {
  n <- sum(Nh); v <- 0
  for (h in seq_along(Nh)) for (ca in c(FALSE, TRUE)) {
    pop <- if (ca) Dh[h] else Nh[h] - Dh[h]; ix <- which(code == h & y == ca)
    if (pop == 0 || length(ix) == pop) next
    if (length(ix) < 2) return(NA_real_)
    v <- v + (pop / n)^2 * (1 / length(ix) - 1 / pop) * var(psi[ix])
  }
  v
}

# One repetition: regenerate the reference outcomes, then, for every size,
# draw a case-cohort sample, estimate the measures and compute each sample's own variance estimate.
.sim_rep <- function(r) {
  outcome <- .sim_state$outcome; W <- .sim_state$W; jobs <- .sim_state$jobs; sp <- .sim_state$sp; nj <- nrow(jobs)
  seeds <- .sim_state$seeds; FULLMAX <- .sim_state$fullmax
  set.seed(seeds$outcome + r)
  fmsg <- 0L
  fullcount <- function(expr) withCallingHandlers(expr,
    message = function(e) { fmsg <<- fmsg + 1L; invokeRestart("muffleMessage") },
    warning = function(e) { fmsg <<- fmsg + 1L; invokeRestart("muffleWarning") })
  if (outcome == "binary") {
    y <- as.logical(rbinom(W$N, 1, W$q)); tm <- NULL; Fr <- mean(y); kap <- NA_real_; phiO <- as.numeric(y) / Fr - 1
    full <- if (r <= FULLMAX) fullcount(binary_est(y, W$lp, W$risk, W$pt, O = sum(y), N = W$N)) else setNames(rep(NA_real_, 4), MET)
  } else {
    cn <- .draw_censoring(W$admin, W$N); te <- rexp(W$N, exp(W$gen_lp) / W$t0)
    tm <- pmin(te, cn, W$t0); y <- te <= pmin(cn, W$t0)
    km <- km_individual_if(tm, y); Fr <- km$F; phiO <- km$psi / Fr; kap <- (1 - mean(y)) / mean(y) * W$pt / (1 - W$pt)
    full <- if (r <= FULLMAX) fullcount(ccg_estimates(tm, y, W$lp, W$risk, Fr, W$pt, kap, fast_cox = TRUE)) else
      setNames(rep(NA_real_, 4), MET)
  }
  Dh <- tabulate(sp$code[y], sp$H); sphi2 <- sum(phiO^2)
  cc <- vd <- vf <- rep(NA_real_, nj); meas <- rep(NA_integer_, nj); unus <- nmsg <- nwarn <- rep(0L, nj)
  for (cf in unique(jobs$cf[jobs$run])) for (mm in unique(jobs$m[jobs$run & jobs$cf == cf])) {
    jj <- which(jobs$run & jobs$cf == cf & jobs$m == mm); metrics <- unique(jobs$metric[jj])
    seed <- seeds$sample + 100000L * (jobs$seed_job[jj[1]] - 1L) + r
    ds <- ccg_draw(seed, sp, mm, y, cf, "fixed", allow_invalid = TRUE); meas[jj] <- ds$n_measured
    if (!ds$usable) { unus[jj] <- 1L; next }
    withCallingHandlers({
      ii <- ds$sel; ys <- y[ii]; lp <- W$lp[ii]; p <- W$risk[ii]; w <- ds$w; code <- sp$code[ii]
      b <- if (outcome == "tte") ccg_estimates(tm[ii], ys, lp, p, Fr, W$pt, kap, w, metrics, TRUE) else
        binary_est(ys, lp, p, W$pt, w, sum(y), W$N, metrics)
      cc[jj] <- b[jobs$metric[jj]]
      theta <- setNames(rep(NA_real_, 4), MET); theta[metrics] <- b[metrics]
      # the sample's own variance estimate, by measure
      if (any(c("cstat", "snb") %in% metrics)) {
        ss <- tryCatch(weighted_sample_precision(w, ys, lp, p, theta, code, Dh, sp$Nh, W$pt), error = function(e) NULL)
        if (!is.null(ss)) for (k in intersect(c("cstat", "snb"), metrics)) {
          j <- jj[jobs$metric[jj] == k]; vd[j] <- ss$Vd[k]; vf[j] <- ss$Vfull[k] }
      }
      if ("slope" %in% metrics && is.finite(theta["slope"])) {
        ss <- tryCatch(weighted_slope_precision(outcome, if (outcome == "tte") tm[ii] else NULL, ys, lp, w,
                                                theta["slope"], code, Dh, sp$Nh), error = function(e) NULL)
        if (!is.null(ss)) { j <- jj[jobs$metric[jj] == "slope"]; vd[j] <- ss$Vdesign; vf[j] <- ss$Vfull_iid }
      }
      if ("oe" %in% metrics && is.finite(theta["oe"])) {
        meanp <- sum(w * p) / W$N; pp <- (p - meanp) / meanp; j <- jj[jobs$metric[jj] == "oe"]
        vd[j] <- cell_variance(-pp, code, ys, Dh, sp$Nh)
        vf[j] <- (sphi2 + sum(w * pp^2) - 2 * sum(w * phiO[ii] * pp)) / W$N^2
      }
    }, message = function(e) { nmsg[jj] <<- nmsg[jj] + 1L; invokeRestart("muffleMessage") },
       warning = function(e) { nwarn[jj] <<- nwarn[jj] + 1L; invokeRestart("muffleWarning") })
  }
  list(full = full[MET], cc = cc, vd = vd, vf = vf, meas = meas, unus = unus, nmsg = nmsg, nwarn = nwarn, fmsg = fmsg, D = sum(y))
}

.sim_run <- function(cl, outcome, W, jobs, sp, seeds, B, fullmax, verbose) {
  state <- list(outcome = outcome, W = W, jobs = jobs, sp = sp, seeds = seeds, fullmax = fullmax)
  rr <- seq_len(B); tic <- proc.time()[3]
  if (is.null(cl)) {
    on.exit(.clear_worker_state(.sim_state), add = TRUE)
    .sim_set_state(state)
    res <- lapply(rr, .sim_rep)
  } else {
    parallel::clusterCall(cl, .sim_set_state, state)
    res <- parallel::parLapplyLB(cl, rr, .sim_rep)
  }
  if (verbose) cat(sprintf("  %d repetitions x %d sizes done in %.1f min\n", B, sum(jobs$run), (proc.time()[3] - tic) / 60))
  bind <- function(nm) do.call(rbind, lapply(res, `[[`, nm))
  list(jobs = jobs, r = rr, full = bind("full"), cc = bind("cc"), vd = bind("vd"), vf = bind("vf"), meas = bind("meas"),
       unus = bind("unus"), nmsg = bind("nmsg"), nwarn = bind("nwarn"), fmsg = vapply(res, `[[`, integer(1), "fmsg"),
       D = vapply(res, `[[`, numeric(1), "D"))
}

# ---- reading the sizes from the simulated widths ---------------------------------------------------
# size at which the fitted log-value curve meets log(target); NA if it does not within the sizes
.sim_cross <- function(m, val, target) {
  if (any(!is.finite(val)) || any(val <= 0) || length(m) < 4) return(NA_real_)
  x <- log(m); co <- unname(coef(lm(log(val) ~ x + I(x^2)))); a <- co[3]; b <- co[2]; c0 <- co[1] - log(target)
  rt <- if (abs(a) < 1e-12) -c0 / b else { disc <- b^2 - 4 * a * c0; if (disc < 0) return(NA_real_); (-b + c(-1, 1) * sqrt(disc)) / (2 * a) }
  rt <- rt[rt >= min(x) & rt <= max(x) & (b + 2 * a * rt) < 0]
  if (length(rt)) exp(rt[1]) else NA_real_
}
# log-linear interpolation between the two neighbouring sizes that bracket the target
.sim_interp <- function(m, val, target) {
  j <- which(val <= target)[1]; if (is.na(j) || j == 1) return(NA_real_)
  exp(log(m[j - 1]) + (log(val[j - 1]) - log(target)) / (log(val[j - 1]) - log(val[j])) * (log(m[j]) - log(m[j - 1])))
}
# returns c(size, rule code: 1 main, 2 near6)
.sim_solve1 <- function(m, qw, nmain, tw) {
  a <- .sim_cross(m[seq_len(nmain)], qw[seq_len(nmain)], tw); if (is.finite(a)) return(c(a, 1))
  if (length(m) == nmain) return(c(NA_real_, NA_real_))
  i0 <- .sim_interp(m, qw, tw); if (!is.finite(i0)) return(c(NA_real_, NA_real_))
  near <- sort(order(abs(log(m) - log(i0)))[1:6]); c(.sim_cross(m[near], qw[near], tw), 2)
}
.sim_widths <- function(X) {
  ok <- is.finite(X$cc) & is.finite(X$vd) & is.finite(X$vf) & X$vd >= 0 & X$vf >= 0 & (X$vd + X$vf) > 0
  list(ok = ok, wd = 3.92 * sqrt(ifelse(ok, X$vd + X$vf, NA_real_)), wf = 3.92 * sqrt(ifelse(ok, X$vf, NA_real_)))
}
.sim_summary <- function(A, E, prob, nboot, mcap) {
  wa <- .sim_widths(A); we <- if (!is.null(E)) .sim_widths(E); R <- nrow(A$cc); run <- as.logical(A$jobs$run)
  boot <- nboot > 0L
  if (boot) { set.seed(20261117); idx_mean <- replicate(nboot, sample.int(R, R, TRUE), simplify = FALSE)
              set.seed(20261120); idx <- replicate(nboot, sample.int(R, R, TRUE), simplify = FALSE) }
  grp <- unique(A$jobs[run, c("tier", "cf", "metric")]); res <- list(); pts <- list()
  for (g in seq_len(nrow(grp))) {
    ja <- which(run & A$jobs$tier == grp$tier[g] & A$jobs$cf == grp$cf[g] & A$jobs$metric == grp$metric[g]); k <- grp$metric[g]
    m <- A$jobs$m[ja]; x <- wa$wd[, ja, drop = FALSE]; xf <- wa$wf[, ja, drop = FALSE]; nmain <- length(ja); src <- rep("main", nmain)
    cc <- A$cc[, ja, drop = FALSE]; okm <- wa$ok[, ja, drop = FALSE]
    unus <- colSums(A$unus[, ja, drop = FALSE]); nmsg <- colSums(A$nmsg[, ja, drop = FALSE]); nwarn <- colSums(A$nwarn[, ja, drop = FALSE])
    tw <- A$jobs$width_target[ja[1]]; m0 <- A$jobs$m_closed[ja[1]]; truth <- A$jobs$truth[ja[1]]; wcl <- A$jobs$width_closed[ja]
    if (!is.null(E)) { jb <- which(E$jobs$tier == grp$tier[g] & E$jobs$cf == grp$cf[g] & E$jobs$metric == grp$metric[g])
      if (length(jb)) { stopifnot(all(E$jobs$m[jb] > max(m))); m <- c(m, E$jobs$m[jb]); x <- cbind(x, we$wd[, jb, drop = FALSE])
        xf <- cbind(xf, we$wf[, jb, drop = FALSE]); src <- c(src, rep("extra", length(jb))); cc <- cbind(cc, E$cc[, jb, drop = FALSE])
        okm <- cbind(okm, we$ok[, jb, drop = FALSE]); unus <- c(unus, colSums(E$unus[, jb, drop = FALSE]))
        nmsg <- c(nmsg, colSums(E$nmsg[, jb, drop = FALSE])); nwarn <- c(nwarn, colSums(E$nwarn[, jb, drop = FALSE]))
        wcl <- c(wcl, E$jobs$width_closed[jb]) } }
    im <- seq_len(nmain); mw <- colMeans(x, na.rm = TRUE)
    mm <- .sim_cross(m[im], mw[im], tw)
    btm <- if (boot) vapply(idx_mean, function(ix) .sim_cross(m[im], colMeans(x[ix, im, drop = FALSE], na.rm = TRUE), tw), numeric(1)) else NA_real_
    sh <- colMeans(x <= tw, na.rm = TRUE); hi <- which.max(m); him <- which.max(m[im]); j1 <- if (is.finite(m0)) which.min(abs(m - m0)) else NA
    cover <- colMeans(ifelse(okm, abs(cc - truth) <= x / 2, FALSE))
    pp <- data.frame(tier = grp$tier[g], cf = grp$cf[g], metric = k, width_target = tw, truth = truth, m_closed = m0, m = m, source = src,
                     R = R, width_closed = wcl, mean_ci_width = mw, share_within_target = sh, ci_coverage = cover, unusable_draws = unus,
                     interval_unavailable = colSums(!okm), fit_messages = nmsg, fit_warnings = nwarn, stringsAsFactors = FALSE)
    fkk <- A$full[is.finite(A$full[, k]), k]
    for (P in prob) {
      qf <- function(z) apply(z, 2, quantile, probs = P, na.rm = TRUE, names = FALSE)
      qw <- qf(x); s1 <- .sim_solve1(m, qw, nmain, tw); pp[[sprintf("q%02.0f_ci_width", 100 * P)]] <- qw
      bt <- if (boot) vapply(idx, function(ix) .sim_solve1(m, qf(x[ix, , drop = FALSE]), nmain, tw)[1], numeric(1)) else NA_real_
      qfull <- quantile(xf[, hi], P, na.rm = TRUE, names = FALSE)
      lom <- which.min(m[im])
      status <- if (is.finite(s1[1])) "reached" else if (isTRUE(qw[hi] > tw) && (m[hi] >= mcap || isTRUE(qfull > tw))) "not reachable" else "beyond simulated sizes"
      s1m <- .sim_cross(m[im], qw[im], tw); qfullm <- quantile(xf[, him], P, na.rm = TRUE, names = FALSE)
      status_main <- if (is.finite(s1m)) "reached" else if (isTRUE(qw[him] > tw) && (m[him] >= mcap || isTRUE(qfullm > tw))) "not reachable" else "beyond simulated sizes"
      # no crossing because the target is already met at the smallest simulated size: nothing larger is needed
      if (status == "beyond simulated sizes" && isTRUE(qw[lom] <= tw)) status <- "met at the smallest simulated size"
      if (status_main == "beyond simulated sizes" && isTRUE(qw[lom] <= tw)) status_main <- "met at the smallest simulated size"
      res[[length(res) + 1L]] <- data.frame(tier = grp$tier[g], cf = grp$cf[g], metric = k, width_target = tw, truth = truth, prob = P, R = R,
        m_closed = m0, m_mean = mm, m_mean_lo95 = if (boot) unname(quantile(btm, .025, na.rm = TRUE)) else NA_real_,
        m_mean_hi95 = if (boot) unname(quantile(btm, .975, na.rm = TRUE)) else NA_real_, mean_boot_no_crossing = if (boot) sum(!is.finite(btm)) else NA_integer_,
        mean_width_at_largest_m = mw[hi],
        m_prob = s1[1], m_prob_lo95 = if (boot) unname(quantile(bt, .025, na.rm = TRUE)) else NA_real_,
        m_prob_hi95 = if (boot) unname(quantile(bt, .975, na.rm = TRUE)) else NA_real_, prob_boot_no_crossing = if (boot) sum(!is.finite(bt)) else NA_integer_,
        rule = c("main", "near6")[s1[2]], m_interp = .sim_interp(m, qw, tw),
        share_within_at_closed_m = if (is.na(j1)) NA_real_ else sh[j1], coverage_at_closed_m = if (is.na(j1)) NA_real_ else cover[j1],
        n_sizes = length(m), n_sizes_main = nmain, m_largest = m[hi], share_within_at_largest_m = sh[hi], q_width_at_largest_m = qw[hi],
        q_fullpart_width_at_largest_m = qfull, status = status, status_main_sizes_only = status_main,
        full_cohort_mean_estimate = if (length(fkk)) mean(fkk) else NA_real_, R_full = length(fkk),
        max_unusable_draws = max(unus), max_interval_unavailable = max(colSums(!okm)), max_fit_messages = max(nmsg), max_fit_warnings = max(nwarn),
        stringsAsFactors = FALSE)
    }
    pts[[length(pts) + 1L]] <- pp
  }
  list(sizes = do.call(rbind, res), points = do.call(rbind, pts))
}
