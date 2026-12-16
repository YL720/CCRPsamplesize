#' Case-mix input for the development calculation
#'
#' Describes what is known at the design stage about the joint distribution
#' of the predictors (the case-mix). Choose one of three input types.
#' \describe{
#'   \item{\code{"normal"}}{only the number of predictor parameters is known;
#'     the predictors are taken as independent standard normal variables.}
#'   \item{\code{"marginal"}}{the marginal distribution of each predictor is
#'     known: continuous variables are generated as normal with the supplied
#'     mean and standard deviation, binary variables as Bernoulli and
#'     categorical variables with the supplied category frequencies,
#'     independently of each other.}
#'   \item{\code{"rows"}}{predictor values of a sample from the target
#'     population (a pilot study) are available; whole rows are resampled
#'     with replacement, which keeps the categories, correlations and sparse
#'     cells of those rows.}
#' }
#' Only predictor values are used; no outcome is taken from the pilot study.
#'
#' @param pilot A data frame of predictor values with one row per person:
#'   numeric columns (a column with values 0 and 1 only is treated as binary)
#'   and factors. Needed for \code{type = "rows"}; for \code{type =
#'   "marginal"} its means, standard deviations and frequencies are used
#'   unless \code{marginals} is given. Factor levels that do not occur are
#'   dropped; a column that is constant is refused, because no coefficient
#'   could be estimated for it.
#' @param type Level of knowledge about the case-mix.
#' @param n_par Number of predictor parameters, for \code{type = "normal"}.
#' @param marginals For \code{type = "marginal"} without a pilot study: a
#'   named list with one entry per predictor, \code{c(mean = , sd = )} for a
#'   continuous variable, a single probability strictly between 0 and 1 for
#'   a binary variable, or a vector of positive category frequencies (summing
#'   to 1) for a categorical one, whose first category is the reference.
#' @return An object of class \code{cc_predictors}, to be passed to
#'   \code{\link{cc_dev_size}}.
#' @examples
#' cc_predictors(type = "normal", n_par = 9)
#' cc_predictors(type = "marginal",
#'               marginals = list(age = c(mean = 52, sd = 10), female = 0.6,
#'                                smoking = c(never = 0.6, former = 0.1, current = 0.3)))
#' @export
cc_predictors <- function(pilot = NULL, type = c("rows", "marginal", "normal"), n_par = NULL, marginals = NULL) {
  type <- match.arg(type)
  if (type == "normal") {
    if (is.null(n_par) || length(n_par) != 1L || !is.finite(n_par) || n_par < 1 || n_par != round(n_par)) stop("`n_par` must be the number of predictor parameters")
    p <- as.integer(n_par); gen <- function(n) matrix(rnorm(n * p), n, p)
    environment(gen) <- list2env(list(p = p), parent = environment(cc_predictors))
    return(structure(list(type = type, p = p, gen = gen, strata_ok = FALSE), class = "cc_predictors"))
  }
  if (type == "rows") {
    if (is.null(pilot)) stop("`pilot` is required for type = \"rows\"")
    Xp <- if (is.matrix(pilot) && is.numeric(pilot)) unname(pilot) else .design_matrix(.design_frame(pilot))
    if (anyNA(Xp) || nrow(Xp) < 2L) stop("`pilot` must be complete and have at least two rows")
    if (any(apply(Xp, 2, function(z) all(z == z[1])))) stop("a predictor column of `pilot` is constant; remove it")
    gen <- function(n) Xp[sample.int(nrow(Xp), n, replace = TRUE), , drop = FALSE]
    environment(gen) <- list2env(list(Xp = Xp), parent = environment(cc_predictors))
    return(structure(list(type = type, p = ncol(Xp), gen = gen, n_pilot = nrow(Xp), strata_ok = TRUE), class = "cc_predictors"))
  }
  if (is.null(marginals)) {
    if (is.null(pilot)) stop("type = \"marginal\" needs `pilot` or `marginals`")
    df <- .design_frame(pilot)
    spec <- lapply(df, function(x) {
      if (is.factor(x)) list(kind = "categorical", levels = levels(x), probs = as.numeric(prop.table(table(x))))
      else if (all(x %in% c(0, 1))) list(kind = "binary", p = mean(x))
      else list(kind = "normal", mean = mean(x), sd = sd(x)) })
    bad <- vapply(spec, function(z) switch(z$kind, normal = !is.finite(z$sd) || z$sd <= 0, binary = z$p <= 0 || z$p >= 1, categorical = length(z$levels) < 2L), logical(1))
    if (any(bad)) stop("constant column(s) in `pilot`: ", paste(names(spec)[bad], collapse = ", "))
  } else {
    if (!is.list(marginals) || is.null(names(marginals)) || any(names(marginals) == "")) stop("`marginals` must be a named list")
    spec <- lapply(marginals, function(z) {
      if (!is.numeric(z) || any(!is.finite(z))) stop("entries of `marginals` must be numeric")
      if (length(z) == 2L && setequal(names(z), c("mean", "sd"))) { if (z[["sd"]] <= 0) stop("`sd` in `marginals` must be positive")
        list(kind = "normal", mean = z[["mean"]], sd = z[["sd"]]) }
      else if (length(z) == 1L && z > 0 && z < 1) list(kind = "binary", p = unname(z))
      else if (length(z) >= 2L && all(z > 0) && abs(sum(z) - 1) < 1e-8)
        list(kind = "categorical", levels = if (is.null(names(z))) as.character(seq_along(z)) else names(z), probs = as.numeric(z))
      else stop("each entry of `marginals` must be c(mean = , sd = ), one probability strictly between 0 and 1, or positive category frequencies summing to 1") })
  }
  gen <- function(n) {
    df <- vector("list", length(spec)); names(df) <- names(spec)
    for (j in seq_along(spec)) { z <- spec[[j]]
      df[[j]] <- switch(z$kind, normal = rnorm(n, z$mean, z$sd), binary = rbinom(n, 1, z$p),
                        categorical = factor(sample(z$levels, n, TRUE, z$probs), levels = z$levels)) }
    .design_matrix(as.data.frame(df, stringsAsFactors = FALSE))
  }
  environment(gen) <- list2env(list(spec = spec), parent = environment(cc_predictors))
  p <- sum(vapply(spec, function(z) if (z$kind == "categorical") length(z$levels) - 1L else 1L, integer(1)))
  structure(list(type = type, p = as.integer(p), gen = gen, marginals = spec, strata_ok = TRUE), class = "cc_predictors")
}

#' @export
print.cc_predictors <- function(x, ...) {
  cat(sprintf("Case-mix input: %s, %d predictor parameters%s\n",
              switch(x$type, normal = "independent standard normal predictors", marginal = "independent draws from the marginal distributions",
                     rows = "rows resampled from a pilot study"), x$p,
              if (!is.null(x$n_pilot)) sprintf(" (pilot study of %d)", x$n_pilot) else ""))
  invisible(x)
}

# pilot data as a data frame of numeric columns and factors; design matrix without intercept and without names
.design_frame <- function(df) {
  if (is.matrix(df)) df <- as.data.frame(df)
  if (!is.data.frame(df) || !ncol(df)) stop("`pilot` must be a data frame of predictor values")
  for (j in seq_along(df)) { x <- df[[j]]
    if (is.logical(x)) df[[j]] <- as.numeric(x) else if (is.character(x)) df[[j]] <- factor(x) else if (is.factor(x)) df[[j]] <- droplevels(x)
    else if (!is.numeric(x) && !is.factor(x)) stop("columns of `pilot` must be numeric, logical, character or factor") }
  if (anyNA(df)) stop("`pilot` must be complete")
  one <- vapply(df, function(x) is.factor(x) && nlevels(x) < 2L, logical(1))
  if (any(one)) stop("constant column(s) in `pilot`: ", paste(names(df)[one], collapse = ", "))
  df
}
.design_matrix <- function(df) unname(model.matrix(~ ., df)[, -1, drop = FALSE])

#' Subcohort size for developing a prediction model under case-cohort sampling
#'
#' The closed-form sample size criteria for model development do not carry
#' over to a design-weighted fit in a case-cohort sample, so the subcohort
#' size is found by simulation, following the framework of Riley et al.
#' (2026) with the sampling and fitting steps specialised to case-cohort
#' sampling. The criterion is the assurance: the probability that the
#' calibration slope of the developed model, evaluated against the true risks
#' in a large target population, lies in \code{band}.
#'
#' One replicate: predictors of a cohort of \code{n_cohort} are generated
#' from \code{predictors}; outcomes are generated from the reference model; a
#' case-cohort sample is drawn at subcohort size \eqn{m}; the model is fitted
#' with the design weights (non-cases of the subcohort \eqn{N_{0h}/n_{0h}},
#' cases 1, or \eqn{D_h/d_h} when only some cases are measured) by weighted
#' logistic regression or by a weighted Cox model with follow-up truncated at
#' \code{t0}; and the calibration slope of the fitted linear predictor is
#' computed in the target population (logit link for a binary outcome,
#' complementary log-log link for the risk by \code{t0}). A replicate whose
#' fit fails or whose slope is not finite counts as outside the band.
#'
#' Reference model: equal coefficients on the standardised predictors,
#' scaled so that the expected C statistic in the target population equals
#' \code{cstat}; the intercept (binary) is set so that the mean risk equals
#' \code{n_cases / n_cohort}; for a time-to-event outcome the event times are
#' Weibull with the given \code{shape} (exponential by default) and the scale
#' is solved so that the expected number of events observed by \code{t0},
#' under censoring times resampled from \code{censoring}, equals
#' \code{n_cases}.
#'
#' Search: bisection on \eqn{\log m} between \code{lower} and the whole
#' cohort. At each step the assurance is estimated at the geometric midpoint
#' with \code{B} replicates; the midpoint replaces the upper limit if the
#' target is reached and the lower limit otherwise; the search stops when the
#' ratio of the limits is at most 1.1 or they are adjacent integers.
#' The whole cohort is evaluated
#' only when every midpoint fails. The reported size is the smallest evaluated
#' size at which the assurance reached the target (first passing). It is then
#' re-estimated once with independent replicates. The same replicate seeds
#' are used at every size.
#'
#' @param outcome \code{"binary"} or \code{"tte"} (time-to-event).
#' @param n_cohort Size of the cohort in which the model is to be developed.
#' @param n_cases Anticipated number of cases by \code{t0} in that cohort.
#' @param cstat Anticipated C statistic of the model.
#' @param predictors Case-mix input from \code{\link{cc_predictors}}.
#' @param strata For a stratified subcohort: a list with \code{column}, the
#'   column of the generated predictor matrix that carries the stratification
#'   variable (the matrix has one column per predictor parameter, in the
#'   order of the predictors, a factor being expanded into indicator
#'   columns), and \code{breaks}, the cut points: the first must be
#'   \code{-Inf} and the last \code{Inf}, and stratum \eqn{h} is the interval
#'   \eqn{(b_h, b_{h+1}]}. The subcohort is allocated to strata in proportion
#'   to their sizes. \code{NULL} for no stratification.
#' @param case_frac Fraction of the cases outside the subcohort that is
#'   measured (1: all cases). A fixed number, the rounded fraction, is drawn
#'   at random from all cases outside the subcohort taken together, also
#'   when the subcohort is stratified (for validation,
#'   \code{\link{cc_val_size}} draws a fixed number within each stratum); the
#'   case weights are \eqn{D_h/d_h} in both.
#' @param censoring Time-to-event only: follow-up times of cohort members
#'   without an event. A single value gives fixed follow-up for everyone.
#'   Longer vectors are resampled with replacement.
#' @param t0 Time-to-event only: prediction horizon.
#' @param shape Time-to-event only: Weibull shape of the event times.
#' @param assurance Target probability.
#' @param band Acceptable range of the calibration slope.
#' @param B Number of replicates per subcohort size.
#' @param n_target Size of the target population in which the slope is
#'   evaluated.
#' @param lower Lower limit of the search.
#' @param rules \code{"first_passing"} (default), or \code{"all"} to add two
#'   other readings of the same search: a probit interpolation between the
#'   two evaluated sizes that bracket the target, and a margin rule, the
#'   smallest size at which the lower 95\% bootstrap limit of a pooled probit
#'   fit reaches the target.
#' @param confirm Re-estimate the assurance at each reported size with
#'   independent replicates.
#' @param all_measured Also estimate the assurance with every cohort member
#'   measured, the upper limit that no subcohort can exceed, when the search
#'   itself did not reach the whole cohort.
#' @param sizes Optional subcohort sizes. When given, no search is made: the
#'   assurance is estimated at these sizes, for example at the size of a
#'   subcohort that already exists.
#' @param seed An integer from 1 to 2000, or a list with elements
#'   \code{population}, \code{replicate}, \code{confirm} and \code{boot}:
#'   the target population is generated with seed \code{population};
#'   replicate \code{r} uses \code{replicate + r}; the re-estimate of rule
#'   \code{k} (1 first passing, 2 interpolation, 3 margin) uses
#'   \code{confirm + max(2000, B) * k + r}; the bootstrap of the margin rule
#'   uses \code{boot}. An integer \code{seed} stands for \code{population =
#'   seed}, \code{replicate = seed * 1e6}, \code{confirm = seed * 1e6 + 5e5}
#'   and \code{boot = seed + 20261117}. The function calls \code{set.seed}.
#' @param cores Number of worker processes.
#' @param verbose Print progress.
#'
#' @return An object of class \code{cc_dev_size}: a list with
#'   \code{n_subcohort} (first passing; \code{NA} when the target is not
#'   attained even with everyone measured or, with \code{sizes}, when none of
#'   the given sizes reaches it), \code{sizes} (one row per
#'   reading rule, with the re-estimated assurance and its exact 95\%
#'   interval), \code{search} (every evaluated size with its assurance and
#'   the mean and standard deviation of the slope),
#'   \code{assurance_all_measured}, the \code{reference} model and the inputs.
#' @references Riley RD, et al. A general sample size framework for
#'   developing or updating a clinical prediction model. BMC Med Res Methodol
#'   2026;26:121.
#' @seealso \code{\link{cc_predictors}}
#' @examples
#' \donttest{
#' dev <- cc_dev_size("binary", n_cohort = 20000, n_cases = 600, cstat = 0.75,
#'                    predictors = cc_predictors(type = "normal", n_par = 5),
#'                    B = 100, n_target = 20000)
#' dev
#' }
#' @export
cc_dev_size <- function(outcome = c("binary", "tte"), n_cohort, n_cases, cstat, predictors,
                        strata = NULL, case_frac = 1, censoring = NULL, t0 = NULL, shape = 1,
                        assurance = 0.80, band = c(0.9, 1.1), B = 1000L, n_target = 100000L, lower = 100L,
                        rules = c("first_passing", "all"), confirm = TRUE, all_measured = FALSE, sizes = NULL,
                        seed = 1L, cores = 1L, verbose = TRUE) {
  outcome <- match.arg(outcome); rules <- match.arg(rules)
  if (outcome == "binary" && (!is.null(censoring) || !is.null(t0) || !isTRUE(all.equal(shape, 1))))
    stop("`censoring`, `t0` and `shape` belong to a time-to-event outcome: set outcome = \"tte\"")
  if (!inherits(predictors, "cc_predictors")) stop("`predictors` must come from cc_predictors()")
  num1 <- function(x) length(x) == 1L && is.numeric(x) && is.finite(x)
  if (!num1(n_cohort) || n_cohort != round(n_cohort) || n_cohort < 50) stop("`n_cohort` must be the cohort size")
  if (!num1(n_cases) || n_cases <= 1 || n_cases >= n_cohort) stop("`n_cases` must be the anticipated number of cases")
  if (!num1(cstat) || cstat <= 0.5 || cstat >= 1) stop("`cstat` must lie between 0.5 and 1")
  if (!num1(assurance) || assurance <= 0 || assurance >= 1) stop("`assurance` must lie strictly between 0 and 1")
  if (length(band) != 2L || any(!is.finite(band)) || band[1] >= band[2]) stop("`band` must be two increasing numbers")
  if (!num1(case_frac) || case_frac <= 0 || case_frac > 1) stop("`case_frac` must be in (0, 1]")
  B <- as.integer(B); Nc <- as.integer(n_cohort); NT <- as.integer(n_target); LO0 <- as.integer(lower)
  stopifnot(B >= 2L, B <= 99999L, NT >= 1000L, LO0 >= 2L, LO0 < Nc, cores >= 1)
  D <- n_cases; pii <- D / Nc; CANT <- cstat; TGT <- assurance; CF <- case_frac; SHAPE <- shape; T0 <- t0
  if (is.null(strata)) { H <- 1L; cuts <- NULL; scol <- NA_integer_ } else {
    if (!is.list(strata) || !all(c("column", "breaks") %in% names(strata))) stop("`strata` must be a list with `column` and `breaks`")
    if (!isTRUE(predictors$strata_ok)) stop("stratification needs a stratification variable among the predictors (not available for type = \"normal\")")
    cuts <- strata$breaks; scol <- as.integer(strata$column); H <- length(cuts) - 1L
    if (!is.numeric(cuts) || anyNA(cuts) || H < 2L || is.unsorted(cuts, strictly = TRUE) || length(scol) != 1L || is.na(scol) || scol < 1L || scol > predictors$p)
      stop("invalid `strata`: `column` must be a column of the generated predictor matrix and `breaks` increasing cut points")
    if (cuts[1] != -Inf || cuts[length(cuts)] != Inf)
      stop("the first and last of `strata$breaks` must be -Inf and Inf, so that every generated value falls in a stratum")
  }
  if (outcome == "tte") {
    if (!num1(T0) || T0 <= 0) stop("`t0` is required for a time-to-event outcome")
    if (is.null(censoring) || !is.numeric(censoring) || !length(censoring) || any(!is.finite(censoring)) || any(censoring < 0)) stop("`censoring` must be follow-up times")
    if (!num1(SHAPE) || SHAPE <= 0) stop("`shape` must be positive")
  }
  seeds <- if (is.list(seed)) { stopifnot(all(c("population", "replicate", "confirm", "boot") %in% names(seed))); lapply(seed[c("population", "replicate", "confirm", "boot")], as.integer) } else {
    if (!num1(seed) || seed != round(seed) || seed < 1 || seed > 2000) stop("`seed` must be an integer from 1 to 2000, or a list (see the help page)")
    list(population = as.integer(seed), replicate = as.integer(seed * 1e6), confirm = as.integer(seed * 1e6 + 5e5), boot = as.integer(seed + 20261117)) }
  spacing <- max(2000L, B)
  gen <- predictors$gen

  # ---- target population and reference model ----
  root <- function(f, interval, tol) {            # as uniroot(f, interval, tol = tol); the interval is widened only if it does not bracket the root
    fl <- f(interval[1]); fu <- f(interval[2])
    if (fl * fu > 0) { interval <- c(0.02, 12); fl <- f(interval[1]); fu <- f(interval[2])
      if (fl * fu > 0) stop("the anticipated C statistic cannot be reproduced by the reference model") }
    uniroot(f, interval, f.lower = fl, f.upper = fu, tol = tol)$root
  }
  set.seed(seeds$population); X_t <- gen(NT); ref <- make_ref(X_t); lp0_t <- lp0_of(X_t, ref)
  if (outcome == "binary") {
    intercept_for <- function(s) uniroot(function(a) mean(plogis(a + s * lp0_t)) - pii, c(-30, 10))$root
    s <- root(function(s) { a <- intercept_for(s); expC(lp0_t, plogis(a + s * lp0_t)) - CANT }, c(0.3, 3), 1e-3)
    a <- intercept_for(s); mu_t <- plogis(a + s * lp0_t); Xdt <- cbind(1, X_t); sc <- NA; Cref <- expC(lp0_t, mu_t)
    F_t <- CLL_t <- LP_t <- admin <- NULL
  } else {
    admin <- censoring; cg <- cens_grid(admin, T0); scale_n <- Nc / NT
    sc_of <- function(s) solve_sc_exact(s * lp0_t, SHAPE, cg, D, scale_n)
    Cauc <- function(s) { scs <- sc_of(s); expC(lp0_t, 1 - exp(-(T0 / scs)^SHAPE * exp(s * lp0_t))) }
    s <- root(function(s) Cauc(s) - CANT, c(0.3, 2.6), 0.002); sc <- sc_of(s)
    LP_t <- s * lp0_t; F_t <- 1 - exp(-(T0 / sc)^SHAPE * exp(LP_t)); CLL_t <- SHAPE * log(T0 / sc) + LP_t
    Cref <- expC(lp0_t, F_t); a <- NA; mu_t <- Xdt <- NULL
  }
  if (verbose) cat(sprintf("development (%s): cohort %d, anticipated cases %g, %d parameters, reference C %.4f | %d strata, case fraction %g | B = %d, %d worker(s)\n",
                           outcome, Nc, D, predictors$p, Cref, H, CF, B, cores))
  state <- list(outcome = outcome, gen = gen, Nc = Nc, a = a, s = s, sc = sc, SHAPE = SHAPE, T0 = T0, Xdt = Xdt, mu_t = mu_t, X_t = X_t,
                F_t = F_t, CLL_t = CLL_t, LP_t = LP_t, admin = admin, ref = ref, H = H, CF = CF, cuts = cuts, scol = scol, p = predictors$p)
  cl <- .sim_cluster(cores); on.exit(.sim_cluster_stop(cl), add = TRUE)
  if (is.null(cl)) {
    on.exit(.clear_worker_state(.dev_state), add = TRUE)
    .dev_set_state(state)
  } else {
    parallel::clusterCall(cl, .dev_set_state, state)
  }

  seeds_eval <- seeds$replicate + seq_len(B)
  evaluate <- function(m, sds, tag) {
    t1 <- proc.time()[3]
    R <- do.call(rbind, if (is.null(cl)) lapply(sds, .dev_trial, m = m) else parallel::parLapplyLB(cl, sds, .dev_trial, m = m, chunk.size = 1))
    sl <- R[, "slope"]; succ <- sum(is.finite(sl) & sl >= band[1] & sl <= band[2])
    z <- list(m = m, slope = sl, diag = R, A = succ / length(sds), succ = succ)
    if (verbose) cat(sprintf("  %s m = %d: assurance %.3f (%d/%d), mean slope %.4f, SD %.4f, non-finite %d | %.1f min\n", tag, m, z$A, succ, length(sds),
                             mean(sl[is.finite(sl)]), sd(sl[is.finite(sl)]), sum(!is.finite(sl)), (proc.time()[3] - t1) / 60))
    z
  }
  given_sizes <- !is.null(sizes)
  ev <- if (is.null(sizes)) bisect_run(LO0, Nc, TGT, function(m) evaluate(m, seeds_eval, "search")) else {
    sizes <- sort(unique(as.integer(sizes))); stopifnot(length(sizes) >= 1L, all(sizes >= 2L), all(sizes <= Nc))
    lapply(sizes, function(m) evaluate(m, seeds_eval, "given size")) }
  ms <- vapply(ev, `[[`, 0, "m"); As <- vapply(ev, `[[`, 0, "A"); o <- order(ms); ms <- ms[o]; As <- As[o]; ev <- ev[o]
  SL <- sapply(ev, `[[`, "slope")
  rr <- .dev_rules(ms, As, SL, TGT, B, LO0, Nc, band, seeds$boot, all = rules == "all")
  rule1 <- rr$rule_m[["first_passing"]]; rule_m <- rr$rule_m; pooled_cross <- rr$pooled_cross
  rule_tab <- data.frame(rule = names(rule_m), m = unname(rule_m), confirm_assurance = NA_real_, lo95 = NA_real_, hi95 = NA_real_,
                      confirm_mean_slope = NA_real_, confirm_sd_slope = NA_real_, stringsAsFactors = FALSE)
  if (confirm) { done <- list()
    for (k in seq_along(rule_m)) if (is.finite(rule_m[k])) {
      key <- as.character(rule_m[k])
      if (is.null(done[[key]])) { z <- evaluate(as.integer(rule_m[k]), seeds$confirm + k * spacing + seq_len(B), paste0("re-estimate (", names(rule_m)[k], ")"))
        ci <- binom.test(z$succ, B)$conf.int
        done[[key]] <- c(z$A, ci[1], ci[2], mean(z$slope[is.finite(z$slope)]), sd(z$slope[is.finite(z$slope)])) }
      rule_tab[k, 3:7] <- done[[key]]
    } }
  all_m <- if (Nc %in% ms) ev[[which(ms == Nc)]] else if (all_measured) evaluate(Nc, seeds_eval, "everyone measured") else NULL
  search <- data.frame(m = ms, assurance = As, mean_slope = colMeans(SL, na.rm = TRUE), sd_slope = apply(SL, 2, sd, na.rm = TRUE),
                       nonfinite = colSums(!is.finite(SL)), mean_sampled_cases = vapply(ev, function(z) mean(z$diag[, "d_sampled"]), 0))
  structure(list(n_subcohort = if (is.na(rule1)) NA_integer_ else as.integer(rule1), sizes = rule_tab, search = search,
                 assurance_all_measured = if (is.null(all_m)) NA_real_ else all_m$A, pooled_probit_cross = pooled_cross,
                 slopes = stats::setNames(lapply(ev, `[[`, "slope"), ms), slopes_all_measured = if (is.null(all_m)) NULL else all_m$slope,
                 diagnostics = stats::setNames(lapply(ev, `[[`, "diag"), ms),
                 reference = list(scale = s, intercept = a, weibull_scale = sc, cstat = Cref), outcome = outcome, n_cohort = Nc, n_cases = D,
                 cstat = cstat, n_par = predictors$p, casemix = predictors$type, n_strata = H, case_frac = CF, assurance = TGT, band = band, B = B,
                 shape = if (outcome == "tte") SHAPE else NULL, given_sizes = given_sizes, seeds = seeds, call = match.call()),
            class = "cc_dev_size")
}

# ---- alternative summaries of the search: first passing; probit interpolation between the bracketing sizes;
#      margin rule from 500 bootstrap resamples of whole replicates; crossing of the pooled probit fit ----
.dev_rules <- function(ms, As, SL, TGT, B, LO0, Nc, band, boot_seed, all = TRUE) {
  rule1 <- if (any(As >= TGT)) min(ms[As >= TGT]) else NA
  rule_m <- c(first_passing = rule1); pooled_cross <- NA
  if (all) {
    rule2 <- { r <- first_cross_raw(ms, As, TGT, B); if (is.finite(r)) as.integer(ceiling(r)) else NA }
    grid <- exp(seq(log(LO0), log(Nc), length.out = 2000))
    probit_curve <- function(idx) {
      succ <- colSums(is.finite(SL[idx, , drop = FALSE]) & SL[idx, , drop = FALSE] >= band[1] & SL[idx, , drop = FALSE] <= band[2])
      keep <- succ > 0 & succ < length(idx); if (sum(keep) < 2) return(rep(NA, length(grid)))
      fit <- suppressWarnings(glm(cbind(succ[keep], length(idx) - succ[keep]) ~ log(ms[keep]), family = binomial(link = "probit")))
      pnorm(coef(fit)[1] + coef(fit)[2] * log(grid))
    }
    set.seed(boot_seed); BOOT <- replicate(500, probit_curve(sample.int(B, B, replace = TRUE)))
    lowlim <- apply(BOOT, 1, quantile, probs = 0.05, na.rm = TRUE)
    rule3 <- if (any(lowlim >= TGT, na.rm = TRUE)) as.integer(ceiling(grid[which(lowlim >= TGT)[1]])) else NA
    pooled <- probit_curve(seq_len(B)); pooled_cross <- if (any(pooled >= TGT, na.rm = TRUE)) as.integer(ceiling(grid[which(pooled >= TGT)[1]])) else NA
    rule_m <- c(first_passing = rule1, interpolation = rule2, margin = rule3)
  }
  list(rule_m = rule_m, pooled_cross = pooled_cross)
}

# ---- one development replicate using the worker settings in .dev_state ----
.dev_state <- new.env(parent = emptyenv())
.dev_set_state <- function(x) { for (n in names(x)) assign(n, x[[n]], envir = .dev_state); NULL }

# case-cohort sample of one replicate cohort: subcohort by a random permutation within each stratum, sizes by largest-remainder
# rounding of m * N_h / N; cases: all, or those in the subcohort plus a fixed number round(CF * r) of the r cases outside it
.dev_draw <- function(code, is_case, m, H, CF, Nc) {
  cases <- which(is_case); Nh <- tabulate(code, H)
  idx_h <- split(seq_len(Nc), factor(code, levels = seq_len(H)))
  perm_h <- lapply(idx_h, function(ix) ix[sample.int(length(ix))])
  mh <- alloc_strata(min(m, Nc), Nh / Nc); stopifnot(all(mh <= Nh))
  sub <- unlist(mapply(function(px, k) px[seq_len(k)], perm_h, mh, SIMPLIFY = FALSE), use.names = FALSE)
  if (CF < 1) {
    in_sub <- logical(Nc); in_sub[sub] <- TRUE
    inside <- cases[in_sub[cases]]; rest <- cases[!in_sub[cases]]; kk <- round(CF * length(rest))
    cs <- c(inside, if (kk > 0) rest[sample.int(length(rest), kk)] else integer(0))
  } else cs <- cases
  Dh <- tabulate(code[cases], H)
  list(cases = cases, cs = cs, sub = sub, Dh = Dh, N0h = Nh - Dh, dh = tabulate(code[cs], H),
       n0h = tabulate(code[sub[!is_case[sub]]], H))
}

.dev_trial <- function(seed, m) {
  st <- .dev_state; Nc <- st$Nc; H <- st$H; CF <- st$CF; a <- st$a; s <- st$s; sc <- st$sc; SHAPE <- st$SHAPE; T0 <- st$T0; ref <- st$ref
  NAV <- c(cases = NA, slope = NA, slope_ls = NA, dev_nwarn = NA, dev_conv = NA, d_sampled = NA, n0_sub = NA, min_dh = NA, min_n0h = NA)
  out <- function(...) { v <- NAV; x <- c(...); v[names(x)] <- x; v }
  strata_of <- function(X) if (H > 1L) as.integer(cut(X[, st$scol], st$cuts)) else rep(1L, nrow(X))
  set.seed(seed); X <- st$gen(Nc)
  if (st$outcome == "binary") {
    mu <- plogis(a + s * lp0_of(X, ref)); Y <- rbinom(Nc, 1, mu); code <- strata_of(X)
    if (anyNA(code)) stop("a generated value of the stratification variable falls in no stratum")
    smp <- .dev_draw(code, Y == 1, m, H, CF, Nc)
    sg <- c(cases = length(smp$cases), d_sampled = length(smp$cs), n0_sub = sum(smp$n0h), min_dh = min(smp$dh), min_n0h = min(smp$n0h))
    idx <- union(smp$cs, smp$sub)
    if (!length(smp$cases) || any(smp$Dh > 0 & smp$dh < 1) || any(smp$N0h > 0 & smp$n0h < 1)) return(out(sg))
    hc <- code[idx]
    w <- ifelse(Y[idx] == 1, if (CF < 1) (smp$Dh / smp$dh)[hc] else 1, (smp$N0h / smp$n0h)[hc]); w <- w / mean(w)
    cf <- capture_fit(glm.fit(cbind(1, X[idx, , drop = FALSE]), Y[idx], weights = w, family = quasibinomial())); f <- cf$fit
    dg <- c(sg, dev_nwarn = length(cf$warnings), dev_conv = isTRUE(f$converged))
    if (is.null(f) || !f$converged || !isTRUE(f$deviance <= f$null.deviance * (1 + 1e-8))) return(out(dg))
    LPo <- as.vector(st$Xdt %*% f$coefficients)
    cg <- capture_fit(glm.fit(cbind(1, LPo), st$mu_t, family = quasibinomial())); g <- cg$fit
    return(out(dg, slope = if (!is.null(g) && g$converged) unname(g$coefficients[2]) else NA))
  }
  LP <- s * lp0_of(X, ref); Cn <- .draw_censoring(st$admin, Nc); U <- runif(Nc)
  Te <- sc * (-log(U) * exp(-LP))^(1 / SHAPE); time <- pmin(Te, Cn); status <- as.integer(Te < Cn)
  status_f <- as.integer(status == 1 & time <= T0); time_f <- pmin(time, T0); code <- strata_of(X)
  if (anyNA(code)) stop("a generated value of the stratification variable falls in no stratum")
  smp <- .dev_draw(code, status_f == 1, m, H, CF, Nc)
  sg <- c(cases = length(smp$cases), d_sampled = length(smp$cs), n0_sub = sum(smp$n0h), min_dh = min(smp$dh), min_n0h = min(smp$n0h))
  cc <- sort(unique(c(smp$sub, smp$cs)))
  Xs <- X[cc, , drop = FALSE]; colnames(Xs) <- paste0("X", seq_len(st$p))      # the names data.frame() gives an unnamed matrix of 2+ columns
  dat <- data.frame(time_f = time_f[cc], status_f = status_f[cc], subcoh = cc %in% smp$sub, Xs)
  if (!length(smp$cases) || any(smp$N0h > 0 & smp$n0h < 2) || any(smp$Dh > 0 & smp$dh < 1)) return(out(sg))
  hc <- code[cc]
  dat$w <- ifelse(dat$status_f == 1, if (CF < 1) (smp$Dh / smp$dh)[hc] else 1, (smp$N0h / smp$n0h)[hc])
  fml <- as.formula(paste("Surv(time_f,status_f)~", paste(paste0("X", seq_len(st$p)), collapse = "+")))
  cf <- capture_fit(coxph(fml, data = dat, weights = w)); f <- cf$fit
  dg <- c(sg, dev_nwarn = length(cf$warnings))
  if (is.null(f) || any(!is.finite(coef(f)))) return(out(dg))
  LPd <- as.vector(st$X_t %*% coef(f)); v <- var(LPd); if (!(is.finite(v) && v > 0)) return(out(dg))
  sl_ls <- cov(st$LP_t, LPd) / v; Xo <- cbind(1, LPd)
  cg <- capture_fit(glm.fit(Xo, st$F_t, family = quasibinomial(link = "cloglog"), start = .lm.fit(Xo, st$CLL_t)$coefficients)); g <- cg$fit
  if (is.null(g) || !g$converged) { cg <- capture_fit(glm.fit(Xo, st$F_t, family = quasibinomial(link = "cloglog"))); g <- cg$fit }
  out(dg, slope = if (!is.null(g) && g$converged) unname(g$coefficients[2]) else NA, slope_ls = sl_ls)
}
