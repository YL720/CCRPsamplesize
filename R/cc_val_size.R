#' Subcohort size for external validation: closed-form route
#'
#' For each performance measure the variance of the case-cohort estimate is
#' the sum of a full-cohort part, which no subcohort can remove, and a part
#' due to subsampling, which decreases with the subcohort size \eqn{m}:
#' \deqn{Var(\hat\theta_{cc}) \approx V_{full}(N) + V_{design}(m).}
#' \code{cc_val_size} returns, for each measure, the smallest subcohort size
#' at which this variance meets a target width of the 95\% confidence
#' interval, \eqn{V_{full} + V_{design}(m) \le (width/3.92)^2}, using the
#' integer allocation of the subcohort to strata. Each measure is reported
#' with its own size; no common size is chosen.
#'
#' A measure whose full-cohort part alone exceeds the target cannot reach it
#' with any subcohort; it is returned with \code{feasible = FALSE} and the
#' width attained with every member measured. With allocation shares that are
#' not proportional, the largest admissible subcohort can be smaller than the
#' cohort (a stratum is exhausted first); a measure is then also returned as
#' not feasible when the target is not met at that largest subcohort, whose
#' width is \code{width_at_cap}.
#'
#' By default the size must also give probability at least 0.99 that the
#' sample contains at least two members of every non-empty outcome-by-stratum
#' cell (or the whole cell when it has one member) and at least two cases;
#' \code{n_precision} is the size required for precision alone.
#'
#' @param ref A reference cohort from \code{\link{cc_ref_cohort}}.
#' @param ci_width Named target widths of the 95\% confidence intervals; names
#'   among \code{oe} (on the log scale), \code{slope}, \code{cstat},
#'   \code{snb}.
#' @param case_frac Fraction of the cases outside the subcohort that is
#'   measured; 1 for the classic and stratified designs.
#' @param case_sampling How the outside cases are sampled when
#'   \code{case_frac < 1}: a fixed number within each stratum
#'   (\code{"fixed"}) or independently (\code{"bernoulli"}).
#' @param min_count_probability Required probability of the sampled-cell rule
#'   (0 switches it off).
#'
#' @return An object of class \code{cc_val_size}: a list with \code{metrics},
#'   a data frame with one row per measure (\code{target_width};
#'   \code{width_all_measured} and \code{full_share_of_target}, the width and
#'   the share of the target variance taken by the full-cohort part;
#'   \code{feasible}; \code{n_subcohort}; \code{n_precision};
#'   \code{planned_width} at \code{n_subcohort}; \code{width_at_cap}, the width
#'   at the largest admissible subcohort \code{m_cap}; the variance components),
#'   \code{allocation}, the per-stratum subcohort sizes at each
#'   \code{n_subcohort}, and the inputs.
#' @seealso \code{\link{cc_ref_cohort}}, \code{\link{cc_val_sim}}
#' @examples
#' set.seed(1)
#' ref <- cc_ref_cohort("binary", lp_dev = rnorm(5000, -3, 0.9), N = 20000, n_cases = 1200, K = 5)
#' cc_val_size(ref)
#' cc_val_size(ref, case_frac = 0.5)        # half of the outside cases measured
#' @export
cc_val_size <- function(ref, ci_width = c(oe = 0.20, slope = 0.20, cstat = 0.10, snb = 0.20),
                        case_frac = 1, case_sampling = c("fixed", "bernoulli"), min_count_probability = 0.99) {
  if (!inherits(ref, "cc_ref_cohort")) stop("`ref` must come from cc_ref_cohort()")
  case_sampling <- match.arg(case_sampling)
  if (is.null(names(ci_width)) || !all(names(ci_width) %in% MET) || anyDuplicated(names(ci_width)) ||
      any(!is.finite(ci_width)) || any(ci_width <= 0)) stop("`ci_width` must be named positive widths for oe, slope, cstat, snb")
  s <- ccg_solve(ref$parts, ref$spec, ref$Vfull, ci_width, case_frac, case_sampling, min_count_probability, count_Dh = ref$Dh)
  met <- data.frame(metric = s$metric, target_width = s$target_width, width_all_measured = 3.92 * sqrt(s$V_full),
                    full_share_of_target = s$V_full / (s$target_width / 3.92)^2, feasible = s$feasible,
                    n_subcohort = s$n_subcohort, n_precision = s$n_precision, planned_width = s$planned_width,
                    width_at_cap = s$width_at_cap, V_full = s$V_full, V_noncase = s$V_noncase, V_case = s$V_case,
                    count_usable_probability = s$count_usable_probability, stringsAsFactors = FALSE)
  alloc <- t(vapply(seq_len(nrow(met)), function(i) if (is.na(met$n_subcohort[i])) rep(NA_integer_, ref$H) else
    ccg_alloc(met$n_subcohort[i], ref$spec$shares), integer(ref$H)))
  if (ref$H == 1L) alloc <- matrix(alloc, ncol = 1L)
  dimnames(alloc) <- list(met$metric, ref$levels)
  structure(list(metrics = met, allocation = alloc, outcome = ref$outcome, N = ref$N, n_cases = sum(ref$Dh), H = ref$H,
                 case_frac = case_frac, case_sampling = case_sampling, min_count_probability = min_count_probability,
                 ci_width = ci_width, m_cap = ref$spec$m_cap, call = match.call()),
            class = "cc_val_size")
}
