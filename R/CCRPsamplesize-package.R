#' CCRPsamplesize: sample size for risk prediction models under case-cohort sampling
#'
#' Subcohort sizes for developing and for externally validating a clinical risk
#' prediction model when the outcome and inexpensive variables are known for a
#' whole cohort and the expensive predictors are measured in a case-cohort
#' sample. Three designs are covered: classic (all cases and a simple random
#' subcohort), stratified (the subcohort drawn within strata of a variable
#' known for everyone) and generalised (only a fraction of the cases outside
#' the subcohort is measured).
#'
#' \itemize{
#'   \item \code{\link{cc_dev_size}}: development. Simulates the design and
#'     uses bisection to find the smallest evaluated size at which the
#'     probability that the calibration slope of the developed model lies in
#'     a band (0.9 to 1.1) reaches a target.
#'   \item \code{\link{cc_ref_cohort}}: validation. Builds the reference cohort
#'     from design-stage inputs and evaluates the two parts of the variance of
#'     each performance measure.
#'   \item \code{\link{cc_val_size}}: validation, closed-form route. Smallest
#'     subcohort size at which the full-cohort part plus the sampling part of
#'     the variance meets a target confidence-interval width.
#'   \item \code{\link{cc_val_sim}}: validation, simulation route. Sizes at
#'     which the mean width of a study's own confidence interval meets the
#'     target, and at which a single study's width is within the target with
#'     a stated probability.
#'   \item \code{\link{cc_cstat_to_rsq}} and \code{\link{cc_val_fullcohort}}:
#'     helpers for the first step, whether the whole cohort is large enough
#'     with every member measured.
#' }
#'
#' Results do not depend on the number of worker processes: every simulation
#' replicate sets its own seed. R's default random number generator is assumed.
#'
#' @useDynLib CCRPsamplesize, .registration = TRUE
#' @importFrom Rcpp sourceCpp
#' @importFrom stats rbinom runif rnorm rexp plogis qlogis qnorm pnorm sd var cov
#'   uniroot glm glm.fit glm.control binomial quasibinomial coef lm
#'   as.formula setNames quantile binom.test model.matrix dhyper pbinom .lm.fit
#' @importFrom survival coxph Surv coxph.control
#' @importFrom parallel makeCluster stopCluster parLapplyLB clusterExport clusterEvalQ clusterCall
#' @keywords internal
"_PACKAGE"
