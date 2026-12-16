# Exercise the distributed examples in separate environments on CI.
if (identical(Sys.getenv("NOT_CRAN"), "true")) {
  run_example <- function(file) {
    path <- system.file("examples", file, package = "CCRPsamplesize", mustWork = TRUE)
    env <- new.env(parent = globalenv())
    sys.source(path, envir = env)
    env
  }

  val <- run_example("validation.R")
  stopifnot(all(val$classic$metrics$feasible),
            val$expected_assays > val$m, val$expected_assays <= val$ref$N,
            !val$strict$metrics$feasible, is.na(val$strict$metrics$n_subcohort),
            sum(val$by_group$allocation) == val$by_group$metrics$n_subcohort,
            nrow(val$sim$sizes) == 1L, val$tte$outcome == "tte")

  fit <- run_example("development.R")
  stopifnot(all(fit$dev$search$m == c(250, 1000, 2500)),
            fit$stratified_dev$n_strata == 2L,
            is.finite(fit$search$assurance_all_measured))
}
