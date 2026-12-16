# Sample positions so a single follow-up time is always treated as a value.
# sample(10, n, TRUE) in base R instead draws integers from 1 through 10.
.draw_censoring <- function(times, n) {
  times[sample.int(length(times), size = n, replace = TRUE)]
}

# Single-process simulations reuse the package namespace. Release the inputs
# after each run, including when a replicate raises an error.
.clear_worker_state <- function(state) {
  rm(list = ls(envir = state, all.names = TRUE), envir = state)
}
