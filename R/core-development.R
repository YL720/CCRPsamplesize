# Reference population, event-time model and subcohort size search.

cens_grid <- function(admin, T0, K = 100){
  stopifnot(length(admin) > 0, all(is.finite(admin)), length(T0) == 1, T0 > 0, length(K) == 1, K >= 1, K == round(K))
  u <- (seq_len(K) - 0.5) / K
  if (T0 > max(admin)) return(list(c = quantile(admin, u, names = FALSE), p = rep(1/K, K)))
  lo <- admin[admin < T0]
  if (!length(lo)) return(list(c = T0, p = 1))
  p0 <- mean(admin >= T0)
  list(c = c(quantile(lo, u, names = FALSE), T0), p = c(rep((1 - p0)/K, K), p0))
}

expected_events <- function(sc, LP, shape, cg, scale_n = 1, mult = NULL){
  stopifnot(length(sc) == 1, is.finite(sc), sc > 0, length(shape) == 1, is.finite(shape), shape > 0,
            length(scale_n) == 1, is.finite(scale_n), scale_n > 0,
            length(cg$c) >= 1, length(cg$c) == length(cg$p), all(is.finite(cg$c) & cg$c >= 0),
            all(is.finite(cg$p) & cg$p >= 0), abs(sum(cg$p) - 1) < 1e-9)
  if (!is.null(mult)) stopifnot("mult must have the length of LP and be finite and >= 0" =   # rows are counted with their multiplicities
                                  length(mult) == length(LP) && all(is.finite(mult) & mult >= 0))
  e <- exp(LP); tot <- 0
  if (is.null(mult)) {
    for (k in seq_along(cg$c)) tot <- tot + cg$p[k] * sum(1 - exp(-(cg$c[k]/sc)^shape * e))        # the original expression, unchanged
  } else {
    for (k in seq_along(cg$c)) tot <- tot + cg$p[k] * sum(mult * (1 - exp(-(cg$c[k]/sc)^shape * e)))
  }
  scale_n * tot
}

solve_sc_exact <- function(LP, shape, cg, kc, scale_n = 1, mult = NULL){
  if (!is.null(mult)) stopifnot("mult must have the length of LP and be finite and >= 0" =   # rows are counted with their multiplicities (checked first, then sum(mult) is used)
                                  length(mult) == length(LP) && all(is.finite(mult) & mult >= 0))
  n_rows <- if (is.null(mult)) length(LP) else sum(mult)       # with mult the number of rows is the sum of the multiplicities (as before when mult is NULL)
  stopifnot(length(LP) > 0, all(is.finite(LP)), length(shape) == 1, is.finite(shape), shape > 0, length(kc) == 1, is.finite(kc), kc > 0,
            length(scale_n) == 1, is.finite(scale_n), scale_n > 0, kc < scale_n * n_rows,
            length(cg$c) >= 1, length(cg$c) == length(cg$p), all(is.finite(cg$c) & cg$c >= 0),
            all(is.finite(cg$p) & cg$p >= 0), abs(sum(cg$p) - 1) < 1e-9)
  f <- function(x) expected_events(exp(x), LP, shape, cg, scale_n, mult) - kc
  lo <- -12; hi <- 22; flo <- f(lo); fhi <- f(hi)
  for (it in 1:20){ if (flo >= 0 && fhi <= 0) break
    if (flo < 0) { lo <- lo - 10; flo <- f(lo) }
    if (fhi > 0) { hi <- hi + 10; fhi <- f(hi) } }
  if (!(flo >= 0 && fhi <= 0))
    stop(sprintf("solve_sc_exact: no root bracketed for log(sc) in [%g, %g] (expected events %g to %g, kc = %g)", lo, hi, flo + kc, fhi + kc, kc))
  exp(uniroot(f, c(lo, hi), f.lower = flo, f.upper = fhi, tol = 1e-10)$root)
}

first_cross_raw <- function(g, A, TGT, B){
  A <- pmin(pmax(A, 0.5/B), 1 - 0.5/B)
  if (!any(is.finite(A) & A >= TGT)) return(NA_real_)
  i <- which(A >= TGT)[1]; if (i == 1) return(g[1])
  z <- qnorm(A); zt <- qnorm(TGT)
  10^(log10(g[i-1]) + (zt - z[i-1])/(z[i] - z[i-1]) * (log10(g[i]) - log10(g[i-1])))
}

next_mid <- function(lo, hi) as.integer(round(sqrt(as.numeric(lo) * as.numeric(hi))))

bisect_run <- function(lo0, Nc, tgt, evaluate) {
  lo <- as.integer(lo0); hi <- as.integer(Nc); ev <- list()
  while (hi - lo > 1L && hi / lo > 1.1) {
    mid <- next_mid(lo, hi); stopifnot(is.finite(mid), mid > lo, mid < hi)
    z <- evaluate(mid); ev[[length(ev) + 1]] <- z
    if (z$A >= tgt) hi <- mid else lo <- mid
  }
  if (hi == Nc) { z <- evaluate(as.integer(Nc)); ev[[length(ev) + 1]] <- z }
  ev
}

capture_fit <- function(expr) {
  w <- character()
  val <- withCallingHandlers(tryCatch(expr, error = function(e) { w <<- c(w, paste("ERROR:", conditionMessage(e))); NULL }),
                             warning = function(cnd) { w <<- c(w, conditionMessage(cnd)); invokeRestart("muffleWarning") })
  list(fit = val, warnings = w)
}

make_ref <- function(Xt) { m <- colMeans(Xt); sdv <- apply(Xt, 2, sd); sdv[sdv == 0 | !is.finite(sdv)] <- 1
  z <- rowSums(sweep(sweep(Xt, 2, m, "-"), 2, sdv, "/")); lm <- mean(z); ls <- sd(z); if (!is.finite(ls) || ls == 0) ls <- 1
  list(m = m, sd = sdv, lm = lm, ls = ls) }

lp0_of <- function(X, ref) { z <- rowSums(sweep(sweep(X, 2, ref$m, "-"), 2, ref$sd, "/")); (z - ref$lm) / ref$ls }

expC <- function(lp, mu) { o <- order(lp); mu <- mu[o]; q <- 1 - mu; cq <- cumsum(q) - q
  num <- sum(mu * cq); den <- sum(mu) * sum(q) - sum(mu * q); num / den }

alloc_strata <- function(m, shares) { raw <- m * shares; fl <- floor(raw)
  as.integer(fl + (rank(-(raw - fl), ties.method = "first") <= m - sum(fl))) }
