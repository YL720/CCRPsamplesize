# Estimators, influence functions and variance components for external validation.

ccg_spec <- function(strata, shares = NULL) {
  if (!length(strata) || anyNA(strata)) stop("strata must be nonempty and complete")
  st <- droplevels(factor(strata)); code <- as.integer(st); H <- nlevels(st)
  Nh <- tabulate(code, H)
  if (is.null(shares)) shares <- Nh / sum(Nh)
  if (length(shares) != H || any(!is.finite(shares)) || any(shares <= 0))
    stop("shares must contain one positive finite value per stratum")
  shares <- shares / sum(shares)
  # A feasible largest-remainder allocation can lie just beyond the cap for
  # continuous shares. If m is admissible, floor(m*shares[h]) <= Nh[h], so
  # m < (Nh[h]+1)/shares[h] for every h. Search only that short boundary region.
  tol_cap <- 64*.Machine$double.eps*sum(Nh)
  cap_cont <- min(sum(Nh), floor(min(Nh/shares)+tol_cap))
  # Include the boundary integer in the search, allowing harmless floating-
  # point slack; actual allocations decide admissibility.
  cap_upper <- min(sum(Nh), floor(min((Nh+1)/shares)+tol_cap))
  cap <- cap_cont
  if(cap_upper > cap_cont) for(candidate in seq.int(cap_upper,cap_cont+1L)) {
    if(all(ccg_alloc(candidate,shares)<=Nh)) {cap<-candidate;break}
  }
  list(code = code, H = H, Nh = Nh, shares = shares,
       idx_h = split(seq_along(code), factor(code, levels = seq_len(H))),
       m_cap = cap, m_cap_cont = cap_cont)
}

ccg_alloc <- function(m, shares) {
  raw <- m * shares; ans <- floor(raw); rem <- as.integer(m - sum(ans))
  if (rem > 0L) {
    ii <- order(-(raw - ans), seq_along(shares))[seq_len(rem)]
    ans[ii] <- ans[ii] + 1L
  }
  as.integer(ans)
}

ccg_fraction <- function(case_frac) {
  if (length(case_frac) != 1L || !is.finite(case_frac) ||
      case_frac <= 0 || case_frac > 1) stop("case_frac must be in (0, 1]")
  case_frac
}

ccg_cox_parts <- function(time, status, lp, beta = NULL) {
  if (length(time) != length(lp) || length(status) != length(lp) ||
      any(!is.finite(time)) || any(time < 0) || any(!is.finite(lp)) ||
      !all(status %in% c(0, 1)) || sum(status) < 2L)
    stop("Cox inputs must be complete, with at least two events")
  if (is.null(beta)) {
    fit <- survival::coxph(survival::Surv(time, status) ~ lp, ties = "breslow")
    beta <- unname(stats::coef(fit)[1L])
  }
  if (length(beta) != 1L || !is.finite(beta)) stop("beta must be finite")
  # All subjects at a tied time enter the risk set before events are counted.
  n <- length(lp); o <- order(time, decreasing = TRUE)
  ts <- time[o]; x <- lp[o] - mean(lp); ds <- status[o]
  gid <- cumsum(c(TRUE, diff(ts) != 0)); ng <- max(gid)
  ends <- cumsum(tabulate(gid, ng))
  e <- exp(beta * x)
  s0 <- cumsum(e)[ends]; s1 <- cumsum(e*x)[ends]; s2 <- cumsum(e*x*x)[ends]
  de <- tabulate(gid[ds == 1L], ng); xb <- s1/s0
  information <- sum(de * (s2/s0 - xb^2))
  if (!is.finite(information) || information <= 0) stop("singular Cox information")
  aa <- rev(cumsum(rev(de/s0))); bb <- rev(cumsum(rev(de*xb/s0)))
  rr <- ds*(x - xb[gid]) - e*(x*aa[gid] - bb[gid])
  residual <- numeric(n); residual[o] <- rr
  list(beta = beta, information = information, residual = residual)
}

ccg_placements <- function(lp, case, w = rep(1, length(lp))) {
  ci <- which(case); ni <- which(!case)
  if (!length(ci) || !length(ni)) stop("both outcome groups are required")
  oc <- order(lp[ci]); on <- order(lp[ni])
  xc <- lp[ci][oc]; xn <- lp[ni][on]
  cw_c <- cumsum(w[ci][oc]); cw_n <- cumsum(w[ni][on])
  at <- function(cw, k) c(0, cw)[k + 1L]
  lo_n <- findInterval(lp[ci], xn, left.open = TRUE)
  hi_n <- findInterval(lp[ci], xn)
  pc <- (at(cw_n, lo_n) + 0.5*(at(cw_n, hi_n)-at(cw_n, lo_n)))/sum(w[ni])
  lo_c <- findInterval(lp[ni], xc, left.open = TRUE)
  hi_c <- findInterval(lp[ni], xc)
  pn <- (sum(w[ci])-at(cw_c, hi_c) +
           0.5*(at(cw_c, hi_c)-at(cw_c, lo_c)))/sum(w[ci])
  list(case = pc, noncase = pn, C = sum(w[ci]*pc)/sum(w[ci]))
}

ccg_estimates <- function(time, case, lp, risk, Fobs, threshold, kappa,
                          w = rep(1, length(lp)), metrics = c("oe","slope","cstat","snb"),
                          fast_cox = FALSE) {
  bad <- c(oe = NA_real_, slope = NA_real_, cstat = NA_real_, snb = NA_real_)
  if (!length(lp) || any(!is.finite(w)) || any(w <= 0) ||
      sum(case) < 2L || !any(!case)) return(bad)
  fit_failed <- FALSE
  if ("slope" %in% metrics && fast_cox) {
    b <- ccg_cox_weighted(time,case,lp,w)
  } else if ("slope" %in% metrics) {
  fit <- tryCatch(withCallingHandlers(survival::coxph(
    survival::Surv(time, as.integer(case)) ~ lp, weights = w, ties = "breslow"),
    warning = function(wrn) {
      if (grepl("converg|infinite|iterations", conditionMessage(wrn), ignore.case = TRUE))
        fit_failed <<- TRUE
      invokeRestart("muffleWarning")
    }), error = function(e) NULL)
  b <- if (is.null(fit) || fit_failed) NA_real_ else unname(stats::coef(fit)[1L])
  } else b <- NA_real_
  pl <- if("cstat" %in% metrics) {
    if(exists('ccg_auc_cpp',mode='function')) list(C=ccg_auc_cpp(lp,case,w)) else ccg_placements(lp, case, w)
  } else list(C=NA_real_)
  pos <- risk >= threshold
  se <- sum(w[case]*pos[case])/sum(w[case])
  fp <- sum(w[!case]*pos[!case])/sum(w[!case])
  c(oe = unname(log(Fobs)-log(sum(w*risk)/sum(w))), slope = b,
    cstat = pl$C, snb = se-kappa*fp)
}

# One-parameter Breslow Newton fit. Its score is exactly the weighted partial
# likelihood score used by coxph(ties="breslow"); independent checks compare it
# with coxph for continuous/tied event times, unequal weights and score ties.
ccg_cox_weighted <- function(time, case, lp, w=rep(1,length(lp))) {
  if(exists('ccg_cox_cpp',mode='function')) return(ccg_cox_cpp(time,case,lp,w))
  o <- order(time,decreasing=TRUE); tt <- time[o]; x <- lp[o]-mean(lp)
  ww <- w[o]; cs <- case[o]; gid <- cumsum(c(TRUE,diff(tt)!=0))
  ends <- cumsum(tabulate(gid)); eg <- gid[cs]
  dw <- as.numeric(rowsum(ww[cs],eg,reorder=FALSE)); gi <- unique(eg)
  swx <- sum(ww[cs]*x[cs]); b <- 1
  objective <- function(b, detail=FALSE) {
    e <- ww*exp(pmax(-700,pmin(700,b*x)))
    s0 <- cumsum(e)[ends][gi]; s1 <- cumsum(e*x)[ends][gi]
    ll <- b*swx-sum(dw*log(s0))
    if(!detail) return(ll)
    s2 <- cumsum(e*x*x)[ends][gi]
    list(ll=ll,score=swx-sum(dw*s1/s0),info=sum(dw*(s2/s0-(s1/s0)^2)))
  }
  for(it in 1:30) {
    z <- objective(b,TRUE)
    if(!is.finite(z$info) || z$info<=1e-10) return(NA_real_)
    step <- z$score/z$info
    if(abs(step)<1e-8) return(b+step)
    step <- max(-3,min(3,step)); bn <- b+step
    for(j in 1:20) { if(objective(bn)>=z$ll-1e-8) break; step<-step/2; bn<-b+step }
    b <- bn
    if(abs(b)>30) return(NA_real_)
  }
  NA_real_
}

ccg_influence <- function(time, case, lp, risk, threshold, kappa, beta = NULL) {
  n <- length(lp); d <- sum(case); n0 <- n-d
  if (length(risk) != n || any(!is.finite(risk)) || any(risk < 0 | risk > 1) ||
      sum(risk) <= 0 || n0 < 2L) stop("invalid risks or too few non-cases")
  cp <- ccg_cox_parts(time, as.integer(case), lp, beta)
  pl <- ccg_placements(lp, case)
  psi <- matrix(0, n, 4L, dimnames = list(NULL, c("oe", "slope", "cstat", "snb")))
  psi[, "oe"] <- 1-n*risk/sum(risk) # whole-cohort numerator stays observed
  psi[, "slope"] <- n*cp$residual/cp$information
  psi[case, "cstat"] <- n/d*(pl$case-pl$C)
  psi[!case, "cstat"] <- n/n0*(pl$noncase-pl$C)
  positive <- as.numeric(risk >= threshold)
  psi[case, "snb"] <- n/d*(positive[case]-mean(positive[case]))
  psi[!case, "snb"] <- -kappa*n/n0*(positive[!case]-mean(positive[!case]))
  attr(psi, "beta") <- cp$beta
  attr(psi, "information") <- cp$information
  psi
}

ccg_components <- function(psi, case, spec) {
  n <- nrow(psi)
  if (n != length(case) || n != length(spec$code) || any(!is.finite(psi)))
    stop("influence contributions, outcomes and strata must match")
  nc <- ca <- matrix(0, spec$H, ncol(psi), dimnames = list(NULL, colnames(psi)))
  Dh <- tabulate(spec$code[case], spec$H); N0h <- spec$Nh-Dh
  for (h in seq_len(spec$H)) for (which_case in c(FALSE, TRUE)) {
    ix <- which(spec$code == h & case == which_case)
    v <- if (length(ix) > 1L) apply(psi[ix, , drop = FALSE], 2, stats::var) else rep(0, ncol(psi))
    contribution <- length(ix)/n^2*v
    if (which_case) ca[h, ] <- contribution else nc[h, ] <- contribution
  }
  list(noncase = nc, case = ca, Dh = Dh, N0h = N0h, N = n)
}

ccg_variance <- function(parts, spec, m, case_frac = 1, counts = NULL,
                         continuous = FALSE, allocation = NULL) {
  ccg_fraction(case_frac)
  if (is.null(counts)) {
    mh <- if (!is.null(allocation)) allocation else if (continuous)
      m*spec$shares else ccg_alloc(m, spec$shares)
    tol <- 64*.Machine$double.eps*max(spec$Nh)
    if (any(mh < -tol | mh > spec$Nh+tol)) stop("allocation exceeds a stratum")
    mh <- pmin(spec$Nh, pmax(0, mh))
    fn <- mh/spec$Nh; fc <- fn+(1-fn)*case_frac
  } else {
    fn <- ifelse(parts$N0h > 0, counts$n0h/pmax(parts$N0h, 1), 1)
    fc <- ifelse(parts$Dh > 0, counts$dh/pmax(parts$Dh, 1), 1)
  }
  term <- function(f, a) {
    ans <- a
    for (h in seq_len(nrow(a))) ans[h, ] <- if (f[h] <= 0)
      ifelse(a[h, ] > 0, Inf, 0) else a[h, ]*((1-f[h])/f[h])
    colSums(ans)
  }
  vn <- term(fn, parts$noncase); vc <- term(fc, parts$case)
  list(noncase = vn, case = vc, total = vn+vc)
}

ccg_draw <- function(seed, spec, m, case, case_frac = 1,
                     case_sampling = c("fixed", "bernoulli"), allow_invalid = FALSE) {
  ccg_fraction(case_frac); case_sampling <- match.arg(case_sampling)
  if (length(case) != length(spec$code)) stop("outcomes and strata must match")
  if (m < 1 || m != round(m) || m > spec$m_cap) stop("invalid subcohort size")
  set.seed(seed); mh <- ccg_alloc(m, spec$shares)
  if(any(mh>spec$Nh)) stop('integer allocation exceeds a stratum')
  if(exists('ccg_draw_cpp',mode='function')) {
    z<-ccg_draw_cpp(spec$idx_h,spec$code,mh,case,case_frac,case_sampling=='bernoulli')
    if(!z$usable&&!allow_invalid) return(NULL)
    return(z)
  }
  sub <- logical(length(case))
  for (h in seq_len(spec$H)) if (mh[h]) {
    ix <- spec$idx_h[[h]]; sub[ix[sample.int(length(ix), mh[h])]] <- TRUE
  }
  sel <- sub
  for (h in seq_len(spec$H)) {
    rest <- which(case & !sub & spec$code == h)
    if (!length(rest)) next
    if (case_frac == 1) keep <- rest else if (case_sampling == "bernoulli")
      keep <- rest[stats::runif(length(rest)) < case_frac] else {
        k <- round(case_frac*length(rest))
        keep <- if (k) rest[sample.int(length(rest), k)] else integer(0)
      }
    sel[keep] <- TRUE
  }
  Dh <- tabulate(spec$code[case], spec$H); N0h <- spec$Nh-Dh
  dh <- tabulate(spec$code[case & sel], spec$H)
  n0h <- tabulate(spec$code[!case & sel], spec$H)
  # Do not redraw or silently condition the analysis on successful samples.
  usable <- !any(dh < pmin(2, Dh)) && !any(n0h < pmin(2, N0h)) && sum(dh) >= 2
  if (!usable && !allow_invalid) return(NULL)
  code <- spec$code[sel]
  wc <- ifelse(Dh > 0, Dh/pmax(dh, 1), 0)
  wn <- ifelse(N0h > 0, N0h/pmax(n0h, 1), 0)
  list(sel = sel, w = ifelse(case[sel], wc[code], wn[code]),
       dh = dh, n0h = n0h, mh = mh, n_measured = sum(sel), usable = usable)
}

ccg_count_probability <- function(spec, Dh, allocation, case_frac = 1,
                                  case_sampling = c("fixed", "bernoulli")) {
  case_sampling <- match.arg(case_sampling); ccg_fraction(case_frac)
  if (length(Dh) != spec$H || any(Dh != round(Dh)) ||
      any(Dh < 0 | Dh > spec$Nh)) stop("integer phase-one case counts are required")
  if (sum(Dh) < 2) return(0)
  Hcase <- sum(Dh > 0)
  ph <- vapply(seq_len(spec$H), function(h) {
    d <- Dh[h]; n0 <- spec$Nh[h]-d; mh <- allocation[h]
    if (mh != round(mh) || mh < 0 || mh > spec$Nh[h]) return(0)
    a <- seq.int(max(0, mh-n0), min(mh, d))
    prob <- stats::dhyper(a, d, n0, mh)
    nc_ok <- mh-a >= min(2, n0)
    need <- min(2,d)
    if (case_sampling == "fixed") {
      dd <- a+round(case_frac*(d-a)); pc <- as.numeric(dd >= need)
    } else pc <- ifelse(a >= need, 1,
      stats::pbinom(need-a-1, d-a, case_frac, lower.tail = FALSE))
    sum(prob*nc_ok*pc)
  }, numeric(1))
  min(1,max(0,prod(ph)))
}

ccg_solve <- function(parts, spec, full_variance, widths, case_frac = 1,
                      case_sampling = c("fixed", "bernoulli"), min_count_probability = 0.99,
                      count_Dh = round(parts$Dh)) {
  ccg_fraction(case_frac)
  case_sampling <- match.arg(case_sampling)
  stopifnot(length(min_count_probability)==1, min_count_probability >= 0,
            min_count_probability <= 1)
  if (is.null(names(widths)) || any(!is.finite(widths)) || any(widths <= 0) ||
      any(!names(widths) %in% colnames(parts$noncase)) ||
      any(!is.finite(full_variance[names(widths)])) ||
      any(full_variance[names(widths)] < 0)) stop("invalid precision inputs")
  cap <- spec$m_cap
  ans <- lapply(names(widths), function(metric) {
    target_variance <- (widths[[metric]]/3.92)^2
    budget <- target_variance-full_variance[[metric]]
    # Avoid classifying the full-cohort equality boundary by round-off error.
    if (abs(budget) <= 32*.Machine$double.eps*
        max(target_variance, full_variance[[metric]], 1e-12)) budget <- 0
    v <- function(m, cont = FALSE) ccg_variance(parts, spec, m, case_frac,
                                               continuous = cont)$total[[metric]]
    out <- data.frame(metric = metric, feasible = FALSE, precision_feasible = FALSE,
                      n_precision = NA_integer_, n_subcohort = NA_integer_,
                      continuous_root = NA_real_, V_full = full_variance[[metric]],
                      V_noncase = NA_real_, V_case = NA_real_,
                      target_width = widths[[metric]], planned_width = NA_real_,
                      width_at_cap = 3.92*sqrt(full_variance[[metric]]+v(cap)),
                      count_usable_probability = NA_real_,
                      min_count_probability = min_count_probability)
    if (budget < 0) return(out)
    # Largest-remainder allocations may lose a seat as m increases. The
    # componentwise ceiling envelope gives a monotone necessary condition.
    # Binary-search that envelope, then enumerate actual integer allocations.
    certified_first <- function(prob_min) {
      envelope_ok <- function(m) {
        mh <- pmin(spec$Nh,ceiling(m*spec$shares))
        val <- ccg_variance(parts,spec,m,case_frac,allocation=mh)$total[[metric]]
        val <= budget+1e-14 && (prob_min==0 ||
          ccg_count_probability(spec,count_Dh,mh,case_frac,case_sampling) >= prob_min-1e-12)
      }
      if(!envelope_ok(cap)) return(NA_integer_)
      lo <- 1L; hi <- as.integer(cap)
      while(lo<hi) { mid <- floor((lo+hi)/2); if(envelope_ok(mid)) hi<-mid else lo<-mid+1L }
      for(m in seq.int(lo,cap)) {
        mh <- ccg_alloc(m,spec$shares)
        if(any(mh>spec$Nh)) next
        if(v(m)<=budget+1e-14 && (prob_min==0 ||
          ccg_count_probability(spec,count_Dh,mh,case_frac,case_sampling)>=prob_min-1e-12)) return(m)
      }
      NA_integer_
    }
    out$n_precision <- certified_first(0)
    out$precision_feasible <- is.finite(out$n_precision)
    if(!out$precision_feasible) return(out)
    m <- if(min_count_probability==0) out$n_precision else certified_first(min_count_probability)
    if(!is.finite(m)) return(out)
    # Saved planning cohorts from before this boundary correction have no
    # m_cap_cont field; obtain the continuous cap directly in that case.
    cap_cont <- if(is.null(spec$m_cap_cont))
      min(spec$Nh/spec$shares) else spec$m_cap_cont
    cap_cont <- min(cap,cap_cont)
    root <- if(v(1,TRUE)<=budget) 1 else if(v(cap_cont,TRUE)<=budget)
      stats::uniroot(function(m) v(m,TRUE)-budget,c(1,cap_cont),tol=1e-7)$root else NA_real_
    vv <- ccg_variance(parts, spec, m, case_frac)
    out$feasible <- TRUE; out$n_subcohort <- m; out$continuous_root <- root
    out$V_noncase <- vv$noncase[[metric]]; out$V_case <- vv$case[[metric]]
    out$planned_width <- 3.92*sqrt(out$V_full+vv$total[[metric]])
    out$count_usable_probability <- ccg_count_probability(spec,count_Dh,
      ccg_alloc(m,spec$shares),case_frac,case_sampling)
    out
  })
  do.call(rbind, ans)
}

# Event probability under the reference censoring distribution. This is q(x)=
# P(U<=min(C,t0)|x), distinct from the uncensored risk p(x)=P(U<=t0|x).
ccg_observed_probability <- function(true_lp, censor, t0, grid = 512L) {
  stopifnot(t0>0,length(censor)>0,all(is.finite(censor)),all(censor>=0),grid>=1)
  e <- exp(true_lp); early <- censor[censor<t0]; p0 <- mean(censor>=t0)
  q <- p0*(-expm1(-e))
  if(length(early)) {
    cg <- stats::quantile(early,(seq_len(grid)-0.5)/grid,names=FALSE)/t0
    for(cj in cg) q <- q+(1-p0)/grid*(-expm1(-cj*e))
  }
  pmin(1,pmax(0,q))
}

ccg_km <- function(time,case) {
  o<-order(time,decreasing=TRUE);t<-time[o];d<-case[o]
  g<-cumsum(c(TRUE,diff(t)!=0));y<-as.numeric(cumsum(tabulate(g)));de<-tabulate(g[d],length(y))
  S<-prod(1-de/y);F<-1-S
  c(F=F,Vlog=if(F>0) S^2*sum(ifelse(de>0,de/(y*(y-de)),0))/F^2 else NA_real_)
}

MET<-c('oe','slope','cstat','snb')

avgparts<-function(pp){a<-pp[[1]];for(nm in c('case','noncase','Dh','N0h'))a[[nm]]<-Reduce('+',lapply(pp,'[[',nm))/length(pp);a}

binary_est<-function(y,lp,p,pt,w=rep(1,length(y)),O,N,metrics=MET){
 out<-setNames(rep(NA_real_,4),MET);if(sum(y)<2||sum(!y)<2)return(out)
 if('oe'%in%metrics)out['oe']<-log(O/N)-log(sum(w*p)/sum(w))
 if('slope'%in%metrics)out['slope']<-logfit(lp,as.numeric(y),w)$b
 if('cstat'%in%metrics)out['cstat']<-ccg_auc_cpp(lp,y,w)
 if('snb'%in%metrics){kap<-(N-O)/O*pt/(1-pt);pos<-p>=pt
 out['snb']<-sum(w[y]*pos[y])/sum(w[y])-kap*sum(w[!y]*pos[!y])/sum(w[!y])}
 out
}

binary_influence<-function(y,lp,p,pt,q=NULL,a=0,b=1){
 n<-length(lp);d<-sum(y);n0<-n-d;stopifnot(d>=2,n0>=2)
 if(is.null(q))q<-plogis(a+b*lp)
 I<-crossprod(cbind(1,lp)*sqrt(q*(1-q)));Ir<-solve(I)[2,]
 pl<-ccg_placements(lp,y);pos<-as.numeric(p>=pt);kap<-n0/d*pt/(1-pt)
 psi<-matrix(0,n,4,dimnames=list(NULL,MET))
 psi[,'oe']<-1-n*p/sum(p)
 psi[,'slope']<-n*(Ir[1]+Ir[2]*lp)*(as.numeric(y)-q)
 psi[y,'cstat']<-n/d*(pl$case-pl$C);psi[!y,'cstat']<-n/n0*(pl$noncase-pl$C)
 psi[y,'snb']<-n/d*(pos[y]-mean(pos[y]));psi[!y,'snb']<--kap*n/n0*(pos[!y]-mean(pos[!y]))
 psi
}

# Delta method for the finite fixed-score Bernoulli reference population.
# The pair numerator excludes self pairs and gives half credit to score ties.
fixed_lp_metrics<-function(lp,p,q,pt){
 n<-length(lp);d<-sum(q);n0<-n-d;rr<-rank(lp,ties.method='average');v<-q*(1-q)
 den<-d*n0-sum(v);num<-sum(q*(rr-1))-.5*d*d+.5*sum(q*q)
 cval<-num/den;dc<-(rr-1-d+q-cval*(n-2*d-1+2*q))/den
 cost<-pt/(1-pt);pos<-as.numeric(p>=pt);nb<-sum(((1+cost)*q-cost)*pos)/d
 dn<-((1+cost)*pos-nb)/d
 list(target=c(cstat=cval,snb=nb),V=c(cstat=sum(v*dc^2),snb=sum(v*dn^2)),
   gradient=list(cstat=dc,snb=dn),D=d)
}

# Empirical iid full-cohort law: every observed row is one complete observation.
# This differs from a fixed-X outcome-reference experiment. Conditional design
# sampling checks below use this only as an explicitly identified benchmark.
km_individual_if<-function(time,case){
 n<-length(time);o<-order(time,decreasing=TRUE);tt<-time[o];dd<-as.integer(case[o])
 gid<-cumsum(c(TRUE,diff(tt)!=0));ng<-max(gid);Y<-as.numeric(cumsum(tabulate(gid,ng)));D<-tabulate(gid[dd==1],ng)
 S<-prod(1-D/Y);F<-1-S;stopifnot(all(Y-D>0))
 cum<-rev(cumsum(rev(D/(Y*(Y-D)))))
 z<-n*S*(dd/(Y[gid]-D[gid])-cum[gid]);psi<-numeric(n);psi[o]<-z
 list(F=F,psi=psi,greenwood=S*S*sum(D/(Y*(Y-D))))
}

weighted_sample_precision<-function(w,y,lp,p,theta,code,Dh,Nh,pt){
 n<-sum(Nh);d<-sum(Dh);n0<-n-d;kap<-n0/d*pt/(1-pt);pos<-as.numeric(p>=pt)
 pl<-ccg_placements(lp,y,w);pc<-matrix(0,length(lp),2,dimnames=list(NULL,c('cstat','snb')))
 pc[y,'cstat']<-n/d*(pl$case-theta['cstat']);pc[!y,'cstat']<-n/n0*(pl$noncase-theta['cstat'])
 se<-sum(w[y]*pos[y])/sum(w[y]);fp<-sum(w[!y]*pos[!y])/sum(w[!y])
 pc[y,'snb']<-n/d*(pos[y]-se);pc[!y,'snb']<--kap*n/n0*(pos[!y]-fp)
 vd<-setNames(c(0,0),colnames(pc))
 for(h in seq_along(Nh))for(ca in c(FALSE,TRUE)){
  ix<-which(code==h&y==ca);pop<-if(ca)Dh[h]else Nh[h]-Dh[h]
  if(pop==0||length(ix)==pop)next
  if(length(ix)<2){vd[]<-NA_real_;next}
  vd<-vd+(pop/n)^2*(1/length(ix)-1/pop)*apply(pc[ix,,drop=FALSE],2,var)
 }
 piid<-pc;cst<-pt/(1-pt)
 piid[,'snb']<-n/d*(((1+cst)*as.numeric(y)-cst)*pos-theta['snb']*as.numeric(y))
 list(Vd=vd,Vfull=colSums(w*piid^2)/n^2)
}

# Existence of a finite, identifiable coefficient in ONE-covariate weighted
# Cox regression with Breslow ties, right censoring and no delayed entry.
# This file defines a pure support check. It starts no fits or simulations.
#
# With strictly positive retained case weights, the partial score is
# U(b) = sum_i d_i w_i {x_i - S1(t_i,b)/S0(t_i,b)}.
# Since each event belongs to its own risk set,
# U(-Inf) = sum_i d_i w_i {x_i - min_Ri x} >= 0,
# U(+Inf) = sum_i d_i w_i {x_i - max_Ri x} <= 0.
# A unique finite root exists iff BOTH inequalities are strict. If either
# is strict, information is positive at every finite b. If only one is
# strict the supremum is at the corresponding infinity; if neither is
# strict, the partial likelihood is constant in b and the slope is unidentified.
# Positive fractional weights have exactly the same support criterion.
#
# Exact comparisons on the stored doubles are intentional. No coefficient,
# score-gap, information or time tolerance is used to declare non-existence.
# Equal-time events and censorings all enter the same Breslow risk set.
# A coxph comparison must use control(timefix=FALSE), because its default
# aeqSurv preprocessing may merge distinct near-equal times into ties.
cox_support_check <- function(time, case, lp, w=rep(1,length(lp))) {
  n <- length(lp)
  if(length(time)!=n || length(case)!=n || length(w)!=n ||
     any(!is.finite(time)) || any(!is.finite(case)) ||
     any(!is.finite(lp)) || any(!is.finite(w)) ||
     any(!case %in% c(0,1)) || any(w<0))
    stop('Expected equal-length finite times/LP, binary event indicators and nonnegative weights')
  keep <- which(w>0)
  ans <- list(finite_mle_exists=FALSE,identifiable=FALSE,reason='',
              monotone_direction=NA_real_,score_limit_signs=c(minus=0L,plus=0L),
              n=n,n_positive_weight=length(keep),n_events=sum(case[keep]==1),
              n_zero_weight=n-length(keep),below_max_witness=NULL,above_min_witness=NULL)
  if(!length(keep)){ans$reason<-'no positive weights';return(ans)}
  if(!any(case[keep]==1)){ans$reason<-'no positive-weight events';return(ans)}
  # Descending time permits an O(n) cumulative range scan after sorting.
  # Evaluate at the END of each tied group, not at an event's individual row.
  ord <- keep[order(time[keep],decreasing=TRUE)]
  tt <- time[ord];x <- lp[ord];nn <- length(ord)
  group <- cumsum(c(TRUE,if(nn>1L)tt[-1L]!=tt[-nn] else logical()))
  ends <- c(which(if(nn>1L)tt[-1L]!=tt[-nn] else logical()),nn)
  event <- which(case[ord]==1)
  lo <- cummin(x)[ends[group[event]]]
  hi <- cummax(x)[ends[group[event]]]
  below <- x[event]<hi
  above <- x[event]>lo
  has_below <- any(below);has_above <- any(above)
  ans$score_limit_signs <- c(minus=as.integer(has_above),plus=-as.integer(has_below))
  ans$identifiable <- has_below || has_above
  witness <- function(flag,extreme){
    k <- which(flag)[1L]
    if(is.na(k))return(NULL)
    j <- event[k]
    list(event_row=ord[j],time=tt[j],event_lp=x[j],risk_set_extreme=extreme[k])
  }
  ans$below_max_witness <- witness(below,hi)
  ans$above_min_witness <- witness(above,lo)
  if(has_below && has_above){
    ans$finite_mle_exists <- TRUE
    ans$reason <- 'strict score limits: unique finite identifiable MLE exists'
  } else if(has_above){
    ans$monotone_direction <- Inf
    ans$reason <- 'monotone partial likelihood: supremum at positive infinity'
  } else if(has_below){
    ans$monotone_direction <- -Inf
    ans$reason <- 'monotone partial likelihood: supremum at negative infinity'
  } else ans$reason <- 'constant partial likelihood: coefficient is not identifiable'
  ans
}

ccg_cox_weighted_fast<-ccg_cox_weighted

ccg_cox_weighted<-function(time,case,lp,w=rep(1,length(lp)),use_fast=TRUE){
 support<-cox_support_check(time,case,lp,w)
 if(!support$finite_mle_exists){
  message('Calibration Cox: ',support$reason)
  return(NA_real_)
 }
 keep<-w>0
 if(!all(keep)){
  time<-time[keep];case<-case[keep];lp<-lp[keep];w<-w[keep]
 }
 case<-as.logical(case)
 b<-if(use_fast)ccg_cox_weighted_fast(time,case,lp,w)else NA_real_
 if(length(b)==1L&&is.finite(b))return(b)
 failed<-FALSE
 fit<-tryCatch(withCallingHandlers(survival::coxph(survival::Surv(time,case)~lp,
  weights=w,ties='breslow',control=survival::coxph.control(iter.max=100,eps=1e-10,timefix=FALSE)),
  warning=function(z){if(grepl('converg|infinite|iterations',conditionMessage(z),ignore.case=TRUE))failed<<-TRUE;invokeRestart('muffleWarning')}),error=function(e)NULL)
 if(!is.null(fit)&&!failed&&is.finite(coef(fit)[1])){
  if(use_fast)message('Calibration Cox: accepted converged coxph fallback, without a slope range restriction.')
  return(unname(coef(fit)[1]))
 }
 message('Calibration Cox: no finite converged estimate was obtained.')
 NA_real_
}

# A supplied beta is a deliberate evaluation point (for example the generating
# reference slope), so existence is checked only when a coefficient is fitted.
ccg_cox_parts_core<-ccg_cox_parts

ccg_cox_parts<-function(time,status,lp,beta=NULL){
 if(is.null(beta))beta<-ccg_cox_weighted(time,status,lp)
 ccg_cox_parts_core(time,status,lp,beta)
}

# Keep both estimator entry points on the same guarded, exact-time Breslow
# convention. Other performance measures retain their existing definitions.
ccg_estimates_core<-ccg_estimates

ccg_estimates<-function(time,case,lp,risk,Fobs,threshold,kappa,
 w=rep(1,length(lp)),metrics=c('oe','slope','cstat','snb'),fast_cox=FALSE){
 if(anyNA(case)||!all(case%in%c(0,1)))stop('case must be complete and binary')
 case<-as.logical(case)
 ans<-ccg_estimates_core(time,case,lp,risk,Fobs,threshold,kappa,w,
                         setdiff(metrics,'slope'),fast_cox=TRUE)
 if('slope'%in%metrics && length(lp)>0 && all(is.finite(w)) && all(w>0) &&
    sum(case)>=2L && any(!case))
  ans['slope']<-ccg_cox_weighted(time,case,lp,w,use_fast=fast_cox)
 ans
}

# Finite-MLE and numerical-information diagnostics for logistic calibration
# with an intercept and ONE scalar linear predictor. No simulations start here.
# Complete/quasi separation is a property of outcome-group supports, not a
# coefficient-magnitude threshold. Positive noninteger weights do not change it.
logistic_support_check <- function(lp, y, w=rep(1,length(y))) {
  if(length(lp)!=length(y)||length(w)!=length(y)||!length(y)||
     any(!is.finite(lp))||any(!is.finite(y))||any(!is.finite(w))||
     any(w<0)||any(!y%in%c(0,1)))
    stop('Expected equal-length finite LP, binary outcome and nonnegative weights')
  keep<-w>0;lp<-lp[keep];y<-y[keep]
  if(!length(lp))return(list(finite_mle_exists=FALSE,reason='no positive weights',
                            separation=NA_character_,full_rank=FALSE))
  if(length(unique(y))<2L)return(list(finite_mle_exists=FALSE,
    reason='only one outcome group has positive weight',
    separation='complete: intercept',full_rank=length(unique(lp))>1L))
  r0<-range(lp[y==0]);r1<-range(lp[y==1]);full_rank<-min(lp)<max(lp)
  if(!full_rank)return(list(finite_mle_exists=FALSE,
    reason='constant LP: slope is not identifiable',separation=NA_character_,
    full_rank=FALSE,r0=r0,r1=r1))
  # Exact comparisons are deliberate. A tiny positive overlap must not be
  # converted into separation by a tolerance or by standardising the values.
  separated<-r0[2]<=r1[1]||r1[2]<=r0[1]
  strict<-r0[2]<r1[1]||r1[2]<r0[1]
  list(finite_mle_exists=!separated,
       reason=if(!separated)'overlapping supports: finite identifiable MLE exists'
              else if(strict)'complete separation' else 'quasi-complete separation',
       separation=if(!separated)'none'else if(strict)'complete'else'quasi-complete',
       full_rank=full_rank,r0=r0,r1=r1)
}

# Checked replacement for the scalar calibration fit. A support failure proves
# that a finite identifiable MLE does not exist. Other solver failures remain
# numerical failures; neither category is decided from coefficient magnitude.
logfit_checked <- function(lp,y,w=rep(1,length(y)),start=c(0,1),
                           tol=1e-10,maxit=100L) {
  support<-logistic_support_check(lp,y,w)
  fail<-function(reason)list(a=NA_real_,b=NA_real_,q=rep(NA_real_,length(lp)),
    Ii=matrix(NA_real_,2,2),converged=FALSE,solver=reason,support=support)
  if(!support$finite_mle_exists)return(fail(support$reason))
  keep<-w>0;x<-lp[keep];yy<-y[keep];ww<-w[keep];wm<-max(ww);ww<-ww/wm
  centre<-sum(ww*x)/sum(ww);scale<-sqrt(sum(ww*(x-centre)^2)/sum(ww));z<-(x-centre)/scale
  obj<-function(v){e<-v[1]+v[2]*z
    if(any(!is.finite(e)))return(-Inf)
    sum(ww*(yy*e-pmax(e,0)-log1p(exp(-abs(e)))))}
  parts<-function(v){e<-v[1]+v[2]*z;q<-plogis(e);ev<-exp(-abs(e))
    vv<-ww*ev/(1+ev)^2;s0<-sum(vv)
    mz<-if(is.finite(s0)&&s0>0)sum(vv*z)/s0 else NA_real_
    sz<-sum(vv*(z-mz)^2);g<-ww*(yy-q)
    list(q=q,s0=s0,mz=mz,sz=sz,g0=sum(g),g1=sum(g*z),
      residual=max(abs(c(sum(g),sum(g*z))))/(1+sum(abs(g))+sum(abs(g*z))))}
  accepted<-function(v){u<-parts(v)
    all(is.finite(c(v,u$s0,u$sz,u$residual)))&&u$s0>0&&u$sz>0&&u$residual<1e-8}
  v<-if(length(start)==2&&all(is.finite(start)))
    c(start[1]+start[2]*centre,start[2]*scale) else
    c(qlogis(sum(ww*yy)/sum(ww)),0)
  conv<-FALSE;solver<-'scaled Newton'
  for(it in seq_len(maxit)){
    u<-parts(v);if(any(!is.finite(c(u$s0,u$sz,u$mz)))||u$s0<=0||u$sz<=0)break
    db<-(u$g1-u$mz*u$g0)/u$sz;da<-u$g0/u$s0-u$mz*db;delta<-c(da,db)
    if(any(!is.finite(delta)))break
    ll<-obj(v);step<-1
    repeat{vn<-v+step*delta;ln<-obj(vn)
      if(is.finite(ln)&&ln>=ll-1e-10)break
      step<-step/2;if(step<2^-30)break}
    if(step<2^-30)break
    v<-vn
    if(max(abs(step*delta))<tol*(1+max(abs(v)))&&accepted(v)){conv<-TRUE;break}
  }
  if(!conv){
    gf<-tryCatch(suppressWarnings(glm.fit(cbind(1,z),yy,weights=ww,family=binomial(),
      control=glm.control(epsilon=1e-12,maxit=1000))),error=function(e)NULL)
    if(!is.null(gf)&&isTRUE(gf$converged)&&all(is.finite(gf$coefficients))&&
       accepted(gf$coefficients)){
      v<-unname(gf$coefficients);conv<-TRUE;solver<-'scaled glm.fit fallback'
    }
  }
  if(!conv)return(fail('numerical failure despite overlapping supports'))
  u<-parts(v);iv<-matrix(c(1/u$s0+u$mz^2/u$sz,-u$mz/u$sz,
                         -u$mz/u$sz,1/u$sz),2)/wm
  J<-matrix(c(1,0,-centre/scale,1/scale),2)
  Ii<-J%*%iv%*%t(J);a<-v[1]-v[2]*centre/scale;b<-v[2]/scale
  if(any(!is.finite(c(a,b,Ii))))return(fail('non-finite numerical covariance or estimate'))
  list(a=unname(a),b=unname(b),q=plogis(a+b*lp),Ii=Ii,converged=TRUE,
       solver=solver,support=support,normalised_score_residual=u$residual)
}

logfit<-logfit_checked

# Sample-specific calibration-slope precision. No oracle LPs are used here.
weighted_cox_parts<-function(time,case,lp,w,beta){
 n<-length(lp);o<-order(time,decreasing=TRUE);tt<-time[o];x<-lp[o]-mean(lp);dd<-as.numeric(case[o]);ww<-w[o]
 gid<-cumsum(c(TRUE,diff(tt)!=0));ng<-max(gid);ends<-cumsum(tabulate(gid,ng))
 e0<-exp(beta*x);e<-ww*e0;s0<-cumsum(e)[ends];s1<-cumsum(e*x)[ends];s2<-cumsum(e*x*x)[ends]
 dw<-as.numeric(rowsum(ww*dd,gid,reorder=FALSE));xb<-s1/s0;info<-sum(dw*(s2/s0-xb^2))
 A<-rev(cumsum(rev(dw/s0)));Bb<-rev(cumsum(rev(dw*xb/s0)))
 rr<-dd*(x-xb[gid])-e0*(x*A[gid]-Bb[gid]);r<-numeric(n);r[o]<-rr
 list(info=info,residual=r,score=sum(w*r))
}

weighted_slope_precision<-function(outcome,time,case,lp,w,coef,code,Dh,Nh){
 N<-sum(Nh)
 if(outcome=='binary'){
  z<-logfit(lp,as.numeric(case),w);stopifnot(is.finite(z$b),abs(z$b-coef)<1e-7)
  psi<-N*(z$Ii[2,1]+z$Ii[2,2]*lp)*(as.numeric(case)-z$q);vmodel<-z$Ii[2,2]
 }else{
  z<-weighted_cox_parts(time,case,lp,w,coef);stopifnot(is.finite(z$info),z$info>0,abs(z$score)<1e-3)
  psi<-N*z$residual/z$info;vmodel<-1/z$info
 }
 vd<-0
 for(h in seq_along(Nh))for(ca in c(FALSE,TRUE)){
  ix<-which(code==h&case==ca);pop<-if(ca)Dh[h]else Nh[h]-Dh[h]
  if(pop==0||length(ix)==pop)next
  if(length(ix)<2){vd<-NA_real_;next}
  vd<-vd+(pop/N)^2*(1/length(ix)-1/pop)*var(psi[ix])
 }
 list(Vdesign=vd,Vfull_iid=sum(w*psi^2)/N^2,Vfull_model=vmodel)
}
