#' @export
print.cc_dev_size <- function(x, ...) {
  cat("Case-cohort development sizing (", x$outcome, ")\n", sep = "")
  cat(sprintf("  cohort %d | anticipated cases %g | %d predictor parameters | anticipated C %.2f (reference model %.3f)\n",
              x$n_cohort, x$n_cases, x$n_par, x$cstat, x$reference$cstat))
  cat(sprintf("  design: %s%s | case-mix: %s | B = %d\n",
              if (x$n_strata > 1L) sprintf("subcohort stratified in %d strata", x$n_strata) else "simple random subcohort",
              if (x$case_frac < 1) sprintf(", %g of the cases outside the subcohort measured", x$case_frac) else ", all cases measured",
              x$casemix, x$B))
  tab <- x$search; tab$assurance <- round(tab$assurance, 3); tab$mean_slope <- round(tab$mean_slope, 3)
  tab$sd_slope <- round(tab$sd_slope, 3); tab$mean_sampled_cases <- round(tab$mean_sampled_cases, 1)
  cat(if (isTRUE(x$given_sizes)) "  given sizes:\n" else "  sizes evaluated by the search:\n"); print(tab, row.names = FALSE)
  cat(sprintf("  target: P(%.2f <= calibration slope <= %.2f) >= %.2f\n", x$band[1], x$band[2], x$assurance))
  if (is.na(x$n_subcohort) && isTRUE(x$given_sizes)) {
    cat("  none of the given sizes reaches the target (no search was made)\n")
  } else if (is.na(x$n_subcohort)) {
    cat(sprintf("  not attained: with every cohort member measured the assurance is %s\n",
                if (is.finite(x$assurance_all_measured)) sprintf("%.3f", x$assurance_all_measured) else "not estimated"))
  } else {
    cat(sprintf("  subcohort size (%s): %d\n", if (isTRUE(x$given_sizes)) "smallest given size reaching the target" else "first evaluated size reaching the target", x$n_subcohort))
    s <- x$sizes[x$sizes$rule == "first_passing", ]
    if (is.finite(s$confirm_assurance))
      cat(sprintf("  re-estimated with independent replicates: %.3f (exact 95%% interval %.3f to %.3f)\n", s$confirm_assurance, s$lo95, s$hi95))
    if (nrow(x$sizes) > 1L) { cat("  other readings of the same search:\n"); t2 <- x$sizes[-1, ]; t2[, 3:7] <- round(t2[, 3:7], 3); print(t2, row.names = FALSE) }
    if (is.finite(x$assurance_all_measured)) cat(sprintf("  assurance with every cohort member measured: %.3f\n", x$assurance_all_measured))
  }
  invisible(x)
}

#' @export
print.cc_ref_cohort <- function(x, ...) {
  cat("Reference cohort for case-cohort validation (", x$outcome, ")\n", sep = "")
  cat(sprintf("  cohort %d | cases %g | %d strat%s | %s | calibration slope %g | K = %d outcome sets\n", x$N, sum(x$Dh), x$H,
              if (x$H == 1L) "um" else "a",
              if (is.na(x$cstat_input)) "linear predictor resampled from the development study" else
                sprintf("normal linear predictor from C = %.3f (SD %.3f)", x$cstat_input, x$lp_sd_input), x$slope, x$K))
  tab <- data.frame(measure = MET, reference_value = round(unname(x$truth[MET]), 4),
                    width_all_measured = round(3.92 * sqrt(unname(x$Vfull[MET])), 4))
  cat("  reference values and 95% interval widths with every member measured:\n"); print(tab, row.names = FALSE)
  invisible(x)
}

#' @export
print.cc_val_size <- function(x, ...) {
  cat("Case-cohort validation sizing, closed form (", x$outcome, ")\n", sep = "")
  cat(sprintf("  cohort %d | cases %g | %s%s\n", x$N, x$n_cases,
              if (x$H > 1L) sprintf("subcohort stratified in %d strata", x$H) else "simple random subcohort",
              if (x$case_frac < 1) sprintf(" | %g of the cases outside the subcohort measured", x$case_frac) else " | all cases measured"))
  tab <- x$metrics[, c("metric", "target_width", "width_all_measured", "full_share_of_target", "feasible", "n_subcohort", "planned_width")]
  tab$width_all_measured <- round(tab$width_all_measured, 4); tab$full_share_of_target <- round(tab$full_share_of_target, 3)
  tab$planned_width <- round(tab$planned_width, 4)
  print(tab, row.names = FALSE)
  if (any(!x$metrics$feasible)) {
    if (x$m_cap < x$N) { cat(sprintf("  feasible = FALSE: the target is not attained at the largest admissible subcohort (%d, limited by the allocation shares); width there:\n", x$m_cap))
      t2 <- x$metrics[!x$metrics$feasible, c("metric", "target_width", "width_at_cap")]; t2$width_at_cap <- round(t2$width_at_cap, 4); print(t2, row.names = FALSE)
    } else cat("  feasible = FALSE: the target is not attained with any subcohort; `width_all_measured` is the width with every member measured\n")
  }
  if (x$H > 1L && any(x$metrics$feasible)) { cat("  subcohort per stratum:\n"); print(x$allocation) }
  invisible(x)
}

#' @export
print.cc_val_sim <- function(x, ...) {
  cat("Case-cohort validation sizing, simulation route (", x$outcome, ")\n", sep = "")
  cat(sprintf("  cohort %d | %d repetitions\n", x$N, x$B))
  tab <- x$sizes[, c("tier", "cf", "metric", "width_target", "prob", "m_closed", "m_mean", "m_prob", "m_prob_lo95", "m_prob_hi95", "status")]
  for (v in c("m_mean", "m_prob", "m_prob_lo95", "m_prob_hi95")) tab[[v]] <- round(tab[[v]])
  names(tab)[names(tab) == "cf"] <- "case_frac"
  if (length(unique(tab$tier)) == 1L) tab$tier <- NULL
  print(tab, row.names = FALSE)
  cat("  m_closed: closed form; m_mean: mean interval width meets the target; m_prob: a single study's width is within the target with probability `prob`\n")
  invisible(x)
}
