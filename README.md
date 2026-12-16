# CCRPsamplesize

**How many people need an expensive biomarker measurement?** When a
cohort already has outcome data, a case-cohort study can measure the
biomarker in a random subcohort and in additional cases. This R package
estimates the subcohort size needed to develop or externally validate a
risk prediction model with a binary or time-to-event outcome.

| Planning question | Start with | Worked example |
|---|---|---|
| How precise will the validation estimates be? | `cc_ref_cohort()` and `cc_val_size()` | [Validation and assay counts](inst/examples/validation.R) |
| How often will a validation study reach the target precision? | `cc_val_sim()` | [Simulated interval widths](inst/examples/validation.R) |
| How often will a new model have an acceptable calibration slope? | `cc_predictors()` and `cc_dev_size()` | [Development and stratified sampling](inst/examples/development.R) |

## Install from source

Download and extract the repository or clone it. In an R session with
the package root as the working directory, run the following commands.
A C++ toolchain is required. On Windows, install the version of Rtools
that matches your R installation.

```r
install.packages(c("Rcpp", "survival"))
install.packages(".", repos = NULL, type = "source")
```

## External validation

Suppose a cohort of 10,000 people includes 1,000 cases. The existing
model has a reported C statistic of 0.75. We want the full width of
the 95% confidence interval for the calibration slope to be at most 0.20.

```r
library(CCRPsamplesize)

ref <- cc_ref_cohort(
  "binary", N = 10000, n_cases = 1000, cstat = 0.75, K = 5, seed = 42
)
plan <- cc_val_size(ref, ci_width = c(slope = 0.20))
plan$metrics[, c("metric", "target_width", "feasible", "n_subcohort")]

m <- plan$metrics$n_subcohort
expected_assays <- m + 1000 * (1 - m / 10000)
expected_assays
```

The example gives **2,236 subcohort members** and about **3,012 people
to measure**. Under simple random sampling, about 224 of the 1,000 cases
are already in the subcohort. The other 776 need a measurement too.
The actual overlap varies with the draw.

### Compare designs and precision targets

```r
# Measure half the cases outside the subcohort.
partial <- cc_val_size(ref, ci_width = c(slope = 0.20), case_frac = 0.5)
partial$metrics$n_subcohort

# Ask whether even the full cohort could support a narrower interval.
strict <- cc_val_size(ref, ci_width = c(slope = 0.10))
strict$metrics[, c("width_all_measured", "feasible", "n_subcohort")]
```

Measuring half the outside cases raises the estimated subcohort size
to **3,622** in this example. For the narrower target, the full-cohort
width is about 0.153. No subcohort can achieve 0.10 under these assumptions.
The result reports `feasible = FALSE` and `n_subcohort = NA`.

| Design | How to specify it |
|---|---|
| Classic | Use the defaults for a simple random subcohort and all cases. |
| Stratified | Supply `strata` and named case counts to `cc_ref_cohort()`. For development, specify the predictor column and stratum boundaries in `cc_dev_size()`. |
| Generalised | Set `case_frac` to the fraction of cases to measure **outside** the subcohort. |

For several precision targets, pass a named vector to `ci_width`. Each
row has its own required subcohort size. The metrics are `oe` for
log(observed/expected), `slope` for the calibration slope, `cstat` for the
C statistic and `snb` for standardised net benefit. Check feasibility for
each metric. The default calculation also checks the probability of
sampling enough members from each outcome group within each stratum.

The [validation script](inst/examples/validation.R) compares all four
metrics, allocates participants across strata and uses `cc_val_sim()` to
estimate the size needed for an 80% chance of meeting a width target.
Check `status` and `interval_unavailable` before interpreting an estimate.
For a simulated fractional size, round up when planning recruitment.

## Model development

Consider a model with three predictor parameters. We want at least
an 80% chance that its calibration slope in the target population lies
between 0.9 and 1.1. This probability is called *assurance*.

```r
library(CCRPsamplesize)

pred <- cc_predictors(type = "normal", n_par = 3)
dev <- cc_dev_size(
  "binary", n_cohort = 5000, n_cases = 500, cstat = 0.75,
  predictors = pred, sizes = c(250, 1000, 2500),
  assurance = 0.80, band = c(0.9, 1.1),
  B = 100, n_target = 5000, seed = 42, cores = 1, verbose = FALSE
)
dev$search[, c("m", "assurance", "nonfinite")]
dev$sizes[, c("m", "confirm_assurance", "lo95", "hi95")]
```

| Candidate subcohort | Estimated assurance |
|---:|---:|
| 250 | 0.49 |
| 1,000 | 0.85 |
| 2,500 | 0.90 |

The smallest **tested** size meeting the target was 1,000. An independent
set of simulations gave an assurance of 0.88 with a 95% Monte Carlo
interval of approximately 0.80 to 0.94. Omit `sizes` to search by bisection.
The [development script](inst/examples/development.R) also demonstrates
how to simulate a pilot sample and resample its rows to preserve correlations.

## Choosing inputs

- **Predictor information.** For development, use `type = "normal"` when
  only the parameter count is known. Use `"marginal"` for independent
  draws from supplied distributions, or `"rows"` to resample pilot rows.
  For validation, supply either development linear predictors (`lp_dev`)
  or a C statistic (`cstat`). The latter assumes normally distributed scores.
- **Stratified validation.** Pair `lp_dev` with the corresponding
  `strata_dev`. When using `cstat` for a stratified time-to-event
  analysis, also supply `risk_by_stratum`. Name the stratum-specific
  inputs to match the levels of `strata`.
- **Time-to-event outcomes.** Use `outcome = "tte"`. Supply the horizon
  `t0` and follow-up times for people without an observed event
  (`censoring`) in the same units. A single value specifies fixed
  follow-up. For validation, supply the Kaplan-Meier
  risk at the horizon in `risk`. Censoring can make this differ from
  `n_cases / N`.
- **Full-cohort checks.** Use `cc_val_fullcohort()` to simulate validation
  with everyone measured. For time-to-event development,
  `cc_cstat_to_rsq()` converts an anticipated C statistic and event
  proportion to an approximate Cox-Snell R-squared.
- **Simulation uncertainty.** These examples use small values of `K`
  (reference outcome sets), `B` (replicates) and `n_target` (target
  population size). Increase them and repeat with different seeds to
  check stability before choosing a study size. Record the package version,
  inputs and seeds. See `?cc_dev_size` and `?cc_val_sim` for seed ranges.

## Running the examples and tests

The two scripts use synthetic inputs and can run independently after
installation, including outside a checkout.

```r
source(system.file("examples", "validation.R", package = "CCRPsamplesize"))
source(system.file("examples", "development.R", package = "CCRPsamplesize"))
```

To run the test suite from a checkout, install `testthat` (version 3 or
later) and the current package source first. The full suite includes
comparisons between one and two workers.

```r
Sys.setenv(NOT_CRAN = "true")
library(CCRPsamplesize)
testthat::test_dir("tests/testthat", stop_on_failure = TRUE)
source("tests/worked-examples.R")
```

## Data handling

Keep real study inputs and saved analysis objects outside the repository.
Row generators retain pilot predictor values. Reference cohorts can
contain resampled scores, stratum membership and follow-up times.
Saved calls can also include literal inputs. For bug reports, reproduce
the problem with synthetic inputs and share only the code needed to run it.

## Licence

[MIT](LICENSE.md) © 2026 Yangfan Li. Method references and assumptions
are listed in the function help pages.
