# Unit tests for the internal calculation engine.
#
# Strategy (see CRAN review feedback): because the Shiny interface itself
# cannot be checked automatically, we test the non-exported calculation
# functions so that breaking changes in R or in the 'lrstat' / 'powerSurvEpi'
# packages are detected. Tests combine three layers:
#   (1) regression baselines pinned to the current correct output,
#   (2) invariants that must always hold (positivity, monotonicity, identities),
#   (3) analytically verifiable values (e.g. exponential event probabilities).

test_that("build_piecewise reproduces the exact exponential hazards", {
  pw <- build_piecewise(median_ctrl = 12, hr = 0.7, lag_time = 0)
  # Analytic truth: control hazard = log(2)/median; exp hazard = HR * control.
  expect_equal(pw$piecewise_time, 0)
  expect_equal(pw$lambda2, log(2) / 12)
  expect_equal(pw$lambda1, log(2) / 12 * 0.7)
})

test_that("build_piecewise encodes a delayed treatment effect", {
  pw <- build_piecewise(median_ctrl = 12, hr = 0.5, lag_time = 6)
  expect_equal(pw$piecewise_time, c(0, 6))
  # During the lag both arms share the control hazard.
  expect_equal(pw$lambda2, c(log(2) / 12, log(2) / 12))
  expect_equal(pw$lambda1, c(log(2) / 12, log(2) / 12 * 0.5))
})

test_that("Freedman sample size matches the reference case (regression + analytic)", {
  res <- calc_freedman_ssize(alpha = 0.05, power = 0.80, testType = "two",
                             allocationRatio = 1, median_ctrl = 12, hr = 0.8,
                             study_duration = 48)
  expect_true(res$ok)
  # Regression baselines (current correct output).
  expect_equal(as.numeric(res$nE), 348)
  expect_equal(as.numeric(res$nC), 348)
  expect_equal(as.numeric(res$N),  696)
  expect_equal(as.numeric(res$D),  637)
  # Analytic truth: event probability under an exponential model.
  expect_equal(res$pC, round(1 - exp(-(log(2) / 12) * 48), 4))   # 0.9375
  expect_equal(res$pE, round(1 - exp(-(log(2) / 12) * 0.8 * 48), 4))  # 0.8912
  # Invariants.
  expect_equal(as.numeric(res$N), as.numeric(res$nE) + as.numeric(res$nC))
  expect_lte(as.numeric(res$D), as.numeric(res$N))
})

test_that("Freedman power round-trips back to the target", {
  ss  <- calc_freedman_ssize(alpha = 0.05, power = 0.80, testType = "two",
                             allocationRatio = 1, median_ctrl = 12, hr = 0.8,
                             study_duration = 48)
  pwr <- calc_freedman_power(nE = as.numeric(ss$nE), nC = as.numeric(ss$nC),
                             alpha = 0.05, testType = "two",
                             median_ctrl = 12, hr = 0.8, study_duration = 48)
  expect_true(pwr$ok)
  expect_equal(as.numeric(pwr$power), 0.80, tolerance = 0.01)
})

test_that("Freedman sample size increases with the target power (monotonicity)", {
  n80 <- calc_freedman_ssize(0.05, 0.80, "two", 1, 12, 0.8, 48)
  n90 <- calc_freedman_ssize(0.05, 0.90, "two", 1, 12, 0.8, 48)
  expect_gt(as.numeric(n90$N), as.numeric(n80$N))
})

test_that("lrstat sample size matches the reference simulation case", {
  raw <- calc_lrstat_ssize(alpha = 0.05, power = 0.80, testType = "two",
                           allocationRatio = 1, accrualDuration = 18,
                           followupTime = 48, median_ctrl = 12, hr = 0.7,
                           lag_time = 0, dropout_rate = 0.05,
                           accrual_intensity = 10)
  p <- parse_lrstat(raw)
  expect_true(p$ok)
  expect_true(p$n_total %in% c(285, 286))   # platform rounding differs
  expect_true(p$n_events %in% c(247, 248))  # platform rounding differs
  expect_equal(p$study_duration, 65.8)
  expect_gte(p$power, 0.80)        # solved to at least the target power
  expect_lte(p$n_events, p$n_total)
})

test_that("lrstat sample size matches the retinitis pigmentosa case", {
  raw <- calc_lrstat_ssize(alpha = 0.05, power = 0.80, testType = "two",
                           allocationRatio = 1, accrualDuration = 36,
                           followupTime = 48, median_ctrl = 36, hr = 0.67,
                           lag_time = 0, dropout_rate = 0.02,
                           accrual_intensity = 5.55)
  p <- parse_lrstat(raw)
  expect_true(p$ok)
  expect_equal(p$n_total, 320)
  expect_equal(p$n_events, 197)
})

test_that("parse_lrstat reports upstream errors gracefully", {
  out <- parse_lrstat(list(error = "boom"))
  expect_false(out$ok)
  expect_equal(out$msg, "boom")
})

test_that("event-prediction timeline is internally consistent", {
  df <- predict_events_timeline(accrualDuration = 18, maxTime = 66,
                                accrualIntensity = 10,
                                lambda_ctrl = log(2) / 12,
                                lambda_exp = log(2) / 12 * 0.7,
                                allocationRatio = 1)
  expect_s3_class(df, "data.frame")
  # Enrolment is non-decreasing and caps at accrual rate * accrual duration.
  expect_false(is.unsorted(df$cumulative_enrolled))
  expect_equal(max(df$cumulative_enrolled), 180)
  # Events can never exceed the number enrolled.
  expect_true(all(df$cumulative_events <= df$cumulative_enrolled))
})
