# Internal calculation engine for survSampleSize.
#
# These functions are not exported. They wrap the 'lrstat' (Lu 2021) and
# 'powerSurvEpi' (Freedman 1982) routines used by the Shiny application and
# are unit-tested under tests/testthat so that breaking changes in R or in the
# upstream packages are detected automatically.

# Build piecewise hazard parameters, optionally with a delayed treatment
# effect (DTE): during the lag period both arms share the control hazard.
build_piecewise <- function(median_ctrl, hr, lag_time) {
  lambda_ctrl <- log(2) / median_ctrl
  lambda_exp  <- lambda_ctrl * hr
  if (lag_time > 0) {
    list(piecewise_time = c(0, lag_time),
         lambda1        = c(lambda_ctrl, lambda_exp),
         lambda2        = c(lambda_ctrl, lambda_ctrl))
  } else {
    list(piecewise_time = 0,
         lambda1        = lambda_exp,
         lambda2        = lambda_ctrl)
  }
}

# Normalise the structure returned by lrstat::lrsamplesize() / lrstat::lrpower()
# across package versions into a flat list.
parse_lrstat <- function(res) {
  if (!is.null(res$error)) return(list(ok = FALSE, msg = res$error))

  if (!is.null(res$resultsUnderH1)) {
    ov  <- res$resultsUnderH1$overallResults
    pwr <- tryCatch(ov$overallReject, error = function(e) NA)
    return(list(ok = TRUE,
                n_total        = ceiling(ov$numberOfSubjects),
                n_events       = ceiling(ov$numberOfEvents),
                study_duration = round(ov$studyDuration, 1),
                power          = round(pwr, 4)))
  }

  if (!is.null(res$overallResults)) {
    ov  <- res$overallResults
    pwr <- tryCatch(ov$overallReject, error = function(e) NA)
    n   <- tryCatch(ov$numberOfSubjects, error = function(e) NA)
    d   <- tryCatch(ov$numberOfEvents,   error = function(e) NA)
    dur <- tryCatch(ov$studyDuration,    error = function(e) NA)
    return(list(ok = TRUE,
                n_total        = if (!is.null(n) && length(n) > 0 && !is.na(n)) ceiling(n) else NA,
                n_events       = if (!is.null(d) && length(d) > 0 && !is.na(d)) ceiling(d) else NA,
                study_duration = if (!is.null(dur) && length(dur) > 0 && !is.na(dur)) round(dur, 1) else NA,
                power          = if (!is.null(pwr) && length(pwr) > 0) round(pwr, 4) else NA))
  }

  if (!is.null(res$numberOfSubjects)) {
    pwr <- tryCatch(res$overallReject, error = function(e) NA)
    return(list(ok = TRUE,
                n_total        = ceiling(res$numberOfSubjects),
                n_events       = ceiling(res$numberOfEvents),
                study_duration = round(res$studyDuration, 1),
                power          = round(pwr, 4)))
  }

  list(ok = FALSE, msg = "Unable to parse lrstat output; please update the package.")
}

# lrstat: solve for the sample size given the target power.
calc_lrstat_ssize <- function(alpha, power, testType, allocationRatio,
                              accrualDuration, followupTime,
                              median_ctrl, hr, lag_time,
                              dropout_rate, accrual_intensity,
                              hazardRatioH0 = 1, rho1 = 0, rho2 = 0) {
  alpha_adj <- if (testType == "two") alpha / 2 else alpha
  beta_adj  <- 1 - power
  gamma     <- if (dropout_rate > 0) -log(1 - dropout_rate) / 12 else 0
  pw        <- build_piecewise(median_ctrl, hr, lag_time)
  tryCatch({
    lrstat::lrsamplesize(
      beta                   = beta_adj,
      alpha                  = alpha_adj,
      allocationRatioPlanned = allocationRatio,
      accrualDuration        = accrualDuration,
      followupTime           = followupTime,
      piecewiseSurvivalTime  = pw$piecewise_time,
      lambda1                = pw$lambda1,
      lambda2                = pw$lambda2,
      gamma1                 = gamma,
      gamma2                 = gamma,
      accrualIntensity       = accrual_intensity,
      hazardRatioH0          = hazardRatioH0,
      rho1                   = rho1,
      rho2                   = rho2,
      rounding               = TRUE
    )
  }, error = function(e) list(error = e$message))
}

# lrstat: solve for the power given the total sample size N.
calc_lrstat_power <- function(n_total, alpha, testType, allocationRatio,
                              accrualDuration, followupTime,
                              median_ctrl, hr, lag_time,
                              dropout_rate, accrual_intensity,
                              hazardRatioH0 = 1, rho1 = 0, rho2 = 0) {
  alpha_adj         <- if (testType == "two") alpha / 2 else alpha
  gamma             <- if (dropout_rate > 0) -log(1 - dropout_rate) / 12 else 0
  pw                <- build_piecewise(median_ctrl, hr, lag_time)
  intensity_implied <- n_total / accrualDuration

  tryCatch({
    lrstat::lrpower(
      kMax                   = 1,
      alpha                  = alpha_adj,
      allocationRatioPlanned = allocationRatio,
      accrualDuration        = accrualDuration,
      followupTime           = followupTime,
      piecewiseSurvivalTime  = pw$piecewise_time,
      lambda1                = pw$lambda1,
      lambda2                = pw$lambda2,
      gamma1                 = gamma,
      gamma2                 = gamma,
      accrualIntensity       = intensity_implied,
      hazardRatioH0          = hazardRatioH0,
      rho1                   = rho1,
      rho2                   = rho2
    )
  }, error = function(e) list(error = e$message))
}

# powerSurvEpi (Freedman): solve for the sample size given the target power.
calc_freedman_ssize <- function(alpha, power, testType, allocationRatio,
                                median_ctrl, hr, study_duration) {
  lambda_ctrl <- log(2) / median_ctrl
  pC <- min(max(1 - exp(-lambda_ctrl * study_duration), 1e-6), 1 - 1e-6)
  pE <- min(max(1 - exp(-lambda_ctrl * hr * study_duration), 1e-6), 1 - 1e-6)
  alpha_pkg <- if (testType == "one") 2 * alpha else alpha
  tryCatch({
    res <- powerSurvEpi::ssizeCT.default(power = power, k = allocationRatio,
                                         pE = pE, pC = pC, RR = hr, alpha = alpha_pkg)
    nE <- ceiling(res["nE"])
    nC <- ceiling(res["nC"])
    list(ok = TRUE, nE = nE, nC = nC, N = nE + nC,
         D = ceiling(nE * pE + nC * pC),
         pC = round(pC, 4), pE = round(pE, 4),
         alloc = paste0(allocationRatio, ":1"))
  }, error = function(e) list(ok = FALSE, msg = e$message))
}

# powerSurvEpi (Freedman): solve for the power given nE and nC.
calc_freedman_power <- function(nE, nC, alpha, testType,
                                median_ctrl, hr, study_duration) {
  lambda_ctrl <- log(2) / median_ctrl
  pC <- min(max(1 - exp(-lambda_ctrl * study_duration), 1e-6), 1 - 1e-6)
  pE <- min(max(1 - exp(-lambda_ctrl * hr * study_duration), 1e-6), 1 - 1e-6)
  alpha_pkg <- if (testType == "one") 2 * alpha else alpha
  tryCatch({
    pwr <- powerSurvEpi::powerCT.default(nE = nE, nC = nC,
                                         pE = pE, pC = pC, RR = hr, alpha = alpha_pkg)
    list(ok = TRUE, power = round(pwr, 4),
         pC = round(pC, 4), pE = round(pE, 4))
  }, error = function(e) list(ok = FALSE, msg = e$message))
}

# Predict the cumulative number of events at each calendar time point,
# accounting for staggered accrual, delayed effect and exponential dropout.
predict_events_timeline <- function(accrualDuration, maxTime, accrualIntensity,
                                    lambda_ctrl, lambda_exp, allocationRatio,
                                    lag_time = 0, dropout_hazard = 0,
                                    n_pts = 50) {
  times <- seq(0, maxTime, length.out = n_pts)
  r     <- allocationRatio / (1 + allocationRatio)

  tau_grid <- seq(0, maxTime, length.out = 400)
  dt       <- tau_grid[2] - tau_grid[1]

  haz_exp  <- ifelse(tau_grid < lag_time, lambda_ctrl, lambda_exp)
  haz_ctrl <- rep(lambda_ctrl, length(tau_grid))

  cumhaz_exp  <- cumsum(haz_exp)  * dt
  cumhaz_ctrl <- cumsum(haz_ctrl) * dt
  cumhaz_drop <- dropout_hazard * tau_grid

  dens_exp  <- haz_exp  * exp(-cumhaz_exp  - cumhaz_drop)
  dens_ctrl <- haz_ctrl * exp(-cumhaz_ctrl - cumhaz_drop)

  Pevent_exp  <- cumsum(dens_exp)  * dt
  Pevent_ctrl <- cumsum(dens_ctrl) * dt

  f_exp  <- stats::approxfun(tau_grid, Pevent_exp,  rule = 2)
  f_ctrl <- stats::approxfun(tau_grid, Pevent_ctrl, rule = 2)

  expected_events <- sapply(times, function(t) {
    enroll_end <- min(t, accrualDuration)
    if (enroll_end <= 0) return(0)
    s_pts <- seq(0, enroll_end, length.out = 80)
    ds    <- s_pts[2] - s_pts[1]
    tau   <- t - s_pts
    sum(accrualIntensity * ((1 - r) * f_ctrl(tau) + r * f_exp(tau))) * ds
  })

  enrolled <- pmin(times, accrualDuration) * accrualIntensity
  data.frame(
    time_month        = round(times, 1),
    cumulative_enrolled = floor(enrolled),
    cumulative_events   = floor(expected_events)
  )
}
