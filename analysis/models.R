estimate_dispersion <- function() {
replicated_groups <- dat[, .(
  n_individuals = uniqueN(individual)
), by = observation_group][n_individuals >= 2L, observation_group]

if (length(replicated_groups) < DISPERSION_MIN_GROUPS) {
  stop("Too few replicated groups to estimate assay-wide dispersion.")
}

set.seed(SEED)
dispersion_groups <- sample(
  replicated_groups,
  min(length(replicated_groups), DISPERSION_MAX_GROUPS),
  replace = FALSE
)

disp_dat <- copy(dat[observation_group %chin% dispersion_groups])
disp_dat[, individual := droplevels(factor(individual))]
disp_dat[, observation_group := factor(observation_group)]

dispersion_warnings <- character()
log_message("Estimating dispersion from", length(dispersion_groups), "groups")

dispersion_seconds <- system.time({
  dispersion_fit <- tryCatch(
    withCallingHandlers(
      glmmTMB(
        cbind(alt_count, ref_count) ~ individual + (1 | observation_group),
        family = betabinomial(link = "logit"),
        data = disp_dat
      ),
      warning = function(w) {
        dispersion_warnings <<- c(
          dispersion_warnings,
          conditionMessage(w)
        )
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) e
  )
})[["elapsed"]]

if (inherits(dispersion_fit, "error")) {
  stop("Dispersion model failed: ", conditionMessage(dispersion_fit))
}

dispersion_converged <-
  identical(dispersion_fit$fit$convergence, 0L) &&
  isTRUE(dispersion_fit$sdr$pdHess)

log_phi <- unname(fixef(dispersion_fit)$disp[[1L]])
phi <- exp(log_phi)
rho <- 1 / (phi + 1)

if (dispersion_converged && is.finite(rho) && rho >= RHO_BINOMIAL_BOUNDARY) {
  MODEL_FAMILY <- "betabinomial"
} else if (is.finite(rho) && rho < RHO_BINOMIAL_BOUNDARY) {
  MODEL_FAMILY <- "binomial"
} else {
  stop(
    "Dispersion did not converge and was not at the binomial boundary. ",
    "Inspect this assay-depth combination."
  )
}

list(log_phi=log_phi, MODEL_FAMILY=MODEL_FAMILY, dispersion_converged=dispersion_converged,phi=phi,rho=rho,dispersion_groups=dispersion_groups, dispersion_seconds=dispersion_seconds,dispersion_warnings=dispersion_warnings)
}
fit_model <- function(formula, d) {
  if (MODEL_FAMILY == "betabinomial") {
    first_attempt <- tryCatch(
      glmmTMB(
        formula,
        family = betabinomial(link = "logit"),
        data = d,
        start = list(betadisp = log_phi),
        map = list(betadisp = factor(NA))
      ),
      error = function(e) e
    )

    if (!inherits(first_attempt, "error")) {
      return(first_attempt)
    }

    if (!grepl(
      "unrecognized vector.*betadisp",
      conditionMessage(first_attempt)
    )) {
      stop(first_attempt)
    }

    glmmTMB(
      formula,
      family = betabinomial(link = "logit"),
      data = d,
      start = list(betad = log_phi),
      map = list(betad = factor(NA))
    )
  } else {
    glmmTMB(
      formula,
      family = binomial(link = "logit"),
      data = d
    )
  }
}

fit_global_lrt <- function(id) {
  d <- copy(dat[J(id)])
  d[, tissue := droplevels(factor(tissue))]
  d[, individual := droplevels(factor(individual))]

  warning_text <- character()
  fitted <- tryCatch(
    withCallingHandlers({
      null_fit <- fit_model(
        cbind(alt_count, ref_count) ~ individual,
        d
      )
      full_fit <- fit_model(
        cbind(alt_count, ref_count) ~ tissue + individual,
        d
      )
      list(null_fit = null_fit, full_fit = full_fit)
    }, warning = function(w) {
      warning_text <<- c(warning_text, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) e
  )

  meta <- d[1L, .(test_id, variant_id, ref, alt, assay)]

  if (inherits(fitted, "error")) {
    return(cbind(meta, data.table(
      status = "fit_error",
      n_tissues = uniqueN(d$tissue),
      n_observations = nrow(d),
      model_family = MODEL_FAMILY,
      LRT = NA_real_,
      df = NA_integer_,
      p_value = NA_real_,
      warning = conditionMessage(fitted)
    )))
  }

  null_fit <- fitted$null_fit
  full_fit <- fitted$full_fit
  null_convergence_code <- as.integer(null_fit$fit$convergence)
  full_convergence_code <- as.integer(full_fit$fit$convergence)
  null_pdHess <- isTRUE(null_fit$sdr$pdHess)
  full_pdHess <- isTRUE(full_fit$sdr$pdHess)
  converged <-
    isTRUE(null_convergence_code == 0L) &&
    isTRUE(full_convergence_code == 0L) &&
    null_pdHess &&
    full_pdHess

  ll_null <- as.numeric(logLik(null_fit))
  ll_full <- as.numeric(logLik(full_fit))
  df_lrt <- as.integer(
    attr(logLik(full_fit), "df") - attr(logLik(null_fit), "df")
  )
  lrt <- max(0, 2 * (ll_full - ll_null))
  p_value <- if (df_lrt > 0L) {
    pchisq(lrt, df = df_lrt, lower.tail = FALSE)
  } else {
    NA_real_
  }

  cbind(meta, data.table(
    status = if (converged) "ok" else "nonconverged",
    n_tissues = uniqueN(d$tissue),
    n_observations = nrow(d),
    min_depth = min(d$total_depth),
    median_depth = as.numeric(median(d$total_depth)),
    model_family = MODEL_FAMILY,
    null_convergence_code = null_convergence_code,
    full_convergence_code = full_convergence_code,
    null_pdHess = null_pdHess,
    full_pdHess = full_pdHess,
    LRT = lrt,
    df = df_lrt,
    p_value = p_value,
    warning = paste(unique(warning_text), collapse = " | ")
  ))
}


