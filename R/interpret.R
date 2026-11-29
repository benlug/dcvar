# ============================================================================
# Clinical Interpretation Helper
# ============================================================================

# Default thresholds for classifying correlation strength (Cohen's conventions
# adapted for copula correlations). These are used by interpret_rho_trajectory()
# and can be overridden via the strength_breaks parameter.
.default_strength_breaks <- c(strong = 0.7, moderate = 0.4, weak = 0.2)

# Default thresholds for classifying the magnitude of change in a trajectory.
.default_magnitude_breaks <- c(large = 0.5, moderate = 0.3, small = 0.1)

#' Interpret a rho trajectory in clinical terms
#'
#' Generates a human-readable interpretation of the estimated rho trajectory,
#' describing the overall trend, magnitude of change, and key features.
#'
#' @param object A fitted model object (`dcvar_fit`, `dcvar_covariate_fit`,
#'   `dcvar_hmm_fit`, `dcvar_constant_fit`, `dcvar_multilevel_fit`, or
#'   `dcvar_sem_fit`).
#' @param threshold Minimum absolute change in posterior-mean rho to be
#'   considered "meaningful" (default: 0.1).
#' @param strength_breaks Named numeric vector of thresholds for classifying
#'   correlation strength (default: `c(strong = 0.7, moderate = 0.4,
#'   weak = 0.2)`). Values above the highest threshold are "strong", etc.;
#'   values at or below the lowest threshold are classified as "negligible".
#' @param magnitude_breaks Named numeric vector of thresholds for classifying
#'   the magnitude of trajectory range (default: `c(large = 0.5, moderate = 0.3,
#'   small = 0.1)`). Values at or below the lowest threshold are classified as
#'   "negligible".
#' @param fluctuation_threshold Proportion of sign changes in first differences
#'   to flag "substantial fluctuation" (default: 0.3).
#' @param ... Additional arguments (unused).
#'
#' @return A character string with the interpretation (invisibly). The
#'   interpretation is also printed to the console.
#' @export
#'
#' @examples
#' \donttest{
#' sim <- simulate_dcvar(
#'   n_time = 12,
#'   rho_trajectory = rho_decreasing(12),
#'   seed = 1
#' )
#' fit <- dcvar(
#'   sim$Y_df,
#'   vars = c("y1", "y2"),
#'   chains = 1,
#'   iter_warmup = 10,
#'   iter_sampling = 10,
#'   refresh = 0,
#'   seed = 1
#' )
#' interpret_rho_trajectory(fit)
#' }
interpret_rho_trajectory <- function(object, threshold = 0.1,
                                     strength_breaks = .default_strength_breaks,
                                     magnitude_breaks = .default_magnitude_breaks,
                                     fluctuation_threshold = 0.3,
                                     ...) {
  .classify <- function(value, breaks) {
    # breaks must be sorted descending (e.g., c(strong = 0.7, moderate = 0.4, weak = 0.2))
    for (i in seq_along(breaks)) {
      if (value > breaks[i]) return(names(breaks)[i])
    }
    "negligible"
  }

  # Clayton fits have no Gaussian-copula rho trajectory; interpret the
  # dependence via Kendall's tau instead of calling rho_trajectory().
  if (object$model == "constant" && identical(object$copula %||% "gaussian", "clayton")) {
    tau_df <- dependence_summary(object)
    tau_val <- tau_df$mean[1]
    # tau lives on a compressed scale relative to rho (rho = sin(pi * tau / 2)
    # for a Gaussian copula), so classify the rho-equivalent value to keep the
    # strength labels comparable with the Gaussian branch.
    rho_equiv <- sin(pi * tau_val / 2)
    strength <- .classify(abs(rho_equiv), strength_breaks)
    direction <- if (tau_val > 0) "positive" else "negative"

    msg <- sprintf(
      "Constant Clayton copula model: The estimated Kendall's tau is %.3f (%s %s coupling).\nThis suggests a stable, time-invariant dependence structure between the variables.",
      tau_val, strength, direction
    )
    cat(msg, "\n")
    return(invisible(msg))
  }

  rho_df <- rho_trajectory(object)

  model_label <- switch(object$model,
    constant = "Constant copula",
    dcvar = "DC-VAR",
    dcvar_tv = "TV DC-VAR",
    dcvar_covariate = "Covariate DC-VAR",
    dcvar_covariate_nodrift = "Covariate DC-VAR (no drift)",
    hmm = "HMM Copula",
    multilevel = "Multilevel Copula VAR",
    multilevel_tv = "TV Multilevel Copula VAR",
    sem = "SEM Copula VAR",
    sem_tv = "TV SEM Copula VAR",
    object$model
  )

  if (object$model %in% c("constant", "multilevel", "multilevel_tv", "sem")) {
    rho_val <- rho_df$mean[1]
    strength <- .classify(abs(rho_val), strength_breaks)
    direction <- if (rho_val > 0) "positive" else "negative"

    msg <- sprintf(
      "%s model: The estimated correlation is %.3f (%s %s coupling).\nThis suggests a stable, time-invariant dependence structure between the variables.",
      model_label, rho_val, strength, direction
    )
    cat(msg, "\n")
    return(invisible(msg))
  }

  rho_mean <- rho_df$mean
  n <- length(rho_mean)
  rho_start <- rho_mean[1]
  rho_end <- rho_mean[n]
  delta <- rho_end - rho_start
  rho_min <- min(rho_mean)
  rho_max <- max(rho_mean)
  rho_range <- rho_max - rho_min

  # Classify overall trend
  if (abs(delta) < threshold) {
    trend <- "relatively stable"
  } else if (delta < -threshold) {
    trend <- "decreasing (decoupling)"
  } else {
    trend <- "increasing (strengthening coupling)"
  }

  # Classify magnitude
  magnitude <- .classify(rho_range, magnitude_breaks)

  # Detect non-monotonicity
  diffs <- diff(rho_mean)
  n_sign_changes <- sum(diff(sign(diffs)) != 0)
  nonmono <- if (n_sign_changes > (n - 2) * fluctuation_threshold) {
    " The trajectory shows substantial fluctuation, suggesting non-monotonic dynamics."
  } else {
    ""
  }

  msg <- sprintf(
    paste0(
      "%s model: The dependence trajectory is %s (rho: %.3f -> %.3f, delta = %.3f).\n",
      "Range: [%.3f, %.3f] (%s variation).%s"
    ),
    model_label, trend, rho_start, rho_end, delta,
    rho_min, rho_max, magnitude, nonmono
  )

  if (object$model == "hmm") {
    states <- hmm_states(object)
    state_rhos <- states$rho_state$mean
    msg <- paste0(msg, sprintf(
      "\nHMM states: %s (rho = %s).",
      paste(paste0("State ", seq_along(state_rhos)), collapse = ", "),
      paste(sprintf("%.3f", state_rhos), collapse = ", ")
    ))
  }

  cat(msg, "\n")
  invisible(msg)
}
