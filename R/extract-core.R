# ============================================================================
# Extraction Core: S3 Generics, Draws, and Shared Helpers
# ============================================================================

#' Extract the rho trajectory with credible intervals
#'
#' Returns a data frame with the posterior mean, SD, and quantiles of the
#' time-varying correlation at each time point.
#'
#' @param object A fitted model object (`dcvar_fit`, `dcvar_covariate_fit`,
#'   `dcvar_hmm_fit`, `dcvar_constant_fit`, `dcvar_multilevel_fit`, or
#'   `dcvar_sem_fit`).
#' @param probs Numeric vector of quantile probabilities (default: `c(0.025, 0.1, 0.5, 0.9, 0.975)`).
#' @param ... Additional arguments (unused).
#'
#' @return A data frame with columns `time`, `mean`, `sd`, and one column per
#'   quantile (e.g., `q2.5`, `q10`, `q50`, `q90`, `q97.5`). For
#'   `dcvar_constant_fit` objects, the constant rho is expanded to all `n_time - 1`
#'   time points for consistency with the time-varying models.
#'
#' @seealso [plot_rho()] to visualize the trajectory,
#'   [interpret_rho_trajectory()] for a text-based summary,
#'   [var_params()] for VAR parameter extraction.
#' @export
rho_trajectory <- function(object, ...) {
  UseMethod("rho_trajectory")
}

#' @rdname rho_trajectory
#' @export
rho_trajectory.default <- function(object, ...) {
  cli_abort("{.fun rho_trajectory} is not defined for objects of class {.cls {class(object)[[1]]}}.")
}

#' Extract a unified dependence summary
#'
#' Returns posterior summaries for Kendall's tau, using the fitted copula
#' family to transform the model-specific dependence parameter. For Gaussian
#' copulas, `tau = 2 / pi * asin(rho)`. For Clayton copulas,
#' `tau = theta / (theta + 2)`.
#'
#' @param object A fitted model object.
#' @param probs Numeric vector of quantile probabilities.
#' @param ... Additional arguments (unused).
#'
#' @return A data frame with columns `time`, `mean`, `sd`, and one column per
#'   requested quantile.
#' @export
dependence_summary <- function(object, ...) {
  UseMethod("dependence_summary")
}

#' @rdname dependence_summary
#' @export
dependence_summary.default <- function(object, ...) {
  cli_abort("{.fun dependence_summary} is not defined for objects of class {.cls {class(object)[[1]]}}.")
}

#' Extract the time-varying VAR coefficient trajectories
#'
#' Returns posterior summaries of the four VAR(1) coefficient paths
#' phi11(t), phi12(t), phi21(t), phi22(t) from a time-varying DC-VAR fit.
#' For fits with `tv_phi = FALSE` the constant baseline coefficients are
#' tiled over time so the return shape does not depend on the flag.
#'
#' @param object A fitted model object.
#' @param probs Numeric vector of quantile probabilities
#'   (default: `c(0.025, 0.1, 0.5, 0.9, 0.975)`).
#' @param unit For `dcvar_multilevel_tv_fit` objects, optional unit selector.
#'   Use `NULL` (default) for the population-level Phi path, `"all"` for all
#'   unit-specific paths, or a vector of unit IDs for selected unit paths.
#' @param ... Additional arguments (unused).
#'
#' @return A data frame with columns `time`, `coefficient` (one of
#'   `"phi11"`, `"phi12"`, `"phi21"`, `"phi22"`), `mean`, `sd`, and one
#'   column per requested quantile.
#' @seealso [sigma_trajectory()], [rho_trajectory()], [plot_phi_trajectory()]
#' @export
phi_trajectory <- function(object, ...) {
  UseMethod("phi_trajectory")
}

#' @rdname phi_trajectory
#' @export
phi_trajectory.default <- function(object, ...) {
  cli_abort("{.fun phi_trajectory} is not defined for objects of class {.cls {class(object)[[1]]}}.")
}

#' Extract the time-varying residual scale trajectories
#'
#' Returns posterior summaries of the per-variable residual scale paths from
#' a time-varying DC-VAR fit. The reported value is each margin family's
#' natural residual scale: the innovation SD for normal/skew-normal
#' dimensions, and the (time-constant) `sigma_exp` / `sigma_gam` for
#' exponential and gamma dimensions. For fits with `tv_sigma = FALSE` the
#' constant baselines are tiled over time so the return shape does not depend
#' on the flag.
#'
#' @param object A fitted model object.
#' @param probs Numeric vector of quantile probabilities
#'   (default: `c(0.025, 0.1, 0.5, 0.9, 0.975)`).
#' @param ... Additional arguments (unused).
#'
#' @return A data frame with columns `time`, `variable`, `mean`, `sd`, and
#'   one column per requested quantile.
#' @seealso [phi_trajectory()], [rho_trajectory()], [plot_sigma_trajectory()]
#' @export
sigma_trajectory <- function(object, ...) {
  UseMethod("sigma_trajectory")
}

#' @rdname sigma_trajectory
#' @export
sigma_trajectory.default <- function(object, ...) {
  cli_abort("{.fun sigma_trajectory} is not defined for objects of class {.cls {class(object)[[1]]}}.")
}

#' Extract VAR(1) parameter summaries
#'
#' Returns posterior summaries for the VAR parameters: intercepts (mu),
#' coefficients (Phi), innovation SDs (sigma_eps), and sigma_omega (DC-VAR only).
#'
#' @param object A fitted model object.
#' @param ... Additional arguments (unused).
#'
#' @return A named list of data frames with columns `variable`, `mean`, `sd`,
#'   `q2.5`, `q97.5`.
#' @export
var_params <- function(object, ...) {
  UseMethod("var_params")
}

#' @rdname var_params
#' @export
var_params.default <- function(object, ...) {
  cli_abort("{.fun var_params} is not defined for objects of class {.cls {class(object)[[1]]}}.")
}

#' Extract covariate effect summaries
#'
#' Returns posterior summaries for the Fisher-z intercept and covariate
#' effects. The residual random-walk innovation scale `sigma_omega` is
#' reported separately by [var_params()] for `drift = TRUE` fits.
#'
#' @param object A `dcvar_covariate_fit` object.
#' @param probs Numeric vector of quantile probabilities (default:
#'   `c(0.025, 0.5, 0.975)`).
#' @param ... Additional arguments (unused).
#'
#' @return A data frame with one row per effect and columns `term`, `variable`,
#'   `mean`, `sd`, and one column per requested quantile.
#' @export
covariate_effects <- function(object, ...) {
  UseMethod("covariate_effects")
}

#' @rdname covariate_effects
#' @export
covariate_effects.default <- function(object, ...) {
  cli_abort("{.fun covariate_effects} is not defined for objects of class {.cls {class(object)[[1]]}}.")
}

#' Extract HMM state information
#'
#' Returns state posteriors, Viterbi path, state-specific rho values,
#' and the transition matrix from an HMM copula fit.
#'
#' @param object A `dcvar_hmm_fit` object.
#' @param ... Additional arguments (unused).
#'
#' @return A named list with:
#'   - `gamma`: T_eff x K matrix of posterior state probabilities
#'   - `viterbi`: integer vector, the Viterbi (MAP) state path decoded from
#'     the posterior-mean emission log-likelihoods, transition matrix, and
#'     initial state probabilities (a plug-in estimator, not a full posterior
#'     summary of the path)
#'   - `rho_state`: list with `mean`, `lower`, `upper` for each state
#'   - `A`: K x K posterior mean transition matrix
#'   - `rho_hmm`: posterior-averaged rho trajectory
#' @export
hmm_states <- function(object, ...) {
  UseMethod("hmm_states")
}

#' @rdname hmm_states
#' @export
hmm_states.default <- function(object, ...) {
  cli_abort("{.fun hmm_states} is not defined for objects of class {.cls {class(object)[[1]]}}.")
}

#' Extract per-state parameters from a Markov-switching HMM fit
#'
#' Assembles the state-specific VAR parameters of a switching `dcvar_hmm()` fit
#' into a per-state view: the intercepts, the effective VAR(1) coefficient matrix
#' (`Phi_base` plus the per-state deviations on the switching coefficients), the
#' margin scale/shape parameters, and the per-state marginal family labels. For
#' components that are NOT state-specific the shared estimate is tiled across all
#' states, so the return shape does not depend on which components switch.
#'
#' @param object A `dcvar_hmm_fit` object.
#' @param ... Additional arguments (unused).
#'
#' @return A list with `families` (a K x D character matrix), `rho_state`
#'   (length-K), `mu` (a K x D matrix of posterior means), `Phi` (a length-K list
#'   of D x D posterior-mean coefficient matrices), and `scales` (a data frame of
#'   per-state margin scale/shape posterior means; shared scales are tiled across
#'   states).
#' @seealso [hmm_states()], [var_params()]
#' @export
hmm_state_params <- function(object, ...) {
  UseMethod("hmm_state_params")
}

#' @rdname hmm_state_params
#' @export
hmm_state_params.default <- function(object, ...) {
  cli_abort("{.fun hmm_state_params} is not defined for objects of class {.cls {class(object)[[1]]}}.")
}

#' Extract random effects from a multilevel fit
#'
#' Returns posterior summaries for unit-specific VAR coefficients.
#'
#' @param object A `dcvar_multilevel_fit` object.
#' @param ... Additional arguments (unused).
#'
#' @return A data frame with columns `unit`, `parameter`, `mean`, `sd`,
#'   `q2.5`, `q97.5`.
#' @export
random_effects <- function(object, ...) {
  UseMethod("random_effects")
}

#' @rdname random_effects
#' @export
random_effects.default <- function(object, ...) {
  cli_abort("{.fun random_effects} is not defined for objects of class {.cls {class(object)[[1]]}}.")
}

#' Extract latent states from a SEM fit
#'
#' Returns posterior summaries for the estimated latent states at each
#' time point.
#'
#' @param object A `dcvar_sem_fit` object.
#' @param probs Numeric vector of quantile probabilities.
#' @param ... Additional arguments (unused).
#'
#' @return A data frame with columns `time`, `variable`, `mean`, `sd`,
#'   and quantile columns.
#' @export
latent_states <- function(object, ...) {
  UseMethod("latent_states")
}

#' @rdname latent_states
#' @export
latent_states.default <- function(object, ...) {
  cli_abort("{.fun latent_states} is not defined for objects of class {.cls {class(object)[[1]]}}.")
}

#' Internal: shared draw extractor for fit objects
#' @noRd
.draws_from_fit_object <- function(object, variable = NULL, format = "draws_array",
                                   call = caller_env()) {
  format <- arg_match(format, values = c("draws_array", "draws_matrix", "draws_df"), error_call = call)
  .fit_draws(object$fit, variables = variable, format = format, backend = object$backend, call = call)
}

#' Extract posterior draws
#'
#' Extract posterior draws from a fitted model.
#'
#' @param object A fitted model object.
#' @param variable Character vector of parameter names. `NULL` returns all.
#' @param format Draw format: `"draws_array"`, `"draws_matrix"`, or
#'   `"draws_df"` (default: `"draws_array"`).
#' @param ... Additional arguments (unused).
#'
#' @return A posterior draws object.
#' @export
draws <- function(object, ...) {
  UseMethod("draws")
}

#' @rdname draws
#' @export
draws.default <- function(object, ...) {
  cli_abort("{.fun draws} is not defined for objects of class {.cls {class(object)[[1]]}}.")
}

#' @rdname draws
#' @export
draws.dcvar_model_fit <- function(object, variable = NULL, format = "draws_array", ...) {
  .draws_from_fit_object(object, variable = variable, format = format)
}

#' Internal helper: recover observed time values from Stan data
#' @noRd
.observed_time_values <- function(stan_data, drop_first = FALSE) {
  time_values <- attr(stan_data, "time_values")
  if (is.null(time_values)) {
    time_values <- seq_len(stan_data$n_time)
  }

  if (drop_first) {
    time_values[-1]
  } else {
    time_values
  }
}

#' Internal helper: summarise time-varying rho draws into a data frame
#' @noRd
.summarise_rho_draws <- function(rho_draws, probs, time_values = NULL) {
  .validate_probs(probs)

  n_time_eff <- ncol(rho_draws)
  if (is.null(time_values)) {
    time_values <- 2:(n_time_eff + 1)
  }
  if (length(time_values) != n_time_eff) {
    cli_abort("Time axis length does not match rho draw length.")
  }

  rho_summary <- data.frame(
    time = time_values,
    mean = colMeans(rho_draws),
    sd = apply(rho_draws, 2, sd)
  )

  quantiles <- apply(rho_draws, 2, quantile, probs = probs)
  if (is.null(dim(quantiles))) {
    quantiles <- matrix(quantiles, nrow = 1)
  }
  for (i in seq_along(probs)) {
    rho_summary[[paste0("q", probs[i] * 100)]] <- quantiles[i, ]
  }

  rho_summary
}

#' Internal: targeted summary table for var_params() methods
#' @noRd
.summarise_var_param_fit <- function(object, variables, required_patterns, context) {
  .fit_summary(
    object$fit,
    variables = unique(variables),
    backend = object$backend,
    required = required_patterns,
    required_type = "pattern",
    context = context,
    output_type = "parameter group",
    mean, sd,
    ~posterior::quantile2(.x, probs = c(0.025, 0.975))
  )
}

#' Internal: slice rows of a var_params summary into a tidy data frame
#' @noRd
.subset_param_summary <- function(summ, rows) {
  data.frame(
    variable = summ$variable[rows],
    mean = summ$mean[rows],
    sd = summ$sd[rows],
    q2.5 = summ$q2.5[rows],
    q97.5 = summ$q97.5[rows]
  )
}

#' @noRd
.extract_param_pattern <- function(summ, pattern) {
  .subset_param_summary(summ, grep(pattern, summ$variable))
}

#' @noRd
.extract_param_exact <- function(summ, vars) {
  rows <- match(vars, summ$variable)
  .subset_param_summary(summ, rows[!is.na(rows)])
}
