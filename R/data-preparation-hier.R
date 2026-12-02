# ============================================================================
# Hierarchical and Latent Data Preparation Functions (Multilevel and SEM)
# ============================================================================

#' Internal: derive and validate the common multilevel time grid
#' @noRd
.validate_panel_time_grid <- function(unit_rows, time_col, ids, call = caller_env()) {
  time_grid <- NULL

  for (i in seq_along(ids)) {
    unit_times <- time_col[unit_rows[[i]]]
    .validate_time_values(
      unit_times,
      allow_gaps = FALSE,
      context = paste0("unit ", ids[[i]]),
      call = call
    )

    if (is.null(time_grid)) {
      time_grid <- unit_times
    } else if (!isTRUE(all.equal(time_grid, unit_times, check.attributes = TRUE))) {
      cli_abort(c(
        "All units must share the same {.arg time_var} grid.",
        "!" = "The multilevel model assumes aligned measurement occasions across units."
      ), call = call)
    }
  }

  time_grid
}

#' Internal: add the per-dimension family array for multilevel/SEM mixed models
#' @noRd
.add_mixed_family_data <- function(stan_data, margins, D, skew_direction,
                                   call = caller_env()) {
  margins_vec <- if (length(margins) == 1L) rep(margins, D) else margins
  stan_data$family <- unname(as.integer(.family_codes[margins_vec]))
  if (any(margins_vec %in% c("exponential", "gamma")) && is.null(skew_direction)) {
    cli_abort(c(
      "Mixed margins {.val {margins_vec}} require {.arg skew_direction}.",
      "i" = "{.arg skew_direction} must be a length-{.val {D}} vector with values 1 or -1."
    ), call = call)
  }
  stan_data$skew_direction <- if (is.null(skew_direction)) rep(1, D) else as.numeric(skew_direction)
  stan_data
}

#' Internal: augment prepared multilevel / SEM data for unified mixed engines
#' @noRd
.as_hier_mixed_stan_data <- function(stan_data, model_type, margins,
                                     skew_direction = NULL) {
  D <- 2L
  margins_vec <- rep(margins, length.out = D)
  stan_data$family <- stan_data$family %||% unname(as.integer(.family_codes[margins_vec]))
  stan_data$skew_direction <- stan_data$skew_direction %||%
    (if (is.null(skew_direction)) rep(1, D) else as.numeric(skew_direction))
  stan_data$normal_uses_sigma <- as.integer(
    !.uses_sem_multilevel_mixed_engine(model_type, margins) &&
      identical(margins[[1L]], "normal")
  )
  stan_data
}

#' Prepare data for the multilevel copula VAR model
#'
#' @param data A data frame in long (panel) format.
#' @param vars Character vector of two variable names.
#' @param id_var Name of the unit/person ID column.
#' @param time_var Name of the time column.
#' @param center Logical scalar; person-mean center (default: `TRUE`).
#' @param prior_phi_bar_sd Prior SD for phi_bar.
#' @param prior_tau_phi_scale Prior scale for tau_phi.
#' @param prior_sigma_sd Prior SD for sigma.
#' @param prior_rho_sd Prior SD for rho.
#' @param tv_phi Selects which population VAR(1) coefficients carry a shared
#'   time-varying drift. See [dcvar()] for accepted selectors.
#' @param tv_sigma Logical; if `TRUE`, residual scales evolve over time.
#' @param prior_tau_phi_rate Prior mean for time-drift Phi random-walk SDs.
#' @param prior_tau_sigma_rate Prior mean for log-scale random-walk SDs.
#' @param tv_sigma_k Soft-barrier sharpness for time-varying exponential/gamma
#'   scales.
#' @param margins Marginal distribution specification. A single string applies
#'   the same family to both variables. Normal and exponential use specialized
#'   Stan data contracts; skew-normal, gamma, and length-2 per-variable specs use
#'   the generic `multilevel_mixed` Stan model with per-dimension family codes.
#' @param skew_direction Length-2 integer vector of +1/-1. Required whenever any
#'   dimension uses an `"exponential"` or `"gamma"` margin.
#'
#' @return A named list suitable as Stan data input.
#' @export
prepare_multilevel_data <- function(data, vars, id_var = "id",
                                    time_var = "time", center = TRUE,
                                    prior_phi_bar_sd = 0.5,
                                    prior_tau_phi_scale = 0.2,
                                    prior_sigma_sd = 1,
                                    prior_rho_sd = 0.5,
                                    tv_phi = FALSE,
                                    tv_sigma = FALSE,
                                    prior_tau_phi_rate = 0.025,
                                    prior_tau_sigma_rate = 0.05,
                                    tv_sigma_k = 8,
                                    margins = "normal",
                                    skew_direction = NULL) {
  if (!is.data.frame(data)) cli_abort("{.arg data} must be a data frame.")
  data <- as.data.frame(data)
  if (nrow(data) == 0L) cli_abort("{.arg data} must not be empty.")
  .validate_scalar_logical(center, "center")
  margins <- .normalize_margins_spec(margins)
  .validate_margins(margins, skew_direction)
  if (length(vars) != 2L) {
    cli_abort("Exactly 2 variables required for multilevel models. Got {.val {length(vars)}}.")
  }
  .prep_validate_unique_vars(vars)
  .validate_positive_scalar(prior_phi_bar_sd, "prior_phi_bar_sd")
  .validate_positive_scalar(prior_tau_phi_scale, "prior_tau_phi_scale")
  .validate_positive_scalar(prior_sigma_sd, "prior_sigma_sd")
  .validate_positive_scalar(prior_rho_sd, "prior_rho_sd")
  phi_mask <- .resolve_phi_tv_mask(tv_phi)
  .validate_scalar_logical(tv_sigma, "tv_sigma")
  .validate_positive_scalar(prior_tau_phi_rate, "prior_tau_phi_rate")
  .validate_positive_scalar(prior_tau_sigma_rate, "prior_tau_sigma_rate")
  .validate_positive_scalar(tv_sigma_k, "tv_sigma_k")
  missing_cols <- setdiff(c(vars, id_var, time_var), names(data))
  if (length(missing_cols) > 0L) {
    cli_abort("Column{?s} not found: {.val {missing_cols}}")
  }
  for (v in vars) {
    if (!is.numeric(data[[v]])) {
      cli_abort("Column {.val {v}} must be numeric, got {.cls {class(data[[v]])[1]}}.")
    }
  }

  id_values <- data[[id_var]]
  if (anyNA(id_values)) {
    cli_abort(c(
      "{.arg id_var} contains missing values.",
      "i" = "Remove or impute missing unit IDs before fitting the multilevel model."
    ))
  }
  if (is.factor(id_values)) {
    id_values <- droplevels(id_values)
    data[[id_var]] <- id_values
  }

  ids <- unique(id_values)
  N <- length(ids)

  data <- data[order(data[[id_var]], data[[time_var]]), , drop = FALSE]
  unit_rows <- unname(split(seq_len(nrow(data)), factor(data[[id_var]], levels = ids)))
  unit_lengths <- lengths(unit_rows)
  if (length(unique(unit_lengths)) != 1L) {
    cli_abort("Unbalanced panels not yet supported. All units must have the same number of observations.")
  }
  T_obs <- as.integer(unit_lengths[[1L]])
  if (T_obs < 3L) {
    cli_abort("At least 3 observations per unit required for a VAR(1) model, got {.val {T_obs}}.")
  }
  time_grid <- .validate_panel_time_grid(unit_rows, data[[time_var]], ids)

  Y_all <- as.matrix(data[, vars])
  person_means <- matrix(NA_real_, N, 2L)
  y_list <- vector("list", N)

  for (i in seq_len(N)) {
    y_i <- Y_all[unit_rows[[i]], , drop = FALSE]

    if (any(is.nan(y_i) | is.infinite(y_i))) {
      cli_abort(c(
        "Unit {.val {ids[i]}} contains NaN or Inf values.",
        "i" = "Multilevel models require complete cases. Remove or impute non-finite values first."
      ))
    }
    if (anyNA(y_i)) {
      cli_abort(c(
        "Unit {.val {ids[i]}} contains missing values (NA).",
        "i" = "Multilevel models require complete cases. Consider imputation before fitting."
      ))
    }

    if (center) {
      person_means[i, ] <- colMeans(y_i)
      y_i <- sweep(y_i, 2L, person_means[i, ])
    }
    dimnames(y_i) <- NULL
    y_list[[i]] <- y_i
  }

  stan_data <- list(
    N = N,
    n_time = T_obs,
    y = y_list,
    prior_phi_bar_sd = prior_phi_bar_sd,
    prior_tau_phi_scale = prior_tau_phi_scale,
    prior_sigma_sd = prior_sigma_sd,
    prior_rho_sd = prior_rho_sd
  )
  if (.uses_sem_multilevel_mixed_engine("multilevel", margins)) {
    stan_data <- .add_mixed_family_data(
      stan_data,
      .sem_multilevel_engine_margins("multilevel", margins, 2L),
      2L,
      skew_direction
    )
  } else if (identical(margins, "exponential")) {
    stan_data$skew_direction <- as.numeric(skew_direction)
  }

  stan_data <- .add_tv_stan_data(
    stan_data,
    margins = margins,
    D = 2L,
    phi_mask = phi_mask,
    tv_sigma = tv_sigma,
    prior_tau_phi_rate = prior_tau_phi_rate,
    prior_tau_sigma_rate = prior_tau_sigma_rate,
    tv_sigma_k = tv_sigma_k
  )

  attr(stan_data, "vars") <- vars
  attr(stan_data, "person_means") <- person_means
  attr(stan_data, "ids") <- ids
  attr(stan_data, "time_values") <- time_grid
  attr(stan_data, "margins") <- margins
  if (!is.null(skew_direction)) {
    attr(stan_data, "skew_direction") <- as.numeric(skew_direction)
  }

  stan_data
}

#' Prepare data for the SEM copula VAR model
#'
#' Transforms a data frame of indicator variables into a list suitable for
#' the SEM copula Stan model. The measurement model parameters (lambda,
#' sigma_e) are fixed and passed through to Stan.
#'
#' @param data A data frame with time series of indicator variables.
#' @param indicators A list of two character vectors, each naming J indicator
#'   columns per latent variable.
#' @param J Number of indicators per latent variable.
#' @param lambda Numeric vector of length J with fixed factor loadings.
#' @param sigma_e Fixed measurement error SD (scalar).
#' @param margins Latent innovation margin specification. A single string
#'   applies the same family to both latent variables. Normal and exponential
#'   use specialized Stan data contracts; skew-normal, gamma, and length-2
#'   per-variable specs use the generic `sem_mixed` / `sem_naive_mixed` Stan
#'   model with per-dimension family codes.
#' @param skew_direction Integer vector of length 2 of +1/-1. Required whenever
#'   any dimension uses an `"exponential"` or `"gamma"` margin.
#' @param time_var Name of the time column (default: `"time"`).
#' @param prior_mu_sd Prior SD for intercepts.
#' @param prior_phi_sd Prior SD for VAR coefficients.
#' @param prior_sigma_sd Prior SD for the lognormal prior on the latent
#'   innovation scale parameter.
#' @param prior_rho_sd Prior SD for rho_raw.
#' @param tv_phi Selects which latent VAR(1) coefficients vary over time.
#'   See [dcvar()] for accepted selectors.
#' @param tv_sigma Logical; if `TRUE`, latent innovation scales evolve over time.
#' @param prior_sigma_omega_rate Prior mean for the Fisher-z rho random-walk SD
#'   used by TV SEM fits.
#' @param prior_tau_phi_rate Prior mean for Phi random-walk innovation SDs.
#' @param prior_tau_sigma_rate Prior mean for log-scale random-walk SDs.
#' @param tv_sigma_k Soft-barrier sharpness for time-varying exponential/gamma
#'   scales.
#' @param method Character string: `"indicator"` for the fixed measurement
#'   model or `"naive"` for row-mean factor scores.
#'
#' @return A named list suitable as Stan data input.
#' @export
prepare_sem_data <- function(data, indicators, J = NULL, lambda = NULL, sigma_e = NULL,
                             margins = "normal",
                             skew_direction = NULL,
                             time_var = "time",
                             prior_mu_sd = 0.25,
                             prior_phi_sd = 0.5,
                             prior_sigma_sd = 0.5,
                             prior_rho_sd = 0.75,
                             tv_phi = FALSE,
                             tv_sigma = FALSE,
                             prior_sigma_omega_rate = 0.1,
                             prior_tau_phi_rate = 0.025,
                             prior_tau_sigma_rate = 0.05,
                             tv_sigma_k = 8,
                             method = c("indicator", "naive")) {
  method <- arg_match(method)
  if (!is.data.frame(data)) {
    cli_abort("{.arg data} must be a data frame.")
  }
  data <- as.data.frame(data)
  margins <- .normalize_margins_spec(margins)
  .validate_margins(margins, skew_direction)
  if (!is.list(indicators) || length(indicators) != 2L) {
    cli_abort("{.arg indicators} must be a list of two character vectors.")
  }
  if (is.null(J) && identical(method, "naive")) {
    J <- length(indicators[[1L]])
  }
  J <- .validate_integer_scalar(J, "J", min_val = 1L)
  if (length(indicators[[1L]]) != J || length(indicators[[2L]]) != J) {
    cli_abort("Each element of {.arg indicators} must have {.val {J}} indicator names.")
  }
  if (identical(method, "indicator")) {
    .validate_numeric_vector(lambda, "lambda", len = J)
    .validate_positive_scalar(sigma_e, "sigma_e")
  }
  .validate_positive_scalar(prior_mu_sd, "prior_mu_sd")
  .validate_positive_scalar(prior_phi_sd, "prior_phi_sd")
  .validate_positive_scalar(prior_sigma_sd, "prior_sigma_sd")
  .validate_positive_scalar(prior_rho_sd, "prior_rho_sd")
  phi_mask <- .resolve_phi_tv_mask(tv_phi)
  any_phi <- sum(phi_mask) > 0L
  .validate_scalar_logical(tv_sigma, "tv_sigma")
  .validate_positive_scalar(prior_sigma_omega_rate, "prior_sigma_omega_rate")
  .validate_positive_scalar(prior_tau_phi_rate, "prior_tau_phi_rate")
  .validate_positive_scalar(prior_tau_sigma_rate, "prior_tau_sigma_rate")
  .validate_positive_scalar(tv_sigma_k, "tv_sigma_k")
  if (identical(method, "naive") && (any_phi || tv_sigma)) {
    cli_abort(c(
      "Time-varying SEM parameters are not implemented for {.code method = \"naive\"}.",
      "i" = "Use {.code method = \"indicator\"} with fixed measurement parameters, or fit a single-level {.fun dcvar} model to score data."
    ))
  }

  all_ind <- c(indicators[[1L]], indicators[[2L]])
  if (anyDuplicated(all_ind)) {
    cli_abort(c(
      "Indicator names must be unique across both latent variables.",
      "i" = "No indicator may appear in both measurement blocks."
    ))
  }
  missing_cols <- setdiff(c(all_ind, time_var), names(data))
  if (length(missing_cols) > 0L) {
    cli_abort("Column{?s} not found in data: {.val {missing_cols}}")
  }
  for (col in all_ind) {
    if (!is.numeric(data[[col]])) {
      cli_abort("Indicator column {.val {col}} must be numeric, got {.cls {class(data[[col]])[1]}}.")
    }
  }

  data <- data[order(data[[time_var]]), , drop = FALSE]
  time_values <- data[[time_var]]
  .validate_time_values(time_values, allow_gaps = FALSE, context = "SEM data")

  y_ind <- as.matrix(data[, all_ind])
  T_obs <- nrow(y_ind)
  if (any(is.nan(y_ind) | is.infinite(y_ind))) {
    cli_abort("{.arg data} contains NaN or Inf values in the indicator columns.")
  }
  if (anyNA(y_ind)) {
    cli_abort("{.arg data} contains missing values in the indicator columns.")
  }
  if (T_obs < 3L) {
    cli_abort("At least 3 observations required, got {.val {T_obs}}.")
  }

  if (identical(method, "naive")) {
    y <- cbind(
      rowMeans(data[, indicators[[1L]], drop = FALSE]),
      rowMeans(data[, indicators[[2L]], drop = FALSE])
    )
    colnames(y) <- NULL
    rownames(y) <- NULL
    stan_data <- list(
      n_time = T_obs,
      y = y,
      prior_mu_sd = prior_mu_sd,
      prior_phi_sd = prior_phi_sd,
      prior_sigma_sd = prior_sigma_sd,
      prior_rho_sd = prior_rho_sd
    )
  } else {
    stan_data <- list(
      n_time = T_obs,
      J = J,
      y = y_ind,
      lambda = lambda,
      sigma_e = sigma_e,
      prior_mu_sd = prior_mu_sd,
      prior_phi_sd = prior_phi_sd,
      prior_sigma_sd = prior_sigma_sd,
      prior_rho_sd = prior_rho_sd
    )
  }

  model_type <- if (identical(method, "naive")) "sem_naive" else "sem"
  if (.uses_sem_multilevel_mixed_engine(model_type, margins)) {
    stan_data <- .add_mixed_family_data(
      stan_data,
      .sem_multilevel_engine_margins(model_type, margins, 2L),
      2L,
      skew_direction
    )
  } else if (identical(margins, "exponential")) {
    stan_data$skew_direction <- as.numeric(skew_direction)
  }

  stan_data <- .add_tv_stan_data(
    stan_data,
    margins = margins,
    D = 2L,
    phi_mask = phi_mask,
    tv_sigma = tv_sigma,
    prior_tau_phi_rate = prior_tau_phi_rate,
    prior_tau_sigma_rate = prior_tau_sigma_rate,
    tv_sigma_k = tv_sigma_k,
    prior_sigma_omega_rate = prior_sigma_omega_rate
  )

  latent_names <- names(indicators)
  if (is.null(latent_names) || any(latent_names == "")) {
    latent_names <- c("latent1", "latent2")
  }

  attr(stan_data, "vars") <- latent_names
  attr(stan_data, "indicators") <- indicators
  attr(stan_data, "time_values") <- time_values
  attr(stan_data, "margins") <- margins
  attr(stan_data, "method") <- method
  attr(stan_data, "J") <- J
  if (!is.null(skew_direction)) {
    attr(stan_data, "skew_direction") <- as.numeric(skew_direction)
  }

  stan_data
}
