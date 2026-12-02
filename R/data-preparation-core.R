# ============================================================================
# Data Preparation Core: Validation, Standardization, and Stan Data Helpers
# ============================================================================

#' Internal: coerce time-like vectors to a numeric ordering scale
#' @noRd
.time_to_numeric <- function(x) {
  if (inherits(x, "POSIXt") || inherits(x, "Date") || inherits(x, "difftime")) {
    return(as.numeric(x))
  }
  if (is.numeric(x)) {
    return(as.numeric(x))
  }

  xtfrm(x)
}

#' Internal: validate that a variable vector has no duplicates
#' @noRd
.prep_validate_unique_vars <- function(vars, context = "vars", call = caller_env()) {
  if (anyDuplicated(vars)) {
    cli_abort("{.arg {context}} must contain distinct variable names.", call = call)
  }
}

#' Internal: validate ordered time values for VAR-style models
#' @noRd
.validate_time_values <- function(time_values, allow_gaps = FALSE,
                                  context = "data", call = caller_env()) {
  if (is.character(time_values) || (is.factor(time_values) && !is.ordered(time_values))) {
    cli_abort(c(
      "{.arg time_var} in {context} is a {.cls {class(time_values)[1]}} column.",
      "!" = "Character and unordered-factor time indexes sort lexicographically (e.g. \"T10\" before \"T2\"), which can silently scramble the time ordering.",
      "i" = "Use a numeric, Date, POSIXct, difftime, or ordered-factor time column."
    ), call = call)
  }
  if (anyNA(time_values)) {
    cli_abort("{.arg time_var} contains missing values in {context}.", call = call)
  }
  if (length(time_values) < 2L) {
    return(invisible(time_values))
  }
  if (anyDuplicated(time_values)) {
    cli_abort(c(
      "Duplicate {.arg time_var} values found in {context}.",
      "i" = "VAR-style models require a unique observation time for each row."
    ), call = call)
  }

  steps <- diff(.time_to_numeric(time_values))
  if (any(!is.finite(steps)) || any(steps <= 0)) {
    cli_abort(c(
      "{.arg time_var} in {context} could not be ordered into a strictly increasing sequence.",
      "i" = "Use a numeric, Date, POSIXct, or otherwise orderable time index."
    ), call = call)
  }

  regular_steps <- isTRUE(all.equal(
    steps,
    rep(steps[[1L]], length(steps)),
    tolerance = sqrt(.Machine$double.eps)
  ))
  if (!regular_steps) {
    if (!allow_gaps) {
      cli_abort(c(
        "{.arg time_var} in {context} is not evenly spaced.",
        "!" = "The VAR(1) model assumes consecutive, equally spaced observations.",
        "i" = "Reindex the series to consecutive time steps or set {.arg allow_gaps = TRUE} to proceed with a warning."
      ), call = call)
    }
    cli_warn(c(
      "{.arg time_var} in {context} is not evenly spaced.",
      "!" = "The VAR(1) model still treats adjacent rows as consecutive observations.",
      "i" = "Interpret lagged quantities with caution."
    ))
  }

  invisible(time_values)
}

#' Internal: shared data preparation logic for single-series copula VAR models
#' @noRd
.prepare_var_data <- function(data, vars, time_var = "time",
                              standardize = TRUE, allow_gaps = FALSE,
                              call = caller_env()) {
  if (!is.data.frame(data)) {
    cli_abort("{.arg data} must be a data frame.", call = call)
  }
  data <- as.data.frame(data)
  if (nrow(data) == 0L) {
    cli_abort("{.arg data} must not be empty.", call = call)
  }
  if (length(vars) != 2L) {
    cli_abort("Exactly 2 variables required (bivariate model). Got {.val {length(vars)}}.", call = call)
  }
  .prep_validate_unique_vars(vars, call = call)
  .validate_scalar_logical(standardize, "standardize", call = call)
  .validate_scalar_logical(allow_gaps, "allow_gaps", call = call)
  missing_vars <- setdiff(c(vars, time_var), names(data))
  if (length(missing_vars) > 0L) {
    cli_abort("Column{?s} not found in data: {.val {missing_vars}}", call = call)
  }
  for (v in vars) {
    if (!is.numeric(data[[v]])) {
      cli_abort("Column {.val {v}} must be numeric, got {.cls {class(data[[v]])[1]}}.", call = call)
    }
  }

  data <- data[order(data[[time_var]]), , drop = FALSE]
  time_values <- data[[time_var]]
  .validate_time_values(time_values, allow_gaps = allow_gaps, call = call)

  Y <- as.matrix(data[, vars])
  if (any(is.nan(Y) | is.infinite(Y))) {
    cli_abort("{.arg data} contains NaN or Inf values. Remove or impute them first.", call = call)
  }

  cc <- complete.cases(Y)
  if (sum(!cc) > 0L) {
    if (!any(cc)) {
      cli_abort("{.arg data} contains no complete rows for the selected variables.", call = call)
    }
    n_missing <- sum(!cc)
    missing_idx <- which(!cc)
    keep_range <- range(which(cc))
    interior <- missing_idx[missing_idx > keep_range[1L] & missing_idx < keep_range[2L]]

    if (length(interior) > 0L) {
      n_interior <- length(interior)
      if (!allow_gaps) {
        cli_abort(c(
          "Found {n_interior} interior missing value{?s} that would break time series adjacency.",
          "!" = "The VAR(1) model assumes consecutive observations.",
          "i" = "Consider imputation or explicit missing-data handling.",
          "i" = "Set {.arg allow_gaps = TRUE} to remove these rows with a warning instead."
        ), call = call)
      }
      cli_warn(c(
        "Removing {n_missing} row{?s} with missing values.",
        "!" = "This breaks time series adjacency: the VAR(1) model assumes consecutive observations.",
        "i" = "Consider imputation or explicit missing-data handling for real data."
      ))
    } else {
      cli_warn("Removing {n_missing} row{?s} with missing values (edges only).")
    }
    Y <- Y[cc, , drop = FALSE]
    data <- data[cc, , drop = FALSE]
    time_values <- time_values[cc]
  }

  if (nrow(Y) < 3L) {
    cli_abort("At least 3 observations required for a VAR(1) model, got {.val {nrow(Y)}}.", call = call)
  }

  Y_means <- NULL
  Y_sds <- NULL
  if (standardize) {
    Y_means <- colMeans(Y)
    Y_sds <- stats::setNames(vapply(seq_len(ncol(Y)), \(j) sd(Y[, j]), numeric(1)), colnames(Y))
    if (any(Y_sds < 1e-10)) {
      cli_abort("Cannot standardize: one or more variables have zero (or near-zero) variance.", call = call)
    }
    Y <- scale(Y)
  }

  list(
    Y = Y,
    T_obs = nrow(Y),
    D = ncol(Y),
    standardized = standardize,
    time_values = time_values,
    Y_means = Y_means,
    Y_sds = Y_sds,
    vars = vars,
    data = data
  )
}

#' Internal: attach standard single-series attributes to a Stan data list
#' @noRd
.attach_var_data_attrs <- function(stan_data, prep, margins = NULL,
                                   skew_direction = NULL) {
  attr(stan_data, "vars") <- prep$vars
  attr(stan_data, "standardized") <- prep$standardized
  if (!is.null(margins)) {
    attr(stan_data, "margins") <- margins
  }
  attr(stan_data, "time_values") <- prep$time_values
  if (!is.null(skew_direction)) {
    attr(stan_data, "skew_direction") <- skew_direction
  }
  if (prep$standardized) {
    attr(stan_data, "Y_means") <- prep$Y_means
    attr(stan_data, "Y_sds") <- prep$Y_sds
  }
  stan_data
}

#' Internal: append time-varying Phi/sigma data fields and attributes
#' @noRd
.add_tv_stan_data <- function(stan_data, margins, D, phi_mask, tv_sigma,
                              prior_tau_phi_rate, prior_tau_sigma_rate,
                              tv_sigma_k, prior_sigma_eps_rate = NULL,
                              prior_sigma_omega_rate = NULL) {
  any_phi <- sum(phi_mask) > 0L
  if (!any_phi && !tv_sigma) {
    return(stan_data)
  }

  margins_vec <- rep(margins, length.out = D)
  stan_data$family <- unname(as.integer(.family_codes[margins_vec]))
  if (!is.null(prior_sigma_eps_rate)) {
    stan_data$sigma_eps_prior <- stan_data$sigma_eps_prior %||% prior_sigma_eps_rate
  }
  stan_data$skew_direction <- stan_data$skew_direction %||% rep(1, D)
  stan_data$tv_phi <- as.integer(any_phi)
  stan_data$phi_tv_mask <- unname(phi_mask)
  stan_data$tv_sigma <- as.integer(tv_sigma)
  if (!is.null(prior_sigma_omega_rate)) {
    stan_data$sigma_omega_prior <- prior_sigma_omega_rate
  }
  stan_data$tau_phi_prior <- prior_tau_phi_rate
  stan_data$tau_sigma_prior <- prior_tau_sigma_rate
  stan_data$barrier_k <- tv_sigma_k

  attr(stan_data, "tv_phi") <- any_phi
  attr(stan_data, "phi_tv_mask") <- phi_mask
  attr(stan_data, "tv_sigma") <- tv_sigma
  stan_data
}

#' Internal: add margin-specific entries to a Stan data list
#' @noRd
.add_margin_stan_data <- function(stan_data, margins, D, skew_direction,
                                  prior_sigma_eps_rate, call = caller_env()) {
  if (length(margins) > 1L && length(margins) != D) {
    cli_abort("{.arg margins} must have length 1 or {.val {D}}, got {.val {length(margins)}}.", call = call)
  }

  margins_all <- if (length(margins) == 1L) rep(margins, D) else margins
  if (!any(margins_all == "normal") && !isTRUE(all.equal(prior_sigma_eps_rate, 1))) {
    cli_warn(c(
      "{.arg prior_sigma_eps_rate} is ignored: no dimension uses a {.val normal} margin.",
      "i" = "The {.val {unique(margins_all)}} margin scale priors are fixed in the Stan models."
    ))
  }

  if (.is_mixed_margins(margins)) {
    margins_vec <- if (length(margins) == 1L) rep(margins, D) else margins
    stan_data$family <- unname(as.integer(.family_codes[margins_vec]))
    stan_data$sigma_eps_prior <- prior_sigma_eps_rate
    if (any(margins_vec %in% c("exponential", "gamma")) && is.null(skew_direction)) {
      cli_abort(c(
        "Mixed margins {.val {margins_vec}} require {.arg skew_direction}.",
        "i" = "{.arg skew_direction} must be a length-{.val {D}} vector with values 1 or -1."
      ), call = call)
    }
    stan_data$skew_direction <- if (is.null(skew_direction)) {
      rep(1, D)
    } else {
      as.numeric(skew_direction)
    }
  } else {
    m <- margins[[1L]]
    if (m == "normal") {
      stan_data$sigma_eps_prior <- prior_sigma_eps_rate
    }
    if (m %in% c("exponential", "gamma")) {
      if (is.null(skew_direction)) {
        cli_abort(c(
          "Margin {.val {m}} requires {.arg skew_direction}.",
          "i" = "{.arg skew_direction} must be a numeric vector of length {.val {D}} with values 1 or -1."
        ), call = call)
      }
      stan_data$skew_direction <- as.numeric(skew_direction)
    }
  }

  stan_data
}

#' Internal: augment a prepared Stan data list into the dcvar_dynamic.stan block
#' @noRd
.as_dynamic_stan_data <- function(stan_data, margins = NULL, skew_direction = NULL) {
  D <- stan_data$D
  n_time <- stan_data$n_time

  if (is.null(stan_data$family)) {
    if (is.null(margins)) {
      stan_data$family <- rep(1L, D)
    } else {
      margins_vec <- rep(margins, length.out = D)
      stan_data$family <- unname(as.integer(.family_codes[margins_vec]))
    }
  }
  if (is.null(stan_data$skew_direction)) {
    stan_data$skew_direction <- if (is.null(skew_direction)) {
      rep(1, D)
    } else {
      as.numeric(skew_direction)
    }
  }
  stan_data$tv_phi <- stan_data$tv_phi %||% 0L
  stan_data$phi_tv_mask <- stan_data$phi_tv_mask %||% rep(0L, 4L)
  stan_data$tv_sigma <- stan_data$tv_sigma %||% 0L
  stan_data$tau_phi_prior <- stan_data$tau_phi_prior %||% 0.025
  stan_data$tau_sigma_prior <- stan_data$tau_sigma_prior %||% 0.05
  stan_data$barrier_k <- stan_data$barrier_k %||% 8
  stan_data$sigma_eps_prior <- stan_data$sigma_eps_prior %||% 1

  stan_data$P <- stan_data$P %||% 0L
  if (is.null(stan_data$X)) {
    stan_data$X <- matrix(0, nrow = n_time, ncol = 0L)
  }
  stan_data$sigma_beta_prior <- stan_data$sigma_beta_prior %||% 1
  stan_data$zero_init_eta <- stan_data$zero_init_eta %||% 0L
  stan_data$copula_normal_fastpath <- stan_data$copula_normal_fastpath %||% 0L

  stan_data
}

#' Internal: augment prepared constant-copula data for unified constant engines
#' @noRd
.as_constant_stan_data <- function(stan_data, margins, skew_direction = NULL,
                                   copula = "gaussian") {
  D <- stan_data$D
  margins_vec <- rep(margins, length.out = D)
  stan_data$family <- stan_data$family %||% unname(as.integer(.family_codes[margins_vec]))
  stan_data$skew_direction <- stan_data$skew_direction %||%
    (if (is.null(skew_direction)) rep(1, D) else as.numeric(skew_direction))
  stan_data$sigma_eps_prior <- stan_data$sigma_eps_prior %||% 1
  if (identical(copula, "clayton")) {
    stan_data$half_normal_sigma_prior <- as.integer(!.is_mixed_margins(margins))
  } else {
    stan_data$copula_normal_fastpath <- as.integer(all(margins_vec == "normal"))
  }
  stan_data
}

#' Internal: augment prepared HMM data for the unified non-switching HMM engine
#' @noRd
.as_hmm_mixed_stan_data <- function(stan_data, margins, skew_direction = NULL) {
  D <- stan_data$D
  margins_vec <- rep(margins, length.out = D)
  stan_data$family <- stan_data$family %||% unname(as.integer(.family_codes[margins_vec]))
  stan_data$skew_direction <- stan_data$skew_direction %||%
    (if (is.null(skew_direction)) rep(1, D) else as.numeric(skew_direction))
  stan_data$sigma_eps_prior <- stan_data$sigma_eps_prior %||% 1
  stan_data$copula_normal_fastpath <- as.integer(all(margins_vec == "normal"))
  stan_data
}

#' Internal: build the K x D skew-direction matrix for the switching HMM
#' @noRd
.hmm_skew_matrix <- function(skew_direction, margins_char, K, D = 2L,
                             call = caller_env()) {
  needs <- matrix(margins_char %in% c("exponential", "gamma"), nrow = K, ncol = D)
  skew <- matrix(1L, nrow = K, ncol = D)
  if (!any(needs)) {
    return(skew)
  }

  is_valid_skew_vec <- function(s) {
    is.numeric(s) && !is.logical(s) && length(s) == D && !anyNA(s) && all(s %in% c(-1, 1))
  }

  if (is.list(skew_direction)) {
    if (length(skew_direction) != K) {
      cli_abort("Per-state {.arg skew_direction} must be a length-{K} list aligned with {.arg margins}.", call = call)
    }
    skew_in <- do.call(rbind, lapply(seq_len(K), function(k) {
      s <- skew_direction[[k]]
      if (!is_valid_skew_vec(s)) {
        cli_abort("Each per-state {.arg skew_direction} element must be a length-{D} vector of +1/-1.", call = call)
      }
      as.integer(s)
    }))
  } else if (is.null(skew_direction)) {
    skew_in <- NULL
  } else {
    if (!is_valid_skew_vec(skew_direction)) {
      cli_abort("{.arg skew_direction} must be a length-{D} vector of +1/-1 (or a length-{K} list for per-state margins).", call = call)
    }
    skew_in <- matrix(as.integer(skew_direction), nrow = K, ncol = D, byrow = TRUE)
  }

  for (k in seq_len(K)) {
    for (d in seq_len(D)) {
      if (needs[k, d]) {
        if (is.null(skew_in)) {
          cli_abort(c(
            "State {k} margin {.val {margins_char[k, d]}} requires {.arg skew_direction}.",
            "i" = "Supply a length-{D} +1/-1 vector (or a length-{K} list for per-state margins)."
          ), call = call)
        }
        skew[k, d] <- skew_in[k, d]
      }
    }
  }
  skew
}

#' Internal: resolve the HMM margin configuration (global or per-state)
#' @noRd
.hmm_margin_config <- function(margins, skew_direction, K, D = 2L,
                               call = caller_env()) {
  input_is_list <- is.list(margins) && !is.data.frame(margins)
  per_state <- input_is_list

  if (input_is_list) {
    if (length(margins) != K) {
      cli_abort(c(
        "Per-state {.arg margins} must be a length-{K} list (one family spec per state).",
        "i" = "Got a list of length {length(margins)}."
      ), call = call)
    }
    rows <- lapply(seq_len(K), function(k) {
      m <- margins[[k]]
      .validate_margin_families(m, call = call)
      if (length(m) == 1L) rep(m, D) else m
    })
    margins_char <- do.call(rbind, rows)
    margins_global <- NULL
  } else {
    margins_global <- .normalize_margins_spec(margins)
    .validate_margin_families(margins_global, call = call)
    row <- if (length(margins_global) == 1L) rep(margins_global, D) else margins_global
    margins_char <- matrix(row, nrow = K, ncol = D, byrow = TRUE)
  }

  skew <- .hmm_skew_matrix(skew_direction, margins_char, K, D, call = call)

  margins_differ <- input_is_list && nrow(unique(margins_char)) > 1L
  skew_differ <- input_is_list &&
    any(margins_char %in% c("exponential", "gamma")) &&
    nrow(unique(skew)) > 1L

  if (input_is_list && !margins_differ && !skew_differ) {
    per_state <- FALSE
    margins_global <- .normalize_margins_spec(margins_char[1L, ])
  }

  family <- matrix(as.integer(.family_codes[as.vector(margins_char)]), nrow = K, ncol = D)
  per_state_differ <- margins_differ || skew_differ
  skew_global <- if (!per_state && any(margins_char[1L, ] %in% c("exponential", "gamma"))) {
    as.integer(skew[1L, ])
  } else {
    NULL
  }

  list(
    per_state = per_state,
    margins_global = margins_global,
    margins_char = margins_char,
    family = family,
    skew = skew,
    skew_global = skew_global,
    per_state_differ = per_state_differ
  )
}

#' Internal: augment prepared HMM data into the hmm_switching.stan block
#' @noRd
.as_hmm_switching_stan_data <- function(stan_data, switch_spec, family_mat, skew_mat,
                                        prior_phi_dev_sd) {
  stan_data$family <- family_mat
  stan_data$skew_direction <- skew_mat
  stan_data$switch_mu <- as.integer(switch_spec$mu)
  stan_data$switch_phi <- as.integer(any(switch_spec$phi_mask > 0L))
  stan_data$phi_switch_mask <- unname(as.integer(switch_spec$phi_mask))
  stan_data$switch_margins <- as.integer(switch_spec$margins)
  stan_data$sigma_eps_prior <- stan_data$sigma_eps_prior %||% 1
  stan_data$prior_phi_dev_sd <- prior_phi_dev_sd
  stan_data
}
