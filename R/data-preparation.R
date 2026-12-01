# ============================================================================
# Data Preparation Functions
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


#' Prepare data for the DC-VAR model
#'
#' Transforms a data frame into a list suitable for the DC-VAR Stan model.
#' Handles sorting, missing values, and optional standardization.
#'
#' @section Prior naming conventions:
#' Parameters ending in `_sd` specify normal prior standard deviations
#' (location parameters). Parameters ending in `_rate` specify exponential
#' prior means (scale parameters), where the exponential rate is
#' `1/prior_*_rate`. The constant and HMM models use `prior_z_rho_sd`
#' (normal prior on the Fisher-z scale), while the DC-VAR model uses
#' `prior_sigma_omega_rate` (exponential prior on the random-walk SD)
#' because the two quantities have fundamentally different roles.
#'
#' @param data A data frame with time series observations.
#' @param vars Character vector of two variable names to model.
#' @param time_var Name of the time column (default: `"time"`).
#' @param standardize Logical; whether to z-score variables (default: `TRUE`).
#' @param margins Marginal distribution specification. Either a single string
#'   applied to both variables, or a length-2 character vector giving a
#'   per-variable (mixed) margin (for example `c("normal", "exponential")`).
#'   Each entry is one of `"normal"` (default), `"exponential"`,
#'   `"skew_normal"`, or `"gamma"`. When the two entries differ the returned
#'   data carries an integer `family` array for the generic mixed-margins Stan
#'   model; identical entries are equivalent to the scalar form and reuse the
#'   specialised single-family model.
#' @param skew_direction Integer vector of length D indicating skew direction
#'   for asymmetric margins. Each element must be `1` (right-skewed) or `-1`
#'   (left-skewed). Required whenever any dimension uses an `"exponential"` or
#'   `"gamma"` margin.
#' @param prior_mu_sd Prior SD for intercepts: `mu ~ normal(0, prior_mu_sd)`.
#' @param prior_phi_sd Prior SD for VAR coefficients: `Phi ~ normal(0, prior_phi_sd)`.
#' @param prior_sigma_eps_rate Prior mean for innovation SDs:
#'   `sigma_eps ~ exponential(1/prior_sigma_eps_rate)`. Default `1` gives
#'   `exponential(1)` with prior mean 1.
#' @param prior_sigma_omega_rate Prior mean for rho process SD:
#'   `sigma_omega ~ exponential(1/prior_sigma_omega_rate)`. Default `0.1` gives
#'   `exponential(10)` with prior mean 0.1.
#' @param prior_rho_init_sd Prior SD for initial rho on Fisher-z scale.
#' @param tv_phi Selects which VAR(1) coefficients evolve as random walks
#'   around the constant baseline `Phi`. Either a logical (`TRUE` = all four,
#'   `FALSE` = none, the default) or a character selector: `"ar"` (the
#'   autoregressive effects phi11, phi22), `"cross"` (the cross-lagged effects
#'   phi12, phi21), or specific names from
#'   `c("phi11", "phi12", "phi21", "phi22")`.
#' @param tv_sigma Logical; if `TRUE`, the residual scales evolve as log-scale
#'   random walks around their constant baselines (default: `FALSE`). Applies
#'   to all margin families; exponential and gamma dimensions use a
#'   soft-barrier construction (see [dcvar()]).
#' @param prior_tau_phi_rate Prior mean for the four Phi random-walk
#'   innovation SDs: `tau_phi ~ exponential(1/prior_tau_phi_rate)`. Only used
#'   when `tv_phi = TRUE`. The default `0.025` allows a total drift SD of
#'   about 0.3 over 150 time points while shrinking toward constant
#'   coefficients.
#' @param prior_tau_sigma_rate Prior mean for the per-dimension log-scale
#'   random-walk innovation SDs:
#'   `tau_sigma ~ exponential(1/prior_tau_sigma_rate)`. Only used when
#'   `tv_sigma = TRUE`. The default `0.05` allows scale factors of roughly
#'   0.5--2 over 150 time points.
#' @param tv_sigma_k Soft-barrier sharpness for time-varying exponential/gamma
#'   scales (default `8`); see [dcvar()].
#' @param allow_gaps Logical; if `FALSE` (default), interior missing values
#'   cause an error. If `TRUE`, they produce a warning and are removed.
#'
#' @return A named list suitable as Stan data input.
#' @export
prepare_dcvar_data <- function(data, vars, time_var = "time",
                               standardize = TRUE,
                               margins = "normal",
                               skew_direction = NULL,
                               prior_mu_sd = 2,
                               prior_phi_sd = 0.5,
                               prior_sigma_eps_rate = 1,
                               prior_sigma_omega_rate = 0.1,
                               prior_rho_init_sd = 1,
                               tv_phi = FALSE,
                               tv_sigma = FALSE,
                               prior_tau_phi_rate = 0.025,
                               prior_tau_sigma_rate = 0.05,
                               tv_sigma_k = 8,
                               allow_gaps = FALSE) {
  margins <- .normalize_margins_spec(margins)
  .validate_margins(margins, skew_direction)
  .validate_positive_scalar(prior_mu_sd, "prior_mu_sd")
  .validate_positive_scalar(prior_phi_sd, "prior_phi_sd")
  .validate_positive_scalar(prior_sigma_eps_rate, "prior_sigma_eps_rate")
  .validate_positive_scalar(prior_sigma_omega_rate, "prior_sigma_omega_rate")
  .validate_positive_scalar(prior_rho_init_sd, "prior_rho_init_sd")
  phi_mask <- .resolve_phi_tv_mask(tv_phi)
  .validate_scalar_logical(tv_sigma, "tv_sigma")
  .validate_positive_scalar(prior_tau_phi_rate, "prior_tau_phi_rate")
  .validate_positive_scalar(prior_tau_sigma_rate, "prior_tau_sigma_rate")
  .validate_positive_scalar(tv_sigma_k, "tv_sigma_k")
  prep <- .prepare_var_data(data, vars, time_var, standardize, allow_gaps)

  stan_data <- list(
    n_time = prep$T_obs,
    D = prep$D,
    Y = prep$Y,
    sigma_mu_prior = prior_mu_sd,
    sigma_phi_prior = prior_phi_sd,
    sigma_omega_prior = prior_sigma_omega_rate,
    rho_init_prior_sd = prior_rho_init_sd
  )

  stan_data <- .add_margin_stan_data(stan_data, margins, prep$D, skew_direction,
                                     prior_sigma_eps_rate)
  stan_data <- .add_tv_stan_data(
    stan_data,
    margins = margins,
    D = prep$D,
    phi_mask = phi_mask,
    tv_sigma = tv_sigma,
    prior_tau_phi_rate = prior_tau_phi_rate,
    prior_tau_sigma_rate = prior_tau_sigma_rate,
    tv_sigma_k = tv_sigma_k,
    prior_sigma_eps_rate = prior_sigma_eps_rate
  )

  .attach_var_data_attrs(stan_data, prep, margins = margins,
                         skew_direction = skew_direction)
}


#' Prepare data for the covariate DC-VAR model
#'
#' Transforms a data frame into a list suitable for the Gaussian covariate
#' DC-VAR Stan models. Outcome rows are sorted by `time_var`; rows with missing
#' outcomes are removed with the same adjacency rules used by [prepare_dcvar_data()],
#' and covariates are filtered in the same order so `X[t + 1, ]` aligns with the
#' outcome occasion of transition `Y[t, ] -> Y[t + 1, ]`.
#'
#' @inheritParams prepare_dcvar_data
#' @param covariates Character vector of covariate column names.
#' @param standardize_covariates Logical; whether to z-score covariates
#'   (default: `FALSE`). Binary phase indicators should usually be left on
#'   their original scale.
#' @param prior_beta_sd Prior SD for the covariate effects:
#'   `beta ~ normal(0, prior_beta_sd)`.
#' @param prior_rho_init_sd Prior SD for the dependence intercept `beta_0` on
#'   the Fisher-z scale (the covariate model has no separate initial-rho
#'   parameter; `beta_0` plays that role).
#' @param zero_init_eta Logical; if `TRUE` (default), fixes the first residual
#'   drift state at zero (`eta[1] = 0`). If `FALSE`, the first transition can
#'   receive an immediate residual random-walk shock.
#'
#' @return A named list suitable as Stan data input.
#' @export
prepare_dcvar_covariate_data <- function(data, vars, covariates,
                                         time_var = "time",
                                         standardize = TRUE,
                                         standardize_covariates = FALSE,
                                         allow_gaps = FALSE,
                                         prior_mu_sd = 2,
                                         prior_phi_sd = 0.5,
                                         prior_sigma_eps_rate = 1,
                                         prior_sigma_omega_rate = 0.1,
                                         prior_rho_init_sd = 1,
                                         prior_beta_sd = 1,
                                         zero_init_eta = TRUE) {
  if (!is.data.frame(data)) {
    cli_abort("{.arg data} must be a data frame.")
  }
  if (!is.character(covariates) || length(covariates) == 0L || anyNA(covariates)) {
    cli_abort("{.arg covariates} must be a non-empty character vector.")
  }
  .prep_validate_unique_vars(covariates, "covariates")
  .validate_scalar_logical(standardize_covariates, "standardize_covariates")
  .validate_scalar_logical(zero_init_eta, "zero_init_eta")
  .validate_positive_scalar(prior_mu_sd, "prior_mu_sd")
  .validate_positive_scalar(prior_phi_sd, "prior_phi_sd")
  .validate_positive_scalar(prior_sigma_eps_rate, "prior_sigma_eps_rate")
  .validate_positive_scalar(prior_sigma_omega_rate, "prior_sigma_omega_rate")
  .validate_positive_scalar(prior_rho_init_sd, "prior_rho_init_sd")
  .validate_positive_scalar(prior_beta_sd, "prior_beta_sd")

  missing_covariates <- setdiff(covariates, names(data))
  if (length(missing_covariates) > 0L) {
    cli_abort("Covariate column{?s} not found in data: {.val {missing_covariates}}")
  }

  prep <- .prepare_var_data(data, vars, time_var, standardize, allow_gaps)
  aligned_data <- prep$data

  X_df <- aligned_data[, covariates, drop = FALSE]
  for (v in covariates) {
    if (!is.numeric(X_df[[v]])) {
      cli_abort("Covariate {.val {v}} must be numeric, got {.cls {class(X_df[[v]])[1]}}.")
    }
  }

  X <- as.matrix(X_df)
  if (any(is.na(X) | is.nan(X) | is.infinite(X))) {
    cli_abort("{.arg covariates} must be complete finite numeric values after outcome filtering.")
  }

  X_means <- NULL
  X_sds <- NULL
  if (standardize_covariates) {
    X_means <- colMeans(X)
    X_sds <- stats::setNames(vapply(seq_len(ncol(X)), \(j) stats::sd(X[, j]), numeric(1)), colnames(X))
    if (any(X_sds < 1e-10)) {
      cli_abort("Cannot standardize covariates: one or more covariates have zero (or near-zero) variance.")
    }
    X <- scale(X)
  }

  stan_data <- list(
    n_time = prep$T_obs,
    D = prep$D,
    Y = prep$Y,
    sigma_mu_prior = prior_mu_sd,
    sigma_phi_prior = prior_phi_sd,
    sigma_eps_prior = prior_sigma_eps_rate,
    sigma_omega_prior = prior_sigma_omega_rate,
    rho_init_prior_sd = prior_rho_init_sd,
    P = ncol(X),
    X = X,
    sigma_beta_prior = prior_beta_sd,
    zero_init_eta = as.integer(zero_init_eta)
  )

  stan_data <- .attach_var_data_attrs(stan_data, prep)
  attr(stan_data, "covariates") <- covariates
  attr(stan_data, "standardized_covariates") <- standardize_covariates
  attr(stan_data, "zero_init_eta") <- zero_init_eta
  if (standardize_covariates) {
    attr(stan_data, "X_means") <- X_means
    attr(stan_data, "X_sds") <- X_sds
  }

  stan_data
}


#' Prepare data for the HMM copula model
#'
#' Transforms a data frame into a list suitable for the HMM copula Stan model.
#' Includes HMM-specific prior hyperparameters.
#'
#' @inheritParams prepare_dcvar_data
#' @param K Number of hidden states (default: 2).
#' @param prior_kappa Sticky Dirichlet self-transition concentration (default: 10).
#' @param prior_alpha_off Sticky Dirichlet off-diagonal concentration (default: 1).
#' @param prior_z_rho_sd Prior SD for state-specific z_rho values (default: 1.0).
#'
#' @return A named list suitable as Stan data input.
#' @export
prepare_hmm_data <- function(data, vars, K = 2, time_var = "time",
                             standardize = TRUE,
                             margins = "normal",
                             skew_direction = NULL,
                             prior_mu_sd = 2,
                             prior_phi_sd = 0.5,
                             prior_sigma_eps_rate = 1,
                             prior_kappa = 10,
                             prior_alpha_off = 1,
                             prior_z_rho_sd = 1.0,
                             allow_gaps = FALSE) {
  margins <- .normalize_margins_spec(margins)
  .validate_margins(margins, skew_direction)
  .validate_positive_scalar(prior_mu_sd, "prior_mu_sd")
  .validate_positive_scalar(prior_phi_sd, "prior_phi_sd")
  .validate_positive_scalar(prior_sigma_eps_rate, "prior_sigma_eps_rate")
  .validate_positive_scalar(prior_kappa, "prior_kappa")
  .validate_positive_scalar(prior_alpha_off, "prior_alpha_off")
  .validate_positive_scalar(prior_z_rho_sd, "prior_z_rho_sd")
  K <- .validate_integer_scalar(K, "K", min_val = 2L)
  prep <- .prepare_var_data(data, vars, time_var, standardize, allow_gaps)

  stan_data <- list(
    n_time = prep$T_obs,
    D = prep$D,
    Y = prep$Y,
    K = K,
    sigma_mu_prior = prior_mu_sd,
    sigma_phi_prior = prior_phi_sd,
    kappa = prior_kappa,
    alpha_off = prior_alpha_off,
    z_rho_prior_sd = prior_z_rho_sd
  )

  stan_data <- .add_margin_stan_data(stan_data, margins, prep$D, skew_direction,
                                     prior_sigma_eps_rate)

  .attach_var_data_attrs(stan_data, prep, margins = margins,
                         skew_direction = skew_direction)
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
#'   the same family to both variables. Normal and exponential use specialised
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
#'   use specialised Stan data contracts; skew-normal, gamma, and length-2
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


#' Prepare data for the constant copula model
#'
#' Transforms a data frame into a list suitable for the constant copula Stan model.
#'
#' @inheritParams prepare_dcvar_data
#' @param margins Marginal distribution specification. Either a single string
#'   applied to both variables, or a length-2 character vector giving a
#'   per-variable (mixed) margin (for example `c("normal", "exponential")`).
#'   Each entry is one of `"normal"` (default), `"exponential"`,
#'   `"skew_normal"`, or `"gamma"`. When the two entries differ the returned
#'   data carries an integer `family` array for the generic mixed-margins Stan
#'   model; identical entries are equivalent to the scalar form and reuse the
#'   specialised single-family model.
#' @param skew_direction Integer vector of length 2 of `1` (right-skewed) or
#'   `-1` (left-skewed). Required whenever any dimension uses an
#'   `"exponential"` or `"gamma"` margin; only those dimensions consult it.
#' @param prior_z_rho_sd Prior SD for rho on Fisher-z scale (default: 1.0).
#'
#' @return A named list suitable as Stan data input.
#' @export
prepare_constant_data <- function(data, vars, time_var = "time",
                                  standardize = TRUE,
                                  margins = "normal",
                                  skew_direction = NULL,
                                  prior_mu_sd = 2,
                                  prior_phi_sd = 0.5,
                                  prior_sigma_eps_rate = 1,
                                  prior_z_rho_sd = 1.0,
                                  allow_gaps = FALSE) {
  .prep_validate_unique_vars(vars)
  .validate_positive_scalar(prior_mu_sd, "prior_mu_sd")
  .validate_positive_scalar(prior_phi_sd, "prior_phi_sd")
  .validate_positive_scalar(prior_sigma_eps_rate, "prior_sigma_eps_rate")
  .validate_positive_scalar(prior_z_rho_sd, "prior_z_rho_sd")
  margins <- .normalize_margins_spec(margins)
  .validate_margins(margins, skew_direction)
  prep <- .prepare_var_data(data, vars, time_var, standardize, allow_gaps)

  stan_data <- list(
    n_time = prep$T_obs,
    D = prep$D,
    Y = prep$Y,
    sigma_mu_prior = prior_mu_sd,
    sigma_phi_prior = prior_phi_sd,
    z_rho_prior_sd = prior_z_rho_sd
  )

  stan_data <- .add_margin_stan_data(stan_data, margins, prep$D, skew_direction,
                                     prior_sigma_eps_rate)

  .attach_var_data_attrs(stan_data, prep, margins = margins,
                         skew_direction = skew_direction)
}
