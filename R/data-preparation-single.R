# ============================================================================
# Single-Series Data Preparation Functions
# ============================================================================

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
#'   data carries an integer `family` array for per-dimension margin dispatch;
#'   identical entries are equivalent to the scalar form.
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
#'   data carries an integer `family` array for per-dimension margin dispatch;
#'   identical entries are equivalent to the scalar form.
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
