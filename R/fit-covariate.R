#' Fit the covariate DC-VAR model
#'
#' Fits a Gaussian Dynamic Copula VAR(1) model in which contemporaneous
#' innovation dependence varies on the Fisher-z scale as a function of observed
#' covariates. With `drift = TRUE`, the model adds residual random-walk drift:
#' `zeta_i = beta_0 + x_{i+1}' beta + eta_i`. With `drift = FALSE`, the
#' dependence trajectory is explained entirely by the covariates.
#'
#' @inheritParams dcvar
#' @param covariates Character vector of covariate column names.
#' @param standardize_covariates Logical; whether to z-score covariates
#'   (default: `FALSE`).
#' @param drift Logical; if `TRUE` (default), include residual random-walk drift
#'   after the covariate effect. If `FALSE`, fit the no-drift sensitivity model.
#' @param zero_init_eta Logical; if `TRUE` (default), fixes `eta[1] = 0` in the
#'   residual-drift model.
#' @param prior_beta_sd Prior SD for covariate effects.
#' @param prior_rho_init_sd Prior SD for the dependence intercept `beta_0` on
#'   the Fisher-z scale (the covariate model has no separate initial-rho
#'   parameter; `beta_0` plays that role).
#'
#' @return A `dcvar_covariate_fit` object.
#'
#' @seealso [prepare_dcvar_covariate_data()], [covariate_effects()],
#'   [rho_trajectory()], and [dcvar()] for the covariate-free random-walk model.
#' @export
#'
#' @examples
#' \donttest{
#' sim <- simulate_dcvar(
#'   n_time = 12,
#'   rho_trajectory = rho_step(12),
#'   seed = 1
#' )
#' sim$Y_df$phase <- as.numeric(sim$Y_df$time > 6)
#' fit <- dcvar_covariate(
#'   sim$Y_df,
#'   vars = c("y1", "y2"),
#'   covariates = "phase",
#'   chains = 1,
#'   iter_warmup = 10,
#'   iter_sampling = 10,
#'   refresh = 0,
#'   seed = 1
#' )
#' covariate_effects(fit)
#'
#' fit_nodrift <- dcvar_covariate(
#'   sim$Y_df,
#'   vars = c("y1", "y2"),
#'   covariates = "phase",
#'   drift = FALSE,
#'   chains = 1,
#'   iter_warmup = 10,
#'   iter_sampling = 10,
#'   refresh = 0,
#'   seed = 1
#' )
#' rho_trajectory(fit_nodrift)
#' }
dcvar_covariate <- function(data, vars, covariates, time_var = "time",
                            standardize = TRUE,
                            standardize_covariates = FALSE,
                            drift = TRUE,
                            zero_init_eta = TRUE,
                            allow_gaps = FALSE,
                            prior_mu_sd = 2,
                            prior_phi_sd = 0.5,
                            prior_sigma_eps_rate = 1,
                            prior_sigma_omega_rate = 0.1,
                            prior_rho_init_sd = 1,
                            prior_beta_sd = 1,
                            chains = 4,
                            iter_warmup = 2000,
                            iter_sampling = 4000,
                            adapt_delta = 0.99,
                            max_treedepth = 12,
                            seed = NULL,
                            cores = NULL,
                            refresh = 500,
                            init = NULL,
                            stan_file = NULL,
                            backend = getOption("dcvar.backend", "auto"),
                            ...) {
  .validate_scalar_logical(drift, "drift")
  backend <- .resolve_backend(backend)
  .validate_sampling_args(chains, iter_warmup, iter_sampling,
                          adapt_delta, max_treedepth,
                          seed = seed, refresh = refresh)

  stan_data <- prepare_dcvar_covariate_data(
    data = data,
    vars = vars,
    covariates = covariates,
    time_var = time_var,
    standardize = standardize,
    standardize_covariates = standardize_covariates,
    allow_gaps = allow_gaps,
    prior_mu_sd = prior_mu_sd,
    prior_phi_sd = prior_phi_sd,
    prior_sigma_eps_rate = prior_sigma_eps_rate,
    prior_sigma_omega_rate = prior_sigma_omega_rate,
    prior_rho_init_sd = prior_rho_init_sd,
    prior_beta_sd = prior_beta_sd,
    zero_init_eta = zero_init_eta
  )

  model_type <- if (drift) "dcvar_covariate" else "dcvar_covariate_nodrift"
  drift_label <- if (drift) "with residual drift" else "no residual drift"
  cli_inform("Fitting covariate DC-VAR model ({drift_label}; n_time = {stan_data$n_time}, D = {stan_data$D}, P = {stan_data$P})...")

  uses_engine <- drift && .uses_dynamic_stan_file(stan_file, margins = "normal")
  target_stan_file <- if (uses_engine) {
    dcvar_stan_path("dcvar_dynamic")
  } else {
    stan_file %||% dcvar_stan_path(model_type, margins = "normal")
  }

  if (!drift) {
    if (!isTRUE(all.equal(prior_sigma_omega_rate, 0.1))) {
      cli_warn(
        "{.arg prior_sigma_omega_rate} is ignored when {.code drift = FALSE}: the no-drift model has no residual random walk."
      )
    }
    if (!isTRUE(zero_init_eta)) {
      cli_warn(
        "{.arg zero_init_eta} is ignored when {.code drift = FALSE}: the no-drift model has no residual drift states."
      )
    }
    stan_data$sigma_omega_prior <- NULL
    stan_data$zero_init_eta <- NULL
  }

  if (uses_engine) {
    stan_data$copula_normal_fastpath <- 1L
    stan_data <- .as_dynamic_stan_data(stan_data)
  }

  D <- stan_data$D
  n_time_obs <- stan_data$n_time
  P <- stan_data$P
  default_init <- if (uses_engine) {
    \() .init_dcvar_dynamic_params(
      D = D, T_obs = n_time_obs, margins = "normal",
      tv_phi = FALSE, tv_sigma = FALSE,
      P = P, zero_init_eta = zero_init_eta
    )
  } else {
    \() .init_dcvar_covariate_params(
      D = D, T_obs = n_time_obs, P = P,
      drift = drift, zero_init_eta = zero_init_eta
    )
  }

  sampled <- .execute_stan_fit(
    stan_file = target_stan_file,
    stan_data = stan_data,
    backend = backend,
    chains = chains,
    iter_warmup = iter_warmup,
    iter_sampling = iter_sampling,
    adapt_delta = adapt_delta,
    max_treedepth = max_treedepth,
    seed = seed,
    cores = cores,
    init = init,
    default_init_fn = default_init,
    refresh = refresh,
    ...
  )

  out <- new_dcvar_covariate_fit(
    fit = sampled$fit,
    stan_data = stan_data,
    vars = vars,
    covariates = covariates,
    standardized = standardize,
    standardized_covariates = standardize_covariates,
    drift = drift,
    zero_init_eta = zero_init_eta,
    backend = backend,
    priors = c(
      list(
        mu_sd = prior_mu_sd,
        phi_sd = prior_phi_sd,
        sigma_eps_rate = prior_sigma_eps_rate
      ),
      if (drift) list(sigma_omega_rate = prior_sigma_omega_rate),
      list(
        rho_init_sd = prior_rho_init_sd,
        beta_sd = prior_beta_sd
      )
    ),
    meta = sampled$meta,
    dynamic_engine = uses_engine
  )

  .report_sampling_outcome(out$fit, "Covariate DC-VAR",
                           chains = chains, backend = backend, object = out)
  out
}
