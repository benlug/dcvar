#' Fit a Bayesian causal SEM with ordinal indicators
#'
#' Fits one of four Bayesian causal structural equation models. Each model has
#' two treatment groups and one factor with three ordinal indicators. The
#' models use normal structural errors and an ordinal probit measurement model.
#'
#' @inheritParams prepare_causal_sem_data
#' @param chains Number of MCMC chains.
#' @param iter_warmup Number of warmup iterations per chain.
#' @param iter_sampling Number of retained iterations per chain.
#' @param adapt_delta Target acceptance probability.
#' @param max_treedepth Maximum tree depth.
#' @param seed Optional integer seed.
#' @param cores Number of parallel chains. `NULL` uses the package default.
#' @param threads_per_chain Optional positive integer specifying the number of
#'   threads per chain for within-chain parallel evaluation across persons via
#'   Stan's `reduce_sum()`. Default `NULL` (or `1`) runs each chain on a single
#'   thread without task-slicing overhead. When `threads_per_chain > 1`,
#'   `cmdstanr` compiles with `stan_threads = TRUE` and `rstan` scopes
#'   `rstan::rstan_options(threads_per_chain = ...)` for the fit.
#' @param grainsize Optional positive integer chunk size for `reduce_sum()`
#'   when `threads_per_chain > 1`. Default `NULL` uses `1L`, letting the
#'   underlying thread scheduler choose adaptive chunk sizes automatically.
#' @param refresh Sampler progress interval. Use zero to suppress progress.
#' @param init Initial values accepted by the selected backend. `NULL` uses
#'   small random starts and ordered thresholds.
#' @param backend Sampling backend: `"auto"`, `"rstan"`, or `"cmdstanr"`.
#'   `"auto"` uses RStan.
#' @param ... Additional arguments for the selected sampler.
#'
#' @details
#' The first loading is one. The factor mean in the control group is zero.
#' Item residual standard deviations are one in the control group and free in
#' the treated group. Loadings and thresholds are shared across groups.
#' Endogenous factor variances follow from their regression and residual
#' variance. The factor scale does not require known simulation parameters.
#' The sampler conditions person factors on continuous outcomes when present.
#' This exact normal factorization reduces dependence during sampling. The
#' ordinal likelihood then updates these factors. The fit records the factor
#' parameterization in `sampling$factor_parameterization`.
#'
#' Treatment slopes and structural variances can differ across groups.
#' [causal_effects()] computes effects for each joint posterior draw. The
#' direct effect evaluates both groups at the weighted baseline and mediator
#' means. It is not a natural direct effect. A causal interpretation requires
#' the identifying assumptions of the research design.
#'
#' `prior_only = TRUE` omits all observed likelihood terms. Predictive draws
#' still condition on supplied manifest predictors where the model uses them.
#' Use [simulate_dcvar_causal_sem()] with `parameter_prior = TRUE` to generate
#' a complete data set from the prior.
#'
#' @return A `dcvar_causal_sem_fit` object. It contains the backend fit, Stan
#'   data, priors, roles, group labels, scales, and sampling settings.
#' @seealso [simulate_dcvar_causal_sem()], [causal_effects()],
#'   [prepare_causal_sem_data()], [dcvar_diagnostics()]
#' @export
#' @examples
#' sim <- simulate_dcvar_causal_sem(n = 50, model = "latent_covariate", seed = 42)
#' prepared <- do.call(prepare_causal_sem_data, sim$args)
#' \dontrun{
#' fit <- do.call(dcvar_causal_sem, c(sim$args, list(seed = 42)))
#' causal_effects(fit)
#' }
dcvar_causal_sem <- function(data, model, treatment, control = 0, treated = 1,
                             outcome, covariate = NULL, mediator = NULL,
                             mediator_baseline = NULL, outcome_baseline = NULL,
                             indicators, target_weights = c(0.5, 0.5),
                             standardize = TRUE, priors = list(),
                             prior_only = FALSE, chains = 4,
                             iter_warmup = 1000, iter_sampling = 1000,
                             adapt_delta = 0.95, max_treedepth = 12,
                             seed = NULL, cores = NULL,
                             threads_per_chain = NULL, grainsize = NULL,
                             refresh = 100,
                             init = NULL,
                             backend = getOption("dcvar.backend", "auto"), ...) {
  backend <- .resolve_backend(backend)
  .validate_sampling_args(chains, iter_warmup, iter_sampling,
                          adapt_delta, max_treedepth,
                          seed = seed, refresh = refresh)
  threading <- .resolve_threading_args(threads_per_chain, grainsize)
  prepared <- prepare_causal_sem_data(
    data = data, model = model, treatment = treatment, control = control,
    treated = treated, outcome = outcome, covariate = covariate,
    mediator = mediator, mediator_baseline = mediator_baseline,
    outcome_baseline = outcome_baseline, indicators = indicators,
    target_weights = target_weights, standardize = standardize,
    priors = priors, prior_only = prior_only
  )
  cores_resolved <- .normalize_cores(cores, chains)
  stan_file <- .causal_sem_stan_path(prepared$meta$model)
  exec_stan_data <- prepared$stan_data
  exec_stan_data$grainsize <- threading$grainsize
  sampled <- .execute_threaded_stan_fit(
    stan_file = stan_file,
    stan_data = exec_stan_data,
    backend = backend,
    chains = chains,
    iter_warmup = iter_warmup,
    iter_sampling = iter_sampling,
    adapt_delta = adapt_delta,
    max_treedepth = max_treedepth,
    seed = seed,
    cores = cores_resolved,
    init = init,
    default_init_fn = .causal_sem_init(prepared$stan_data, prepared$meta$model),
    refresh = refresh,
    threads_per_chain = threading$threads_per_chain,
    stan_threads = threading$use_threads,
    ...
  )
  out <- new_dcvar_causal_sem_fit(
    fit = sampled$fit,
    model = prepared$meta$model,
    backend = backend,
    stan_data = prepared$stan_data,
    priors = prepared$meta$priors,
    meta = prepared$meta,
    sampling = c(sampled$meta, list(
      cores = cores_resolved,
      factor_parameterization = if (prior_only || prepared$meta$model == "latent_outcome") {
        "noncentered"
      } else {
        "conditional_noncentered"
      }
    ))
  )
  diagnostics <- dcvar_diagnostics(out)
  if (isTRUE(diagnostics$n_divergent > 0) ||
      isTRUE(diagnostics$n_max_treedepth > 0) ||
      isTRUE(diagnostics$max_rhat >= 1.01) ||
      isTRUE(diagnostics$min_ess_bulk < 400) ||
      isTRUE(diagnostics$min_ess_tail < 400) ||
      isTRUE(diagnostics$high_effect_mcse) ||
      isTRUE(diagnostics$incomplete_diagnostics) ||
      isTRUE(diagnostics$low_ebfmi)) {
    cli_warn(c("Causal SEM sampling needs review.",
               "i" = "Inspect {.fun dcvar_diagnostics} before using the effects."))
  }
  out
}

#' Locate a causal SEM Stan model
#' @noRd
.causal_sem_stan_path <- function(model, call = caller_env()) {
  model <- .causal_sem_validate_model(model, call = call)
  system.file("stan", paste0("causal_sem_", model, ".stan"),
              package = "dcvar", mustWork = TRUE)
}
