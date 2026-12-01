#' Get path to bundled Stan model file
#'
#' Returns the file path to a Stan model file included with the package.
#'
#' @param model Character string: `"dcvar"`, `"dcvar_tv"`, `"dcvar_dynamic"`
#'   (the unified time-varying / drift covariate engine), `"dcvar_covariate"`,
#'   `"dcvar_covariate_nodrift"`, `"hmm"`, `"hmm_switching"`, `"constant"`,
#'   `"multilevel"`, `"multilevel_tv"`, `"sem"`, `"sem_tv"`, or `"sem_naive"`.
#' @param margins Character vector of length 1 or 2 specifying marginal
#'   families (`"normal"`, `"exponential"`, `"skew_normal"`, `"gamma"`).
#'   Default: `"normal"`.
#' @param copula Character string: copula family (`"gaussian"` or
#'   `"clayton"`). Default: `"gaussian"`.
#'
#' @return File path to the Stan model file.
#' @export
#'
#' @examples
#' dcvar_stan_path("dcvar")
#' dcvar_stan_path("constant", margins = "exponential")
dcvar_stan_path <- function(model = c("dcvar", "dcvar_tv", "dcvar_dynamic",
                                      "dcvar_covariate",
                                      "dcvar_covariate_nodrift", "hmm",
                                      "hmm_switching",
                                      "constant", "multilevel", "multilevel_tv",
                                      "sem", "sem_tv", "sem_naive"),
                            margins = "normal",
                            copula = "gaussian") {
  model <- arg_match(model)
  .validate_copula(copula)

  if (model %in% c("dcvar_covariate", "dcvar_covariate_nodrift")) {
    if (!identical(margins, "normal")) {
      cli_abort("Covariate DC-VAR Stan models currently support only {.val normal} margins.")
    }
    if (!identical(copula, "gaussian")) {
      cli_abort("Covariate DC-VAR Stan models currently support only the {.val gaussian} copula.")
    }
    file <- if (identical(model, "dcvar_covariate")) {
      "dcvar_dynamic.stan"
    } else {
      "dcvar_covariate_nodrift.stan"
    }
  } else {
    file <- .margin_stan_file(model, margins, copula = copula)
  }

  system.file("stan", file, package = "dcvar", mustWork = TRUE)
}

#' Internal: compare a user-supplied Stan path against a bundled target
#'
#' Returns `FALSE` for `NULL`, `NA`, non-scalar, or non-existing paths so callers
#' can safely use it before the usual compile-time file validation.
#' @noRd
.same_stan_file <- function(stan_file, target_file) {
  if (!is.character(stan_file) || length(stan_file) != 1L ||
      is.na(stan_file) || !nzchar(stan_file)) {
    return(FALSE)
  }
  if (!is.character(target_file) || length(target_file) != 1L ||
      is.na(target_file) || !nzchar(target_file)) {
    return(FALSE)
  }

  tryCatch(
    identical(
      normalizePath(stan_file, winslash = "/", mustWork = TRUE),
      normalizePath(target_file, winslash = "/", mustWork = TRUE)
    ),
    error = \(e) FALSE
  )
}

#' Internal: should this call use the bundled dynamic engine?
#' @noRd
.uses_dynamic_stan_file <- function(stan_file, margins = "normal", is_tv = FALSE) {
  if (is.null(stan_file)) {
    return(isTRUE(is_tv) || !identical(margins, "gamma"))
  }
  .same_stan_file(stan_file, dcvar_stan_path("dcvar_dynamic", margins = margins))
}

#' Internal: was the bundled Markov-switching HMM engine explicitly requested?
#' @noRd
.uses_hmm_switching_stan_file <- function(stan_file) {
  .same_stan_file(stan_file, dcvar_stan_path("hmm_switching"))
}

#' Validate common MCMC sampling arguments
#'
#' @param chains,iter_warmup,iter_sampling,adapt_delta,max_treedepth
#'   Sampling arguments to validate.
#' @param seed Optional random seed (`NULL` or non-negative integer).
#' @param refresh Optional progress refresh interval (`NULL` or non-negative integer).
#' @param call Caller environment for error reporting.
#' @return Invisible `TRUE` if all checks pass.
#' @noRd
.validate_sampling_args <- function(chains, iter_warmup, iter_sampling,
                                    adapt_delta, max_treedepth,
                                    seed = NULL, refresh = NULL,
                                    call = caller_env()) {
  is_positive_int <- function(x) {
    is.numeric(x) && !is.logical(x) && length(x) == 1L && is.finite(x) &&
      x >= 1 && x <= .Machine$integer.max && x == floor(x)
  }

  if (!is_positive_int(chains)) {
    cli_abort("{.arg chains} must be a positive integer, got {.val {chains}}.", call = call)
  }
  if (!is_positive_int(iter_warmup)) {
    cli_abort("{.arg iter_warmup} must be a positive integer, got {.val {iter_warmup}}.", call = call)
  }
  if (!is_positive_int(iter_sampling)) {
    cli_abort("{.arg iter_sampling} must be a positive integer, got {.val {iter_sampling}}.", call = call)
  }
  if (!is.numeric(adapt_delta) || is.logical(adapt_delta) || length(adapt_delta) != 1L ||
      !is.finite(adapt_delta) || adapt_delta <= 0 || adapt_delta >= 1) {
    cli_abort("{.arg adapt_delta} must be in (0, 1), got {.val {adapt_delta}}.", call = call)
  }
  if (!is_positive_int(max_treedepth)) {
    cli_abort("{.arg max_treedepth} must be a positive integer, got {.val {max_treedepth}}.", call = call)
  }
  if (!is.null(seed)) {
    .validate_seed(seed, call = call)
  }
  if (!is.null(refresh)) {
    .validate_integer_scalar(refresh, "refresh", min_val = 0L, call = call)
  }

  invisible(TRUE)
}


#' Check cmdstanr availability
#'
#' @param call Caller environment for error reporting.
#' @return Invisible `TRUE` if cmdstanr and CmdStan are available.
#' @noRd
.check_cmdstanr <- function(call = caller_env()) {
  .resolve_backend("cmdstanr", call = call)
  invisible(TRUE)
}


#' Compile a Stan model with caching
#'
#' @param model_type Character string naming a bundled model family.
#' @param margins Character vector: margin specification (default: `"normal"`).
#' @param copula Character: copula family (default: `"gaussian"`).
#' @param stan_file Optional path to a custom Stan file. If `NULL`, resolves via
#'   [dcvar_stan_path()].
#' @param backend Character: `"rstan"` or `"cmdstanr"`.
#' @param cache_dir Optional directory for compiled CmdStan executables.
#' @param force_recompile Force recompilation even if cached.
#' @param quiet Suppress compilation messages.
#' @param call Caller environment for error reporting.
#' @return A compiled model object (backend-dependent class).
#' @noRd
.compile_model <- function(model_type = "dcvar",
                           margins = "normal",
                           copula = "gaussian",
                           stan_file = NULL,
                           backend = "rstan",
                           cache_dir = getOption("dcvar.cache_dir", file.path(tempdir(), "dcvar-cache")),
                           force_recompile = FALSE,
                           quiet = FALSE,
                           call = caller_env()) {
  if (is.null(stan_file)) {
    stan_file <- dcvar_stan_path(model_type, margins = margins, copula = copula)
  }

  .compile_model_backend(
    stan_file = stan_file,
    backend = backend,
    cache_dir = cache_dir,
    force_recompile = force_recompile,
    quiet = quiet,
    call = call
  )
}


#' Format optional margin bracket suffix for CLI fit messages
#' @noRd
.format_margins_bracket <- function(margins) {
  if (all(margins == "normal")) {
    ""
  } else {
    paste0(" [", paste(margins, collapse = ", "), "]")
  }
}


#' Warn when time-varying random-walk prior arguments are ignored
#' @noRd
.warn_ignored_tv_priors <- function(any_tv_phi, tv_sigma,
                                    prior_tau_phi_rate, prior_tau_sigma_rate) {
  if (!any_tv_phi && !isTRUE(all.equal(prior_tau_phi_rate, 0.025))) {
    cli_warn("{.arg prior_tau_phi_rate} is ignored when no VAR coefficient is time-varying.")
  }
  if (!isTRUE(tv_sigma) && !isTRUE(all.equal(prior_tau_sigma_rate, 0.05))) {
    cli_warn("{.arg prior_tau_sigma_rate} is ignored when {.code tv_sigma = FALSE}.")
  }
  invisible(NULL)
}


#' Shared execution pipeline for Stan model compilation and MCMC sampling
#'
#' Centralizes compilation, default-init wiring, core normalization, sampling,
#' and standard sampler metadata assembly while keeping `.compile_model_backend`
#' and `.sample_model` directly on the call path for unit-test mocks.
#' @noRd
.execute_stan_fit <- function(stan_file, stan_data, backend,
                              chains, iter_warmup, iter_sampling,
                              adapt_delta, max_treedepth,
                              seed, cores, init, default_init_fn,
                              refresh, ..., call = caller_env()) {
  cores <- .normalize_cores(cores, chains, call = call)
  compiled <- .compile_model_backend(
    stan_file = stan_file,
    backend = backend,
    quiet = identical(as.integer(refresh), 0L),
    call = call
  )

  if (is.null(init)) {
    init <- default_init_fn
  }

  fit <- .sample_model(
    compiled_model = compiled,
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
    refresh = refresh,
    ...
  )

  meta <- list(
    chains = as.integer(chains),
    iter_warmup = as.integer(iter_warmup),
    iter_sampling = as.integer(iter_sampling),
    adapt_delta = adapt_delta,
    max_treedepth = as.integer(max_treedepth),
    seed = if (is.null(seed)) NULL else as.integer(seed)
  )

  list(fit = fit, meta = meta)
}
