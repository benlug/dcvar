#' Get path to bundled Stan model file
#'
#' Returns the file path to a Stan model file included with the package.
#'
#' @param model Character string: `"dcvar"`, `"dcvar_tv"`, `"dcvar_dynamic"`
#'   (the unified dynamic / time-varying / drift-covariate engine),
#'   `"dcvar_covariate"`, `"dcvar_covariate_nodrift"`, `"hmm"`,
#'   `"hmm_switching"`, `"constant"`, `"multilevel"`, `"multilevel_tv"`,
#'   `"sem"`, `"sem_tv"`, or `"sem_naive"`.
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
#' @param cache_dir Optional directory for compiled Stan artifacts.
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
                           cache_dir = dcvar_cache_dir(),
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


# -- Public compilation cache & precompilation utilities ----------------------

#' Bundled copula VAR Stan model identifiers
#' @noRd
.dcvar_stan_models <- c(
  "dcvar", "dcvar_tv", "dcvar_dynamic",
  "dcvar_covariate", "dcvar_covariate_nodrift",
  "hmm", "hmm_switching",
  "constant", "multilevel", "multilevel_tv",
  "sem", "sem_tv", "sem_naive"
)

#' Bundled causal SEM Stan model identifiers
#' @noRd
.causal_sem_stan_models <- c(
  "latent_covariate", "latent_outcome",
  "latent_mediator", "latent_mediator_baseline"
)

#' Core bundled Stan models expanded by `dcvar_compile("all")`
#' @noRd
.dcvar_core_compile_models <- c(
  "dcvar", "dcvar_dynamic", "constant",
  "hmm", "hmm_switching", "multilevel", "sem"
)

#' Resolve any supported model name (copula VAR or causal SEM) to its Stan path
#' @noRd
.resolve_compile_stan_path <- function(model, margins = "normal",
                                       copula = "gaussian",
                                       call = caller_env()) {
  if (model %in% .causal_sem_stan_models) {
    norm_margins <- .normalize_margins_spec(margins)
    if (!identical(norm_margins, "normal")) {
      cli_abort(
        "Causal SEM Stan models support only {.val normal} margins, got {.val {margins}}.",
        call = call
      )
    }
    if (!identical(copula, "gaussian")) {
      cli_abort(
        "Causal SEM Stan models support only the {.val gaussian} copula, got {.val {copula}}.",
        call = call
      )
    }
    return(.causal_sem_stan_path(model, call = call))
  }

  dcvar_stan_path(model = model, margins = margins, copula = copula)
}


#' Query or configure the Stan compilation cache directory
#'
#' Queries or configures the directory used by `dcvar` to cache compiled
#' `rstan` model objects (`.rds`) and `cmdstanr` executables across calls and
#' R sessions.
#'
#' When querying the active directory (`dcvar_cache_dir()`), `dcvar` resolves
#' the cache path in three tiers:
#' 1. `options(dcvar.cache_dir = ...)` (`getOption("dcvar.cache_dir")`), if set.
#' 2. `Sys.getenv("DCVAR_CACHE_DIR")`, if non-empty (propagates automatically
#'    to child `Rscript` and `R CMD check` processes where `options()` do not).
#' 3. `file.path(tempdir(), "dcvar-cache")`, the CRAN-compliant session-scoped
#'    temporary default so package operations never write to user directories
#'    implicitly.
#'
#' Call `dcvar_cache_dir(persist = TRUE)` (for example in an interactive script
#' or `.Rprofile`) to opt into a persistent cross-session cache under
#' `tools::R_user_dir("dcvar", "cache")`, supply a custom `path`, or call
#' `dcvar_cache_dir(persist = FALSE)` to clear `options(dcvar.cache_dir = NULL)`
#' and fall back to `DCVAR_CACHE_DIR` (if set) or the session temporary
#' directory.
#'
#' @param path Optional character string giving a custom cache directory path.
#'   When supplied, `options(dcvar.cache_dir = ...)` is set to the normalized
#'   path and the directory is created if needed.
#' @param persist Logical; if `TRUE` and `path` is `NULL`, configures
#'   `options(dcvar.cache_dir = tools::R_user_dir("dcvar", "cache"))` and
#'   creates the directory if needed. If explicitly passed as `FALSE` when
#'   `path` is `NULL` (`dcvar_cache_dir(persist = FALSE)`), clears
#'   `options(dcvar.cache_dir = NULL)` and falls back to `DCVAR_CACHE_DIR` (if
#'   set) or `file.path(tempdir(), "dcvar-cache")`. Default: `FALSE` (queries
#'   the active cache directory without modifying `options()` when omitted).
#'
#' @return A character string giving the active cache directory path (returned
#'   visibly).
#' @seealso [dcvar_compile()], [dcvar_clear_cache()], [dcvar_stan_path()]
#' @export
#'
#' @examples
#' dcvar_cache_dir()
#'
#' old_opt <- options(dcvar.cache_dir = NULL)
#' custom_dir <- tempfile("dcvar-cache-example-")
#' dcvar_cache_dir(custom_dir)
#' unlink(custom_dir, recursive = TRUE)
#' options(old_opt)
#'
#' \dontrun{
#' # Enable persistent cross-session caching in the standard user cache dir:
#' dcvar_cache_dir(persist = TRUE)
#' }
dcvar_cache_dir <- function(path = NULL, persist = FALSE) {
  .validate_scalar_logical(persist, "persist")

  if (is.null(path) && !persist) {
    if (!missing(persist)) {
      options(dcvar.cache_dir = NULL)
    }
    active <- getOption("dcvar.cache_dir", .default_cache_dir())
    .validate_cache_dir_arg(active, arg_name = "dcvar.cache_dir")
    return(.normalize_cache_path(active))
  }

  if (!is.null(path)) {
    .validate_cache_dir_arg(path, arg_name = "path")
    target <- path
  } else {
    target <- tools::R_user_dir("dcvar", "cache")
  }

  if (!dir.exists(target)) {
    dir.create(target, recursive = TRUE, showWarnings = FALSE)
  }
  if (!dir.exists(target)) {
    cli_abort("Could not create cache directory {.file {target}}.")
  }

  norm_path <- .normalize_cache_path(target)
  options(dcvar.cache_dir = norm_path)
  norm_path
}


#' Precompile bundled Stan models into the cache
#'
#' Compiles one or more bundled `dcvar` Stan models ahead of time and stores
#' the compiled artifacts (`rstan` `.rds` objects or `cmdstanr` executables) in
#' `cache_dir`. Combine with `dcvar_cache_dir(persist = TRUE)` to avoid C++
#' recompilation across fresh R sessions.
#'
#' @param models Character vector of bundled model names to compile. Accepts any
#'   model supported by [dcvar_stan_path()], causal SEM models
#'   (`"latent_covariate"`, `"latent_outcome"`, `"latent_mediator"`,
#'   `"latent_mediator_baseline"`), or `"all"` to expand to the core copula VAR
#'   models (`"dcvar"`, `"dcvar_dynamic"`, `"constant"`, `"hmm"`,
#'   `"hmm_switching"`, `"multilevel"`, `"sem"`). Default:
#'   `c("dcvar", "dcvar_dynamic", "constant", "hmm", "multilevel", "sem")`.
#' @param margins Character vector of length 1 or 2 specifying marginal
#'   families (`"normal"`, `"exponential"`, `"skew_normal"`, `"gamma"`).
#'   Default: `"normal"`.
#' @param copula Character string specifying the copula family (`"gaussian"` or
#'   `"clayton"`). Default: `"gaussian"`.
#' @param backend Character string selecting the Stan backend: `"auto"`,
#'   `"rstan"`, or `"cmdstanr"`. Default: `getOption("dcvar.backend", "auto")`.
#' @param cache_dir Directory in which to read and store compiled model
#'   artifacts. Default: [dcvar_cache_dir()].
#' @param force_recompile Logical; if `TRUE`, bypasses existing cache entries
#'   and recompiles from Stan/C++ source. Default: `FALSE`.
#' @param quiet Logical; if `TRUE`, suppresses progress and compiler messages.
#'   Default: `FALSE`.
#'
#' @return Invisibly returns a `data.frame` with one row per model and columns:
#'   \describe{
#'     \item{`model`}{Character model identifier.}
#'     \item{`backend`}{Resolved backend (`"rstan"` or `"cmdstanr"`).}
#'     \item{`stan_file`}{Normalized path to the bundled `.stan` source file.}
#'     \item{`cache_dir`}{Normalized cache directory path.}
#'     \item{`elapsed_sec`}{Elapsed compilation or cache-load time in seconds.}
#'     \item{`cached`}{Logical; `TRUE` if the model was loaded from an existing
#'       cache entry without recompiling, `FALSE` if freshly compiled.}
#'   }
#' @seealso [dcvar_cache_dir()], [dcvar_clear_cache()], [dcvar_stan_path()]
#' @export
#'
#' @examples
#' \dontrun{
#' dcvar_cache_dir(persist = TRUE)
#' status <- dcvar_compile(c("constant", "dcvar_dynamic"))
#' print(status)
#' }
dcvar_compile <- function(models = c("dcvar", "dcvar_dynamic", "constant", "hmm", "multilevel", "sem"),
                          margins = "normal",
                          copula = "gaussian",
                          backend = getOption("dcvar.backend", "auto"),
                          cache_dir = dcvar_cache_dir(),
                          force_recompile = FALSE,
                          quiet = FALSE) {
  if (!is.character(models) || length(models) == 0L || anyNA(models)) {
    cli_abort("{.arg models} must be a non-empty character vector of model names.")
  }
  valid_models <- c(.dcvar_stan_models, .causal_sem_stan_models, "all")
  invalid <- setdiff(models, valid_models)
  if (length(invalid) > 0L) {
    cli_abort(c(
      "Unknown model name{?s} in {.arg models}: {.val {invalid}}.",
      "i" = "Valid choices: {.val {valid_models}}."
    ))
  }

  expanded_models <- unlist(lapply(models, function(m) {
    if (identical(m, "all")) .dcvar_core_compile_models else m
  }), use.names = FALSE)
  expanded_models <- unique(expanded_models)

  .validate_margin_families(margins)
  .validate_copula(copula)
  backend <- .resolve_backend(backend)
  .validate_cache_dir_arg(cache_dir, arg_name = "cache_dir")
  cache_dir_norm <- .normalize_cache_path(cache_dir)
  .validate_scalar_logical(force_recompile, "force_recompile")
  .validate_scalar_logical(quiet, "quiet")

  stan_files <- vapply(
    expanded_models,
    function(m) {
      normalizePath(
        .resolve_compile_stan_path(m, margins = margins, copula = copula),
        winslash = "/",
        mustWork = TRUE
      )
    },
    character(1)
  )

  if (!dir.exists(cache_dir_norm)) {
    dir.create(cache_dir_norm, recursive = TRUE, showWarnings = FALSE)
  }

  if (!quiet) {
    cli_inform(
      "Precompiling {length(expanded_models)} Stan model{?s} ({backend} backend) into {.file {cache_dir_norm}}..."
    )
  }

  duplicate_stan_file <- duplicated(stan_files)

  rows <- lapply(seq_along(expanded_models), function(i) {
    m <- expanded_models[[i]]
    sf <- stan_files[[i]]
    effective_force <- force_recompile && !duplicate_stan_file[[i]]
    pre_cached <- duplicate_stan_file[[i]] ||
      (!effective_force && .is_stan_file_cached(sf, backend, cache_dir_norm))
    .compile_cache_state$last_hit <- pre_cached

    t0 <- proc.time()[["elapsed"]]
    .compile_model_backend(
      stan_file = sf,
      backend = backend,
      cache_dir = cache_dir_norm,
      force_recompile = effective_force,
      quiet = quiet
    )
    elapsed <- max(0, as.numeric(proc.time()[["elapsed"]] - t0))
    was_cached <- isTRUE(.compile_cache_state$last_hit)

    data.frame(
      model = m,
      backend = backend,
      stan_file = sf,
      cache_dir = cache_dir_norm,
      elapsed_sec = elapsed,
      cached = was_cached,
      stringsAsFactors = FALSE
    )
  })

  out <- do.call(rbind, rows)
  rownames(out) <- NULL

  if (!quiet) {
    cli_alert_success(
      "Stan cache ready: {nrow(out)} model{?s} ({sum(!out$cached)} compiled, {sum(out$cached)} cached) in {sprintf('%.1f', sum(out$elapsed_sec))}s."
    )
  }

  invisible(out)
}


#' Clear cached Stan model artifacts
#'
#' Removes `dcvar` compilation cache files (`rstan` `.rds` files and `cmdstanr`
#' executables) from `cache_dir` without touching any unrelated files or
#' subdirectories, and optionally clears the in-memory `rstan` model cache for
#' the current R session.
#'
#' @param cache_dir Directory from which to remove `dcvar` cache artifacts.
#'   Default: [dcvar_cache_dir()].
#' @param memory Logical; if `TRUE` (the default), also clears the session's
#'   in-memory `rstan` model cache.
#'
#' @return Invisibly returns a character vector of normalized file paths removed
#'   from `cache_dir`.
#' @seealso [dcvar_cache_dir()], [dcvar_compile()], [dcvar_stan_path()]
#' @export
#'
#' @examples
#' tmp_cache <- tempfile("dcvar-clear-example-")
#' dir.create(tmp_cache)
#' dcvar_clear_cache(tmp_cache, memory = FALSE)
#' unlink(tmp_cache, recursive = TRUE)
dcvar_clear_cache <- function(cache_dir = dcvar_cache_dir(), memory = TRUE) {
  .validate_cache_dir_arg(cache_dir, arg_name = "cache_dir")
  cache_dir <- .normalize_cache_path(cache_dir)
  .validate_scalar_logical(memory, "memory")

  removed <- character(0)
  if (dir.exists(cache_dir)) {
    candidates <- list.files(cache_dir, full.names = TRUE, all.files = FALSE, no.. = TRUE)
    targets <- candidates[.is_dcvar_cache_file(candidates)]
    if (length(targets) > 0L) {
      targets_norm <- vapply(targets, .normalize_cache_path, character(1), USE.NAMES = FALSE)
      ok <- suppressWarnings(file.remove(targets))
      removed <- targets_norm[ok]
    }
  }

  if (isTRUE(memory)) {
    mem_keys <- ls(envir = .rstan_model_cache, all.names = TRUE)
    if (length(mem_keys) > 0L) {
      rm(list = mem_keys, envir = .rstan_model_cache)
    }
  }

  invisible(removed)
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
