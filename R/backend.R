# ============================================================================
# Backend Adapter Layer
#
# Provides a unified interface for rstan and cmdstanr backends.
# rstan is the default (in Imports); cmdstanr is an optional fallback
# (in Suggests). All backend-specific code is isolated here.
# ============================================================================

.rstan_model_cache <- new.env(parent = emptyenv())
.compile_cache_state <- new.env(parent = emptyenv())


#' Evaluate an expression without mutating the caller's global RNG state
#' @noRd
.with_preserved_rng <- function(expr) {
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv()) else NULL
  on.exit({
    if (had_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  }, add = TRUE)

  force(expr)
}


# -- Backend resolution -------------------------------------------------------

#' Resolve which backend to use
#' @param backend Character: `"auto"`, `"rstan"`, or `"cmdstanr"`.
#' @param call Caller environment for error reporting.
#' @return Resolved backend string.
#' @noRd
.resolve_backend <- function(backend = c("auto", "rstan", "cmdstanr"),
                             call = caller_env()) {
  backend <- arg_match(backend, values = c("auto", "rstan", "cmdstanr"), error_call = call)
  if (backend == "auto") {
    return("rstan")
  }

  if (backend == "cmdstanr" && !.backend_available("cmdstanr")) {
    cli_abort(c(
      "Backend {.val cmdstanr} requested but not available.",
      "i" = "Install with: {.code install.packages('cmdstanr', repos = c('https://stan-dev.r-universe.dev', getOption('repos')))}",
      "i" = "Then run: {.code cmdstanr::install_cmdstan()}"
    ), call = call)
  }

  backend
}

#' Check whether a backend is available
#' @param backend Character: `"rstan"` or `"cmdstanr"`.
#' @return Logical.
#' @noRd
.backend_available <- function(backend) {
  switch(backend,
    rstan = requireNamespace("rstan", quietly = TRUE),
    cmdstanr = {
      requireNamespace("cmdstanr", quietly = TRUE) &&
        !is.null(tryCatch(cmdstanr::cmdstan_path(), error = \(e) NULL))
    },
    FALSE
  )
}


# -- Core resolution ----------------------------------------------------------

#' Resolve a safe default core count
#' @param chains Number of chains requested.
#' @return Positive integer core count.
#' @noRd
.default_cores <- function(chains) {
  cores_opt <- getOption("mc.cores")
  if (is.numeric(cores_opt) && length(cores_opt) == 1L &&
      is.finite(cores_opt) && cores_opt >= 1) {
    cores <- as.integer(cores_opt)
  } else {
    detected <- suppressWarnings(parallel::detectCores(logical = FALSE))
    if (!is.numeric(detected) || length(detected) != 1L ||
        !is.finite(detected) || detected < 1) {
      cores <- 1L
    } else {
      cores <- as.integer(detected)
    }
  }

  limit_cores <- tolower(Sys.getenv("_R_CHECK_LIMIT_CORES_", ""))
  if (limit_cores %in% c("true", "t", "1")) {
    cores <- min(cores, 2L)
  }

  min(cores, as.integer(chains))
}


#' Validate and normalize the requested core count
#' @param cores Requested core count or `NULL`.
#' @param chains Number of chains requested.
#' @param call Caller environment for error reporting.
#' @return Positive integer core count.
#' @noRd
.normalize_cores <- function(cores, chains, call = caller_env()) {
  if (is.null(cores)) {
    return(.default_cores(chains))
  }

  if (!is.numeric(cores) || is.logical(cores) || length(cores) != 1L ||
      !is.finite(cores) || cores < 1 || cores > .Machine$integer.max ||
      cores != floor(cores)) {
    cli_abort(
      "{.arg cores} must be a positive integer or {.code NULL}, got {.val {cores}}.",
      call = call
    )
  }

  min(as.integer(cores), as.integer(chains))
}


# -- Model compilation & cache helpers ----------------------------------------

#' Default cache directory (`DCVAR_CACHE_DIR` env var or CRAN-compliant tempdir)
#' @noRd
.default_cache_dir <- function(call = caller_env()) {
  env_dir <- trimws(Sys.getenv("DCVAR_CACHE_DIR", unset = ""))
  if (nzchar(env_dir)) {
    .validate_cache_dir_arg(env_dir, arg_name = "DCVAR_CACHE_DIR", call = call)
    return(.normalize_cache_path(env_dir))
  }
  .normalize_cache_path(file.path(tempdir(), "dcvar-cache"))
}

#' Validate a cache directory path argument
#' @noRd
.validate_cache_dir_arg <- function(cache_dir, arg_name = "cache_dir",
                                    call = caller_env()) {
  if (!is.character(cache_dir) || length(cache_dir) != 1L ||
      is.na(cache_dir) || !nzchar(trimws(cache_dir))) {
    cli_abort(
      "{.arg {arg_name}} must be a single non-empty character string.",
      call = call
    )
  }
  if (file.exists(cache_dir) && !dir.exists(cache_dir)) {
    cli_abort(
      "{.arg {arg_name}} points to an existing file, not a directory: {.file {cache_dir}}.",
      call = call
    )
  }
  invisible(cache_dir)
}

#' Normalize a cache directory path stably before or after directory creation
#' @noRd
.normalize_cache_path <- function(path) {
  path <- path.expand(path)
  if (dir.exists(path) || file.exists(path)) {
    norm <- normalizePath(path, winslash = "/", mustWork = FALSE)
    if (nchar(norm) > 1L && !grepl("^[A-Za-z]:/$", norm)) {
      norm <- sub("/+$", "", norm)
    }
    return(norm)
  }

  parts <- character()
  curr <- sub("[/\\\\]+$", "", path)
  while (nzchar(curr) && !dir.exists(curr) && !file.exists(curr)) {
    parent <- dirname(curr)
    if (identical(parent, curr)) {
      break
    }
    parts <- c(basename(curr), parts)
    curr <- parent
  }

  base <- if (nzchar(curr)) {
    normalizePath(curr, winslash = "/", mustWork = FALSE)
  } else {
    curr
  }
  base <- sub("/+$", "", base)
  if (length(parts) == 0L) {
    return(if (nzchar(base)) base else "/")
  }
  paste(c(base, parts), collapse = "/")
}

#' Extract R major.minor ABI version string (e.g. "4.5")
#' @noRd
.r_minor_version <- function(major = R.version$major, minor = R.version$minor) {
  minor_first <- strsplit(as.character(minor), "\\.")[[1L]][1L]
  paste0(major, ".", minor_first)
}

#' Safe packageVersion lookup as character string
#' @noRd
.pkg_version_string <- function(pkg) {
  tryCatch(as.character(utils::packageVersion(pkg)), error = \(e) "unknown")
}

#' Build a collision-proof, ABI-safe rstan cache key
#' @noRd
.rstan_cache_key <- function(stan_hash,
                             platform = R.version$platform,
                             r_version = .r_minor_version(),
                             rstan_version = .pkg_version_string("rstan"),
                             stanheaders_version = .pkg_version_string("StanHeaders"),
                             rcppeigen_version = .pkg_version_string("RcppEigen"),
                             rcpp_version = .pkg_version_string("Rcpp"),
                             rcppparallel_version = .pkg_version_string("RcppParallel"),
                             bh_version = .pkg_version_string("BH"),
                             stan_threads = FALSE) {
  parts <- c(
    paste0("stan_hash:", stan_hash),
    paste0("platform:", platform),
    paste0("r_version:", r_version),
    paste0("rstan:", rstan_version),
    paste0("stanheaders:", stanheaders_version),
    paste0("rcppeigen:", rcppeigen_version),
    paste0("rcpp:", rcpp_version),
    paste0("rcppparallel:", rcppparallel_version),
    paste0("bh:", bh_version)
  )
  if (isTRUE(stan_threads)) {
    parts <- c(parts, "stan_threads:TRUE")
  }
  hash(parts)
}

#' Build the disk cache `.rds` path for a compiled rstan model
#' @noRd
.rstan_cache_path <- function(cache_dir, cache_key) {
  file.path(cache_dir, paste0(cache_key, "_rstan.rds"))
}

#' Build the L1 in-memory cache key for a compiled rstan model
#' @noRd
.rstan_mem_key <- function(cache_dir, cache_key) {
  paste0("rstan_", cache_key, "_", hash(.normalize_cache_path(cache_dir)))
}

#' Build the disk cache executable basename for cmdstanr
#' @noRd
.cmdstanr_cache_key <- function(stan_hash,
                                cmdstan_ver = NULL,
                                stan_threads = FALSE) {
  if (is.null(cmdstan_ver)) {
    cmdstan_ver <- tryCatch(
      gsub("[^A-Za-z0-9._-]", "_", as.character(cmdstanr::cmdstan_version())),
      error = \(e) "unknown"
    )
  } else {
    cmdstan_ver <- gsub("[^A-Za-z0-9._-]", "_", as.character(cmdstan_ver))
  }
  suffix <- if (isTRUE(stan_threads)) "_threads" else ""
  paste0(stan_hash, "_cmdstanr_", cmdstan_ver, suffix)
}

#' Identify dcvar-created compilation cache artifacts by filename
#' @noRd
.is_dcvar_cache_file <- function(paths) {
  if (length(paths) == 0L) {
    return(logical(0))
  }
  nms <- basename(paths)
  pattern <- "^[0-9a-f]{32}_(rstan\\.rds|cmdstanr_[A-Za-z0-9._-]+(\\.exe)?|[A-Za-z0-9]+\\.tmp)$"
  grepl(pattern, nms) & !dir.exists(paths)
}

#' Check whether a Stan source file already has a cache entry
#' @noRd
.is_stan_file_cached <- function(stan_file, backend, cache_dir,
                                 stan_threads = FALSE,
                                 call = caller_env()) {
  cache_dir <- .normalize_cache_path(cache_dir)
  include_path <- .stan_include_paths(
    stan_file,
    system.file("stan", package = "dcvar", mustWork = TRUE)
  )
  stan_hash <- .stan_cache_fingerprint(stan_file, include_path, call = call)

  switch(backend,
    rstan = {
      cache_key <- .rstan_cache_key(stan_hash, stan_threads = stan_threads)
      mem_key <- .rstan_mem_key(cache_dir, cache_key)
      rds_file <- .rstan_cache_path(cache_dir, cache_key)
      exists(mem_key, envir = .rstan_model_cache, inherits = FALSE) ||
        file.exists(rds_file)
    },
    cmdstanr = {
      cache_key <- .cmdstanr_cache_key(stan_hash, stan_threads = stan_threads)
      exe_file <- .compiled_exe_path(cache_dir, cache_key)
      file.exists(exe_file)
    },
    FALSE
  )
}

#' Build a platform-appropriate cached executable path
#'
#' @param cache_dir Directory used for compiled model caching.
#' @param cache_key Basename for the cached executable.
#' @return Absolute path to the cached executable.
#' @noRd
.compiled_exe_path <- function(cache_dir, cache_key) {
  exe_file <- file.path(cache_dir, cache_key)
  if (.Platform$OS.type == "windows" && !grepl("\\.exe$", exe_file, ignore.case = TRUE)) {
    exe_file <- paste0(exe_file, ".exe")
  }
  exe_file
}

#' Compile a Stan model via the resolved backend
#'
#' @param stan_file Path to the `.stan` file.
#' @param backend Character: `"rstan"` or `"cmdstanr"`.
#' @param cache_dir Writable directory for caching compiled models.
#' @param force_recompile Logical; bypass cache.
#' @param quiet Logical; suppress compiler output.
#' @param stan_threads Logical; compile with within-chain threading support.
#' @param threads_per_chain Optional integer thread count per chain.
#' @param call Caller environment for error reporting.
#' @return A compiled model object (class depends on backend).
#' @noRd
.compile_model_backend <- function(stan_file,
                                   backend,
                                   cache_dir = getOption("dcvar.cache_dir", .default_cache_dir()),
                                   force_recompile = FALSE,
                                   quiet = FALSE,
                                   stan_threads = FALSE,
                                   threads_per_chain = NULL,
                                   call = caller_env()) {
  if (!is.character(stan_file) || length(stan_file) != 1L || is.na(stan_file) ||
      !file.exists(stan_file)) {
    cli_abort("Stan source file {.file {stan_file}} does not exist.", call = call)
  }
  .validate_cache_dir_arg(cache_dir, arg_name = "cache_dir", call = call)
  cache_dir <- .normalize_cache_path(cache_dir)

  include_path <- .stan_include_paths(
    stan_file,
    system.file("stan", package = "dcvar", mustWork = TRUE)
  )
  stan_hash <- .stan_cache_fingerprint(stan_file, include_path, call = call)

  switch(backend,
    rstan = .compile_rstan(stan_file, include_path, cache_dir, stan_hash,
                           force_recompile, quiet,
                           stan_threads = stan_threads,
                           threads_per_chain = threads_per_chain),
    cmdstanr = .compile_cmdstanr(stan_file, include_path, cache_dir, stan_hash,
                                 force_recompile, quiet,
                                 stan_threads = stan_threads,
                                 call = call)
  )
}

#' Internal: resolve Stan include paths for bundled and custom models
#' @noRd
.stan_include_paths <- function(stan_file, package_include_path) {
  unique(vapply(
    c(dirname(stan_file), package_include_path),
    normalizePath,
    character(1),
    winslash = "/",
    mustWork = TRUE
  ))
}


#' Internal: collect direct `#include` targets from a Stan file
#' @noRd
.stan_direct_includes <- function(stan_file) {
  lines <- readLines(stan_file, warn = FALSE)
  include_lines <- grepl("^\\s*#include\\s+", lines)
  if (!any(include_lines)) {
    return(character())
  }

  includes <- sub("^\\s*#include\\s+", "", lines[include_lines])
  includes <- sub("\\s*(//.*)?$", "", includes)
  includes <- trimws(includes)
  includes <- gsub('^[\"<]|[\">]$', "", includes)
  includes[nzchar(includes)]
}


#' Internal: resolve a Stan include against the active include search path
#' @noRd
.stan_resolve_include <- function(include_name, current_dir, include_path) {
  if (grepl("^(/|[A-Za-z]:[\\\\/])", include_name)) {
    if (file.exists(include_name)) {
      return(normalizePath(include_name, winslash = "/", mustWork = TRUE))
    }
    return(NA_character_)
  }

  candidates <- c(
    file.path(current_dir, include_name),
    file.path(include_path, include_name)
  )

  for (candidate in candidates) {
    if (file.exists(candidate)) {
      return(normalizePath(candidate, winslash = "/", mustWork = TRUE))
    }
  }

  NA_character_
}


#' Internal: fingerprint a Stan file and all recursively included dependencies
#' @noRd
.stan_cache_fingerprint <- function(stan_file, include_path, call = caller_env()) {
  include_path <- unique(normalizePath(include_path, winslash = "/", mustWork = TRUE))

  visited <- character()
  fingerprint <- character()

  add_file <- function(file_path) {
    file_path <- normalizePath(file_path, winslash = "/", mustWork = TRUE)
    if (file_path %in% visited) {
      return(invisible(NULL))
    }

    visited <<- c(visited, file_path)
    fingerprint <<- c(fingerprint, paste0("md5:", unname(tools::md5sum(file_path))))

    for (include_name in .stan_direct_includes(file_path)) {
      fingerprint <<- c(fingerprint, paste0("include:", include_name))
      resolved <- .stan_resolve_include(include_name, dirname(file_path), include_path)
      if (is.na(resolved)) {
        cli_abort(c(
          "Stan include {.val {include_name}} could not be resolved while computing the compile cache key.",
          "i" = "Checked {.file {dirname(file_path)}} and the configured include paths."
        ), call = call)
      }
      add_file(resolved)
    }

    invisible(NULL)
  }

  add_file(stan_file)

  hash(fingerprint)
}


#' Invoke rstan::stan_model (internal seam for testing)
#' @noRd
.invoke_rstan_stan_model <- function(stan_file, include_path) {
  rstan::stan_model(
    file = stan_file,
    isystem = include_path,
    auto_write = FALSE,
    verbose = FALSE
  )
}

#' Save a compiled rstan model to disk atomically (best-effort)
#' @noRd
.save_rstan_cache_atomic <- function(model, cache_dir, cache_key, rds_file) {
  tmp_file <- NULL
  on.exit({
    if (!is.null(tmp_file) && file.exists(tmp_file)) {
      tryCatch(unlink(tmp_file), error = \(e) NULL)
    }
  }, add = TRUE)

  tryCatch({
    if (!dir.exists(cache_dir)) {
      dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
    }
    tmp_file <- tempfile(
      pattern = paste0(cache_key, "_"),
      tmpdir = cache_dir,
      fileext = ".tmp"
    )
    suppressWarnings(saveRDS(model, file = tmp_file))
    suppressWarnings(file.rename(tmp_file, rds_file))
  }, error = \(e) FALSE)
}

#' Scope rstan within-chain thread settings while preserving session state
#' @noRd
.with_rstan_threads <- function(threads_per_chain, expr) {
  if (is.null(threads_per_chain) || threads_per_chain <= 1L ||
      !requireNamespace("rstan", quietly = TRUE)) {
    return(force(expr))
  }

  old_env <- Sys.getenv("STAN_NUM_THREADS", unset = NA_character_)
  old_opt <- tryCatch(rstan::rstan_options("threads_per_chain"), error = \(e) 1L)
  on.exit({
    if (is.numeric(old_opt) && length(old_opt) == 1L &&
        is.finite(old_opt) && old_opt >= 1L) {
      tryCatch(
        rstan::rstan_options(threads_per_chain = as.integer(old_opt)),
        error = \(e) NULL
      )
    }
    if (is.na(old_env)) {
      Sys.unsetenv("STAN_NUM_THREADS")
    } else {
      Sys.setenv(STAN_NUM_THREADS = old_env)
    }
  }, add = TRUE)

  n_threads <- as.integer(threads_per_chain)
  rstan::rstan_options(threads_per_chain = n_threads)
  Sys.setenv(STAN_NUM_THREADS = as.character(n_threads))

  force(expr)
}

#' @noRd
.compile_rstan <- function(stan_file, include_path, cache_dir, stan_hash,
                           force_recompile, quiet,
                           stan_threads = FALSE,
                           threads_per_chain = NULL) {
  # rstan::stanc() emits #define RSTAN_THREADING and init_threadpool_tbb() only
  # when rstan_options("threads_per_chain") > 1L at compile time, and
  # init_threadpool_tbb() initializes a static tbb::global_control from
  # STAN_NUM_THREADS at dyn.load() (@mk_cppmodule) time.
  cache_key <- .rstan_cache_key(stan_hash, stan_threads = stan_threads)
  mem_key <- .rstan_mem_key(cache_dir, cache_key)
  rds_file <- .rstan_cache_path(cache_dir, cache_key)
  compile_threads <- if (isTRUE(stan_threads)) {
    max(2L, as.integer(threads_per_chain %||% 2L))
  } else {
    NULL
  }

  if (!force_recompile && exists(mem_key, envir = .rstan_model_cache, inherits = FALSE)) {
    cached_mem <- get(mem_key, envir = .rstan_model_cache, inherits = FALSE)
    if (!file.exists(rds_file)) {
      .save_rstan_cache_atomic(cached_mem, cache_dir, cache_key, rds_file)
    }
    .compile_cache_state$last_hit <- TRUE
    return(cached_mem)
  }

  if (!force_recompile && file.exists(rds_file)) {
    cached_model <- tryCatch(
      suppressWarnings(readRDS(rds_file)),
      error = \(e) NULL
    )
    if (inherits(cached_model, "stanmodel")) {
      dso_ok <- if (isS4(cached_model)) {
        tryCatch({
          .with_rstan_threads(
            compile_threads,
            suppressWarnings(cached_model@mk_cppmodule(cached_model))
          )
          TRUE
        }, error = function(e) FALSE)
      } else {
        TRUE
      }
      if (dso_ok) {
        assign(mem_key, cached_model, envir = .rstan_model_cache)
        .compile_cache_state$last_hit <- TRUE
        return(cached_model)
      }
    }
    tryCatch(unlink(rds_file), error = \(e) NULL)
  }

  .compile_cache_state$last_hit <- FALSE
  compile_call <- function() {
    .with_rstan_threads(compile_threads, .invoke_rstan_stan_model(stan_file, include_path))
  }
  model <- if (isTRUE(quiet)) suppressMessages(compile_call()) else compile_call()

  assign(mem_key, model, envir = .rstan_model_cache)
  .save_rstan_cache_atomic(model, cache_dir, cache_key, rds_file)

  model
}


#' Atomically place a freshly compiled CmdStan executable at exe_file
#' @noRd
.install_cmdstanr_exe_atomic <- function(built_exe, exe_file) {
  cache_dir <- dirname(exe_file)
  if (!dir.exists(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  }
  hash_prefix <- sub("_.*$", "", basename(exe_file))
  tmp_exe <- tempfile(
    pattern = paste0(hash_prefix, "_"),
    tmpdir = cache_dir,
    fileext = ".tmp"
  )
  on.exit({
    if (file.exists(tmp_exe)) {
      tryCatch(unlink(tmp_exe), error = \(e) NULL)
    }
  }, add = TRUE)

  if (!file.copy(built_exe, tmp_exe, overwrite = TRUE, copy.mode = TRUE)) {
    cli_abort("Failed to copy compiled CmdStan executable to {.file {exe_file}}.")
  }
  if (.Platform$OS.type != "windows") {
    tryCatch(Sys.chmod(tmp_exe, mode = "0755"), error = \(e) NULL)
  }
  if (!file.rename(tmp_exe, exe_file)) {
    if (!file.copy(tmp_exe, exe_file, overwrite = TRUE, copy.mode = TRUE)) {
      cli_abort("Failed to install compiled CmdStan executable at {.file {exe_file}}.")
    }
  }
  invisible(exe_file)
}


#' Invoke cmdstanr::cmdstan_model (internal seam for testing)
#' @noRd
.invoke_cmdstanr_model <- function(stan_file, exe_file, include_path,
                                   force_recompile, quiet,
                                   stan_threads = FALSE) {
  # cmdstanr >= 1.0.0 forbids passing both stan_file and exe_file to
  # cmdstan_model(). Reuse an existing cached executable via exe_file alone,
  # or build into a temporary directory with compile_stan_file() and place the
  # binary at exe_file.
  if ("compile_stan_file" %in% getNamespaceExports("cmdstanr")) {
    if (!isTRUE(force_recompile) && file.exists(exe_file)) {
      adopted <- tryCatch(
        cmdstanr::cmdstan_model(exe_file = exe_file),
        error = \(e) NULL
      )
      if (!is.null(adopted)) {
        return(adopted)
      }
      tryCatch(unlink(exe_file), error = \(e) NULL)
      .compile_cache_state$last_hit <- FALSE
    }

    build_dir <- tempfile("dcvar-cmdstan-build-")
    dir.create(build_dir, recursive = TRUE, showWarnings = FALSE)
    on.exit(unlink(build_dir, recursive = TRUE), add = TRUE)

    cpp_options <- if (isTRUE(stan_threads)) list(stan_threads = TRUE) else NULL
    compile_fn <- getExportedValue("cmdstanr", "compile_stan_file")
    built_exe <- compile_fn(
      stan_file = stan_file,
      dir = build_dir,
      include_paths = include_path,
      cpp_options = cpp_options,
      force_recompile = TRUE,
      quiet = quiet
    )
    .install_cmdstanr_exe_atomic(built_exe, exe_file)
    return(cmdstanr::cmdstan_model(exe_file = exe_file))
  }

  cpp_options <- if (isTRUE(stan_threads)) list(stan_threads = TRUE) else list()
  cmdstanr::cmdstan_model(
    stan_file = stan_file,
    exe_file = exe_file,
    include_paths = include_path,
    cpp_options = cpp_options,
    force_recompile = force_recompile,
    quiet = quiet
  )
}


#' @noRd
.compile_cmdstanr <- function(stan_file, include_path, cache_dir, stan_hash,
                              force_recompile, quiet,
                              stan_threads = FALSE,
                              call = caller_env()) {
  .resolve_backend("cmdstanr", call = call)

  if (!dir.exists(cache_dir)) {
    dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
  }

  cache_key <- .cmdstanr_cache_key(stan_hash, stan_threads = stan_threads)
  exe_file <- .compiled_exe_path(cache_dir, cache_key)
  was_cached <- !force_recompile && file.exists(exe_file)
  if (was_cached && file.exists(stan_file) &&
      isTRUE(file.mtime(exe_file) < file.mtime(stan_file))) {
    tryCatch(Sys.setFileTime(exe_file, Sys.time()), error = \(e) FALSE)
  }
  .compile_cache_state$last_hit <- was_cached

  if (isTRUE(stan_threads)) {
    .invoke_cmdstanr_model(
      stan_file = stan_file,
      exe_file = exe_file,
      include_path = include_path,
      force_recompile = force_recompile,
      quiet = quiet,
      stan_threads = TRUE
    )
  } else {
    .invoke_cmdstanr_model(
      stan_file = stan_file,
      exe_file = exe_file,
      include_path = include_path,
      force_recompile = force_recompile,
      quiet = quiet
    )
  }
}


# -- Sampling -----------------------------------------------------------------

#' Run MCMC sampling via the resolved backend
#'
#' @param compiled_model A compiled model object.
#' @param stan_data Named list of data for Stan.
#' @param backend Character: `"rstan"` or `"cmdstanr"`.
#' @param chains,iter_warmup,iter_sampling,adapt_delta,max_treedepth
#'   Standard sampler arguments.
#' @param seed Random seed (or `NULL`).
#' @param cores Number of parallel chains.
#' @param init Init specification (function or list).
#' @param refresh Print frequency.
#' @param ... Additional backend-specific arguments.
#' @param threads_per_chain Optional integer thread count per chain.
#' @return A fitted model object (class depends on backend).
#' @noRd
.sample_model <- function(compiled_model, stan_data, backend,
                          chains, iter_warmup, iter_sampling,
                          adapt_delta, max_treedepth,
                          seed, cores, init, refresh, ...,
                          threads_per_chain = NULL) {
  init <- .seeded_chain_inits(init, chains, seed)
  effective_threads <- if (!is.null(threads_per_chain) && threads_per_chain > 1L) {
    as.integer(threads_per_chain)
  } else {
    NULL
  }
  switch(backend,
    rstan = .sample_rstan(compiled_model, stan_data,
                          chains, iter_warmup, iter_sampling,
                          adapt_delta, max_treedepth,
                          seed, cores, init, refresh, ...,
                          threads_per_chain = effective_threads),
    cmdstanr = .sample_cmdstanr(compiled_model, stan_data,
                                chains, iter_warmup, iter_sampling,
                                adapt_delta, max_treedepth,
                                seed, cores, init, refresh, ...,
                                threads_per_chain = effective_threads)
  )
}


#' Materialize per-chain initial values under a deterministic RNG
#'
#' The default init closures draw starting values with `rnorm()`/`runif()`.
#' When `seed` is supplied, evaluate the init function once per chain under
#' `set.seed(seed + chain)` on a temporarily swapped RNG state so the caller's
#' RNG stream is left untouched.
#' @noRd
.seeded_chain_inits <- function(init, chains, seed) {
  if (!is.function(init) || is.null(seed)) {
    return(init)
  }

  has_chain_arg <- "chain_id" %in% names(formals(init))
  .with_preserved_rng({
    lapply(seq_len(chains), function(chain) {
      # Derive the per-chain seed in double arithmetic and wrap so seeds near
      # .Machine$integer.max do not overflow integer addition.
      set.seed((as.numeric(seed) + chain) %% .Machine$integer.max)
      if (has_chain_arg) init(chain_id = chain) else init()
    })
  })
}


#' @noRd
.sample_rstan <- function(compiled_model, stan_data,
                          chains, iter_warmup, iter_sampling,
                          adapt_delta, max_treedepth,
                          seed, cores, init, refresh, ...,
                          threads_per_chain = NULL) {
  run_sampling <- function(effective_seed) {
    .with_rstan_threads(threads_per_chain, {
      rstan::sampling(
        object = compiled_model,
        data = stan_data,
        chains = chains,
        warmup = iter_warmup,
        iter = iter_warmup + iter_sampling,
        control = list(adapt_delta = adapt_delta, max_treedepth = max_treedepth),
        seed = effective_seed,
        cores = cores,
        init = init,
        refresh = refresh,
        ...
      )
    })
  }

  if (is.null(seed)) {
    effective_seed <- sample.int(.Machine$integer.max, 1L)
    return(run_sampling(effective_seed))
  }

  # rstan::sampling() draws internal chain permutations from R's global RNG.
  # Guard .Random.seed when an explicit seed is supplied so rstan matches
  # cmdstanr in leaving the caller's RNG stream untouched.
  .with_preserved_rng({
    set.seed(as.integer(seed))
    run_sampling(as.integer(seed))
  })
}


#' @noRd
.sample_cmdstanr <- function(compiled_model, stan_data,
                             chains, iter_warmup, iter_sampling,
                             adapt_delta, max_treedepth,
                             seed, cores, init, refresh, ...,
                             threads_per_chain = NULL) {
  sample_args <- list(
    data = stan_data,
    chains = chains,
    iter_warmup = iter_warmup,
    iter_sampling = iter_sampling,
    adapt_delta = adapt_delta,
    max_treedepth = max_treedepth,
    seed = seed,
    parallel_chains = cores,
    init = init,
    refresh = refresh,
    ...
  )
  if (!is.null(threads_per_chain) && threads_per_chain > 1L) {
    sample_args$threads_per_chain <- as.integer(threads_per_chain)
  }
  fit <- do.call(compiled_model$sample, sample_args)

  # Eagerly read the posterior into the R6 object so serialized fits survive
  # after the session tempdir is cleaned up.
  invisible(fit$draws())
  tryCatch(invisible(fit$sampler_diagnostics()), error = \(e) NULL)
  tryCatch(invisible(fit$init()), error = \(e) NULL)

  fit
}


# -- Post-fit extraction ------------------------------------------------------

#' Internal: validate that a fitted model exposes required Stan outputs
#' @noRd
.validate_required_stan_outputs <- function(draws, required = NULL,
                                            required_type = c("exact", "pattern"),
                                            context = "This method",
                                            output_type = "Stan output",
                                            call = caller_env()) {
  if (is.null(required) || length(required) == 0L) {
    return(invisible(TRUE))
  }

  required_type <- arg_match(required_type, values = c("exact", "pattern"), error_call = call)
  vars <- posterior::variables(draws)

  missing <- switch(required_type,
    exact = setdiff(required, vars),
    pattern = required[!vapply(required, \(pattern) any(grepl(pattern, vars)), logical(1))]
  )

  if (length(missing) > 0L) {
    output_label <- switch(output_type,
      "generated quantity" = "generated quantities",
      "generated quantities" = "generated quantities",
      "parameter group" = "parameter groups",
      "parameter" = "parameters",
      "parameters" = "parameters",
      "Stan output" = "Stan output",
      output_type
    )

    cli_abort(c(
      "{context} requires Stan output that is not present in the fitted model.",
      "i" = "Missing {output_label}: {.val {missing}}.",
      "i" = "Custom Stan files must preserve the expected parameter and generated-quantity names."
    ), call = call)
  }

  invisible(TRUE)
}


#' Extract posterior draws in a `posterior`-compatible format
#'
#' @param fit Raw backend fit object.
#' @param variables Character vector of parameter names, or `NULL` for all.
#' @param format One of `"draws_array"`, `"draws_matrix"`, `"draws_df"`.
#' @param backend Character: `"rstan"` or `"cmdstanr"`.
#' @param required Character vector of variable names (or patterns) that must be
#'   present in the draws, passed to `.validate_required_stan_outputs()`; `NULL`
#'   skips the check.
#' @param required_type Either `"exact"` (match `required` as literal variable
#'   names) or `"pattern"` (match as regular expressions).
#' @param context,output_type Message-customisation strings used to build a
#'   clear error when a `required` output is missing.
#' @param call Caller environment for error reporting.
#' @return A `posterior::draws_*` object.
#' @noRd
.fit_draws <- function(fit, variables = NULL,
                       format = "draws_array", backend,
                       required = NULL,
                       required_type = c("exact", "pattern"),
                       context = "This method",
                       output_type = "Stan output",
                       call = caller_env()) {
  required_type <- arg_match(required_type, values = c("exact", "pattern"), error_call = call)

  if (backend == "cmdstanr" && is.null(required) && !is.null(variables)) {
    d <- tryCatch(
      fit$draws(variables = variables, format = "draws_array"),
      error = function(e) {
        cli_abort(c(
          "Stan output required by this method is missing from the fitted model.",
          "i" = "Requested variable{?s}: {.val {variables}}.",
          "i" = "Custom Stan files must preserve the expected parameter and generated-quantity names.",
          "x" = conditionMessage(e)
        ), call = call)
      }
    )
  } else {
    d <- if (backend == "cmdstanr") {
      fit$draws(format = "draws_array")
    } else {
      posterior::as_draws_array(fit)
    }

    .validate_required_stan_outputs(
      d,
      required = required,
      required_type = required_type,
      context = context,
      output_type = output_type,
      call = call
    )

    if (!is.null(variables)) {
      d <- tryCatch(
        posterior::subset_draws(d, variable = variables),
        error = function(e) {
          cli_abort(c(
            "Stan output required by this method is missing from the fitted model.",
            "i" = "Requested variable{?s}: {.val {variables}}.",
            "i" = "Custom Stan files must preserve the expected parameter and generated-quantity names.",
            "x" = conditionMessage(e)
          ), call = call)
        }
      )
    }
  }

  switch(format,
    draws_array = d,
    draws_matrix = posterior::as_draws_matrix(d),
    draws_df = posterior::as_draws_df(d),
    d
  )
}


#' Internal: assign stable names to common summary functions
#' @noRd
.normalize_summary_dots <- function(dots) {
  if (length(dots) == 0L) {
    return(dots)
  }

  dot_names <- names(dots)
  if (is.null(dot_names)) {
    dot_names <- rep("", length(dots))
  }

  for (i in seq_along(dots)) {
    if (nzchar(dot_names[[i]])) {
      next
    }

    dot_i <- dots[[i]]
    if (!is.function(dot_i)) {
      next
    }

    if (identical(dot_i, base::mean)) {
      dot_names[[i]] <- "mean"
    } else if (identical(dot_i, stats::sd)) {
      dot_names[[i]] <- "sd"
    } else if (identical(dot_i, posterior::rhat)) {
      dot_names[[i]] <- "rhat"
    } else if (identical(dot_i, posterior::ess_bulk)) {
      dot_names[[i]] <- "ess_bulk"
    } else if (identical(dot_i, posterior::ess_tail)) {
      dot_names[[i]] <- "ess_tail"
    }
  }

  names(dots) <- dot_names
  dots
}


#' Summarise posterior draws
#'
#' When called without extra summary functions in `...`, returns the standard
#' summary (mean, sd, q2.5, q97.5, rhat, ess_bulk, ess_tail). When `...`
#' contains summary functions they are forwarded to [posterior::summarise_draws()].
#'
#' @param fit Raw backend fit object.
#' @param variables Character vector or `NULL`.
#' @param backend Character.
#' @param ... Optional summary functions forwarded to [posterior::summarise_draws()],
#'   plus optional reserved validation arguments (`required`, `required_type`,
#'   `context`, `output_type`).
#' @return A tibble.
#' @noRd
.fit_summary <- function(fit, variables = NULL, backend, ...) {
  dots <- list(...)
  required <- dots$required %||% NULL
  required_type <- dots$required_type %||% "exact"
  context <- dots$context %||% "This method"
  output_type <- dots$output_type %||% "Stan output"
  call <- dots$call %||% caller_env()

  d <- .fit_draws(
    fit,
    variables = variables,
    format = "draws_array",
    backend = backend,
    required = required,
    required_type = required_type,
    context = context,
    output_type = output_type,
    call = call
  )

  dots[c("required", "required_type", "context", "output_type", "call")] <- NULL
  if (length(dots) > 0L) {
    dots <- .normalize_summary_dots(dots)
    suppressWarnings(do.call(posterior::summarise_draws, c(list(d), dots)))
  } else {
    suppressWarnings(
      posterior::summarise_draws(
        d,
        mean = mean,
        sd = stats::sd,
        ~posterior::quantile2(.x, probs = c(0.025, 0.975)),
        rhat = posterior::rhat,
        ess_bulk = posterior::ess_bulk,
        ess_tail = posterior::ess_tail
      )
    )
  }
}


#' Fast posterior-mean summary without convergence diagnostic overhead
#'
#' Used by `coef()`, `pit_values()`, and point-estimate extractors that only
#' require `variable` and `mean`, avoiding expensive Rhat/ESS computations
#' across generated quantities and latent trajectories.
#' @noRd
.fit_means <- function(fit, variables = NULL, backend,
                       required = NULL,
                       required_type = c("exact", "pattern"),
                       context = "This method",
                       output_type = "Stan output",
                       call = caller_env()) {
  d <- .fit_draws(
    fit,
    variables = variables,
    format = "draws_matrix",
    backend = backend,
    required = required,
    required_type = required_type,
    context = context,
    output_type = output_type,
    call = call
  )
  data.frame(
    variable = colnames(d),
    mean = unname(colMeans(d)),
    stringsAsFactors = FALSE
  )
}


#' Extract sampler diagnostics as a 3-D array
#'
#' Returns an array with dimensions `[iteration, chain, parameter]`.
#'
#' @param fit Raw backend fit object.
#' @param backend Character.
#' @return A 3-D numeric array.
#' @noRd
.fit_sampler_diagnostics <- function(fit, backend) {
  if (backend == "cmdstanr") {
    return(fit$sampler_diagnostics())
  }

  if (inherits(fit, "draws")) {
    return(array(
      numeric(0),
      dim = c(0L, 0L, 0L),
      dimnames = list(NULL, NULL, character())
    ))
  }

  sampler_params <- rstan::get_sampler_params(fit, inc_warmup = FALSE)
  n_chains <- length(sampler_params)
  if (n_chains == 0L) return(array(numeric(0), dim = c(0L, 0L, 0L)))

  n_iter <- nrow(sampler_params[[1L]])
  param_names <- colnames(sampler_params[[1L]])

  result <- array(NA_real_,
                  dim = c(n_iter, n_chains, length(param_names)),
                  dimnames = list(NULL, NULL, param_names))
  for (ch in seq_len(n_chains)) {
    result[, ch, ] <- as.matrix(sampler_params[[ch]])
  }
  result
}


#' Summarise divergences and treedepth issues
#'
#' @param fit Raw backend fit object.
#' @param backend Character.
#' @return A named list with `num_divergent` and `num_max_treedepth`.
#' @noRd
.fit_diagnostic_summary <- function(fit, backend) {
  if (backend == "cmdstanr") {
    return(fit$diagnostic_summary(quiet = TRUE))
  }

  if (inherits(fit, "draws")) {
    return(list(num_divergent = NA_integer_, num_max_treedepth = NA_integer_))
  }

  sampler_diags <- .fit_sampler_diagnostics(fit, "rstan")
  diag_names <- dimnames(sampler_diags)[[3L]]

  num_divergent <- 0L
  if ("divergent__" %in% diag_names) {
    num_divergent <- sum(sampler_diags[, , "divergent__"])
  }

  num_max_treedepth <- 0L
  if ("treedepth__" %in% diag_names) {
    max_td <- tryCatch(
      as.numeric(fit@stan_args[[1L]]$control$max_treedepth),
      error = \(e) 10
    )
    if (length(max_td) != 1L || is.na(max_td)) max_td <- 10
    num_max_treedepth <- sum(sampler_diags[, , "treedepth__"] >= max_td)
  }

  list(
    num_divergent = as.integer(num_divergent),
    num_max_treedepth = as.integer(num_max_treedepth)
  )
}


# -- Within-chain threading helpers -------------------------------------------

#' Validate and normalize within-chain parallelization arguments
#' @noRd
.resolve_threading_args <- function(threads_per_chain = NULL,
                                    grainsize = NULL,
                                    call = caller_env()) {
  if (!is.null(threads_per_chain)) {
    threads_per_chain <- .validate_integer_scalar(
      threads_per_chain, "threads_per_chain", min_val = 1L, call = call
    )
  }
  if (!is.null(grainsize)) {
    grainsize <- .validate_integer_scalar(
      grainsize, "grainsize", min_val = 1L, call = call
    )
  }

  use_threads <- !is.null(threads_per_chain) && threads_per_chain > 1L
  if (!use_threads && !is.null(grainsize)) {
    cli_warn(
      "{.arg grainsize} is ignored unless {.arg threads_per_chain} > 1."
    )
  }

  list(
    threads_per_chain = threads_per_chain,
    use_threads = use_threads,
    grainsize = if (use_threads) as.integer(grainsize %||% 1L) else 0L
  )
}


#' Shared execution pipeline with optional within-chain threading (`reduce_sum`)
#'
#' Mirrors `.execute_stan_fit()` while forwarding `stan_threads` and
#' `threads_per_chain` to `.compile_model_backend()` and `.sample_model()`.
#' @noRd
.execute_threaded_stan_fit <- function(stan_file, stan_data, backend,
                                       chains, iter_warmup, iter_sampling,
                                       adapt_delta, max_treedepth,
                                       seed, cores, init, default_init_fn,
                                       refresh,
                                       threads_per_chain = NULL,
                                       stan_threads = FALSE,
                                       ..., call = caller_env()) {
  cores <- .normalize_cores(cores, chains, call = call)
  compiled <- if (isTRUE(stan_threads)) {
    .compile_model_backend(
      stan_file = stan_file,
      backend = backend,
      quiet = identical(as.integer(refresh), 0L),
      stan_threads = TRUE,
      threads_per_chain = threads_per_chain,
      call = call
    )
  } else {
    .compile_model_backend(
      stan_file = stan_file,
      backend = backend,
      quiet = identical(as.integer(refresh), 0L),
      call = call
    )
  }

  if (is.null(init)) {
    init <- default_init_fn
  }

  sample_call_args <- list(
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
  if (isTRUE(stan_threads)) {
    sample_call_args$threads_per_chain <- threads_per_chain
  }
  fit <- do.call(.sample_model, sample_call_args)

  meta <- list(
    chains = as.integer(chains),
    iter_warmup = as.integer(iter_warmup),
    iter_sampling = as.integer(iter_sampling),
    adapt_delta = adapt_delta,
    max_treedepth = as.integer(max_treedepth),
    seed = if (is.null(seed)) NULL else as.integer(seed),
    threads_per_chain = if (is.null(threads_per_chain)) 1L else as.integer(threads_per_chain),
    grainsize = as.integer(stan_data$grainsize %||% 0L)
  )

  list(fit = fit, meta = meta)
}
