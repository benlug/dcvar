# ============================================================================
# Tests for within-chain parallelization (`reduce_sum` / `threads_per_chain`)
# across dcvar_multilevel() and dcvar_causal_sem()
# ============================================================================

# -- Fast unit tests (always run, no C++ compilation) -------------------------

test_that(".resolve_threading_args() validates inputs and resolves grainsize", {
  # Defaults: single-threaded, grainsize = 0L (bypasses reduce_sum task slicing)
  res_null <- .resolve_threading_args(NULL, NULL)
  expect_null(res_null$threads_per_chain)
  expect_false(res_null$use_threads)
  expect_identical(res_null$grainsize, 0L)

  res_one <- .resolve_threading_args(1, NULL)
  expect_identical(res_one$threads_per_chain, 1L)
  expect_false(res_one$use_threads)
  expect_identical(res_one$grainsize, 0L)

  # Multi-threaded: defaults grainsize to 1L (TBB adaptive auto-partitioning)
  res_two <- .resolve_threading_args(2, NULL)
  expect_identical(res_two$threads_per_chain, 2L)
  expect_true(res_two$use_threads)
  expect_identical(res_two$grainsize, 1L)

  res_custom <- .resolve_threading_args(4, 12)
  expect_identical(res_custom$threads_per_chain, 4L)
  expect_true(res_custom$use_threads)
  expect_identical(res_custom$grainsize, 12L)

  # Warn and ignore grainsize when threads_per_chain is NULL or 1
  expect_warning(
    ignored_null <- .resolve_threading_args(NULL, 8),
    "grainsize.*ignored"
  )
  expect_identical(ignored_null$grainsize, 0L)

  expect_warning(
    ignored_one <- .resolve_threading_args(1, 8),
    "grainsize.*ignored"
  )
  expect_identical(ignored_one$grainsize, 0L)

  # Invalid inputs rejected
  for (bad in list(0, -2, 1.5, NA_real_, Inf, TRUE, "2", c(2, 4))) {
    expect_error(.resolve_threading_args(bad, NULL), "threads_per_chain")
    expect_error(.resolve_threading_args(2, bad), "grainsize")
  }
})

test_that("cache keys isolate threaded vs non-threaded artifacts across backends", {
  fake_hash <- "0123456789abcdef0123456789abcdef"

  # rstan cache keys
  rk_default <- .rstan_cache_key(fake_hash)
  rk_false <- .rstan_cache_key(fake_hash, stan_threads = FALSE)
  rk_true <- .rstan_cache_key(fake_hash, stan_threads = TRUE)
  expect_identical(rk_default, rk_false)
  expect_false(identical(rk_false, rk_true))
  expect_match(rk_true, "^[0-9a-f]{32}$")

  # cmdstanr cache keys
  ck_default <- .cmdstanr_cache_key(fake_hash, cmdstan_ver = "2.38.0")
  ck_false <- .cmdstanr_cache_key(fake_hash, cmdstan_ver = "2.38.0", stan_threads = FALSE)
  ck_true <- .cmdstanr_cache_key(fake_hash, cmdstan_ver = "2.38.0", stan_threads = TRUE)
  expect_identical(ck_default, "0123456789abcdef0123456789abcdef_cmdstanr_2.38.0")
  expect_identical(ck_default, ck_false)
  expect_identical(ck_true, "0123456789abcdef0123456789abcdef_cmdstanr_2.38.0_threads")

  # dcvar_clear_cache() recognizes threaded cmdstanr binaries as valid cache files
  tmp_dir <- tempfile("dcvar-thread-cache-clean-")
  dir.create(tmp_dir)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  f_unix <- file.path(tmp_dir, ck_true)
  f_win <- file.path(tmp_dir, paste0(ck_true, ".exe"))
  f_rds <- .rstan_cache_path(tmp_dir, rk_true)
  for (f in c(f_unix, f_win, f_rds)) writeLines("bin", f)

  expect_equal(.is_dcvar_cache_file(c(f_unix, f_win, f_rds)), c(TRUE, TRUE, TRUE))
  removed <- dcvar_clear_cache(tmp_dir, memory = FALSE)
  expect_length(removed, 3L)
  expect_false(any(file.exists(c(f_unix, f_win, f_rds))))
})

test_that(".with_rstan_threads() scopes and restores rstan_options and STAN_NUM_THREADS", {
  old_env <- Sys.getenv("STAN_NUM_THREADS", unset = NA_character_)
  old_opt <- rstan::rstan_options("threads_per_chain")
  on.exit({
    rstan::rstan_options(threads_per_chain = old_opt)
    if (is.na(old_env)) {
      Sys.unsetenv("STAN_NUM_THREADS")
    } else {
      Sys.setenv(STAN_NUM_THREADS = old_env)
    }
  }, add = TRUE)

  # Case 1: STAN_NUM_THREADS initially unset -> restored to unset even after error
  Sys.unsetenv("STAN_NUM_THREADS")
  rstan::rstan_options(threads_per_chain = 1L)
  Sys.unsetenv("STAN_NUM_THREADS")

  observed <- .with_rstan_threads(3L, {
    list(
      opt = rstan::rstan_options("threads_per_chain"),
      env = Sys.getenv("STAN_NUM_THREADS", unset = NA_character_)
    )
  })
  expect_identical(observed$opt, 3L)
  expect_identical(observed$env, "3")
  expect_identical(rstan::rstan_options("threads_per_chain"), 1L)
  expect_true(is.na(Sys.getenv("STAN_NUM_THREADS", unset = NA_character_)))

  expect_error(
    .with_rstan_threads(4L, stop("boom")),
    "boom"
  )
  expect_identical(rstan::rstan_options("threads_per_chain"), 1L)
  expect_true(is.na(Sys.getenv("STAN_NUM_THREADS", unset = NA_character_)))

  # Case 2: Pre-existing custom STAN_NUM_THREADS and rstan_options are preserved
  rstan::rstan_options(threads_per_chain = 2L)
  Sys.setenv(STAN_NUM_THREADS = "5")
  .with_rstan_threads(6L, {
    expect_identical(rstan::rstan_options("threads_per_chain"), 6L)
    expect_identical(Sys.getenv("STAN_NUM_THREADS"), "6")
  })
  expect_identical(rstan::rstan_options("threads_per_chain"), 2L)
  expect_identical(Sys.getenv("STAN_NUM_THREADS"), "5")
})

test_that("dcvar_multilevel() and dcvar_causal_sem() plumb threading args cleanly (mocked)", {
  # 1. Causal SEM plumbing
  sim_c <- simulate_dcvar_causal_sem(n = c(12, 12), model = "latent_covariate", seed = 88)
  prep_c <- do.call(prepare_causal_sem_data, sim_c$args)
  expect_identical(prep_c$stan_data$grainsize, 0L)

  fake_causal <- function() {
    n <- 20L
    chains <- 2L
    fields <- list(
      "alpha[1]" = matrix(rnorm(n * chains, 0, 0.1), n, chains),
      "alpha[2]" = matrix(rnorm(n * chains, 0.2, 0.1), n, chains),
      "beta[1]" = matrix(rnorm(n * chains, 0.3, 0.1), n, chains),
      "beta[2]" = matrix(rnorm(n * chains, 0.4, 0.1), n, chains),
      "mu_v[1]" = matrix(0, n, chains),
      "mu_v[2]" = matrix(rnorm(n * chains, 0.1, 0.1), n, chains),
      "mu_v_treated" = matrix(rnorm(n * chains, 0.1, 0.1), n, chains),
      "sigma_v[1]" = matrix(runif(n * chains, 0.8, 1.2), n, chains),
      "sigma_v[2]" = matrix(runif(n * chains, 0.8, 1.2), n, chains),
      "sigma_y[1]" = matrix(runif(n * chains, 0.8, 1.2), n, chains),
      "sigma_y[2]" = matrix(runif(n * chains, 0.8, 1.2), n, chains),
      "lambda_free[1]" = matrix(rnorm(n * chains, 1, 0.1), n, chains),
      "lambda_free[2]" = matrix(rnorm(n * chains, 1, 0.1), n, chains),
      "item_sd_treated[1]" = matrix(runif(n * chains, 0.8, 1.2), n, chains),
      "item_sd_treated[2]" = matrix(runif(n * chains, 0.8, 1.2), n, chains),
      "item_sd_treated[3]" = matrix(runif(n * chains, 0.8, 1.2), n, chains),
      "threshold_1[1]" = matrix(rnorm(n * chains, -0.5, 0.05), n, chains),
      "threshold_1[2]" = matrix(rnorm(n * chains, 0.5, 0.05), n, chains),
      "threshold_2[1]" = matrix(rnorm(n * chains, -0.5, 0.05), n, chains),
      "threshold_2[2]" = matrix(rnorm(n * chains, 0.5, 0.05), n, chains),
      "threshold_3[1]" = matrix(rnorm(n * chains, -0.5, 0.05), n, chains),
      "threshold_3[2]" = matrix(rnorm(n * chains, 0.5, 0.05), n, chains)
    )
    for (i in seq_len(24L)) {
      fields[[paste0("latent_raw[", i, "]")]] <- matrix(rnorm(n * chains), n, chains)
    }
    arr <- array(unlist(fields, use.names = FALSE), c(n, chains, length(fields)),
                 dimnames = list(NULL, NULL, names(fields)))
    posterior::as_draws_array(arr)
  }
  mock_draws_c <- fake_causal()
  mock_cmdstan_fit <- list(
    draws = function(variables = NULL, format = "draws_array") {
      if (is.null(variables)) mock_draws_c else posterior::subset_draws(mock_draws_c, variable = variables)
    },
    sampler_diagnostics = function() {
      array(0, dim = c(20L, 2L, 0L), dimnames = list(NULL, NULL, character()))
    },
    diagnostic_summary = function(quiet = TRUE) {
      list(num_divergent = 0L, num_max_treedepth = 0L)
    }
  )

  seen_compile <- list()
  seen_sample <- list()
  testthat::local_mocked_bindings(
    .resolve_backend = function(backend, ...) if (identical(backend, "auto")) "rstan" else backend,
    .compile_model_backend = function(stan_file, backend, ..., stan_threads = FALSE, threads_per_chain = NULL) {
      seen_compile <<- list(stan_file = stan_file, backend = backend,
                            stan_threads = stan_threads, threads_per_chain = threads_per_chain)
      structure(list(), class = "stanmodel")
    },
    .sample_model = function(compiled_model, stan_data, backend, ..., threads_per_chain = NULL) {
      seen_sample <<- list(stan_data = stan_data, backend = backend,
                           threads_per_chain = threads_per_chain)
      if (identical(backend, "cmdstanr")) mock_cmdstan_fit else mock_draws_c
    },
    .fit_diagnostic_summary = function(fit, backend) list(num_divergent = 0L, num_max_treedepth = 0L),
    .report_sampling_outcome = function(...) invisible(NULL),
    .package = "dcvar"
  )

  # Single-threaded causal SEM
  fit_c1 <- suppressWarnings(do.call(dcvar_causal_sem, c(sim_c$args, list(
    backend = "rstan", chains = 2, refresh = 0
  ))))
  expect_false(seen_compile$stan_threads)
  expect_null(seen_sample$threads_per_chain)
  expect_identical(seen_sample$stan_data$grainsize, 0L)
  expect_identical(fit_c1$sampling$threads_per_chain, 1L)
  expect_identical(fit_c1$sampling$grainsize, 0L)

  # Multi-threaded causal SEM with custom grainsize
  fit_c2 <- suppressWarnings(do.call(dcvar_causal_sem, c(sim_c$args, list(
    backend = "cmdstanr", chains = 2, threads_per_chain = 3, grainsize = 6, refresh = 0
  ))))
  expect_true(seen_compile$stan_threads)
  expect_identical(seen_compile$threads_per_chain, 3L)
  expect_identical(seen_sample$threads_per_chain, 3L)
  expect_identical(seen_sample$stan_data$grainsize, 6L)
  expect_identical(fit_c2$stan_data$grainsize, 0L)
  expect_identical(fit_c2$sampling$threads_per_chain, 3L)
  expect_identical(fit_c2$sampling$grainsize, 6L)

  # 2. Multilevel plumbing (classic + TV)
  sim_ml <- simulate_dcvar_multilevel(N = 4, n_time = 6, seed = 91)
  fit_ml1 <- dcvar_multilevel(
    sim_ml$data, vars = c("y1", "y2"),
    chains = 2, iter_warmup = 10, iter_sampling = 10, refresh = 0
  )
  expect_false(seen_compile$stan_threads)
  expect_identical(seen_sample$stan_data$grainsize, 0L)
  expect_null(fit_ml1$stan_data$grainsize)
  expect_identical(fit_ml1$meta$threads_per_chain, 1L)
  expect_identical(fit_ml1$meta$grainsize, 0L)

  fit_ml2 <- dcvar_multilevel(
    sim_ml$data, vars = c("y1", "y2"),
    tv_phi = "ar", tv_sigma = TRUE,
    threads_per_chain = 2,
    chains = 2, iter_warmup = 10, iter_sampling = 10, refresh = 0
  )
  expect_true(seen_compile$stan_threads)
  expect_identical(seen_sample$threads_per_chain, 2L)
  expect_identical(seen_sample$stan_data$grainsize, 1L)
  expect_null(fit_ml2$stan_data$grainsize)
  expect_identical(fit_ml2$meta$threads_per_chain, 2L)
  expect_identical(fit_ml2$meta$grainsize, 1L)

  # Custom non-bundled stan_file omits grainsize unless threads_per_chain > 1
  custom_sf <- tempfile(fileext = ".stan")
  writeLines("data { int<lower=1> N; } parameters { real x; } model { x ~ std_normal(); }", custom_sf)
  on.exit(unlink(custom_sf), add = TRUE)

  dcvar_multilevel(
    sim_ml$data, vars = c("y1", "y2"), stan_file = custom_sf,
    chains = 1, iter_warmup = 10, iter_sampling = 10, refresh = 0
  )
  expect_false("grainsize" %in% names(seen_sample$stan_data))

  dcvar_multilevel(
    sim_ml$data, vars = c("y1", "y2"), stan_file = custom_sf,
    threads_per_chain = 2,
    chains = 1, iter_warmup = 10, iter_sampling = 10, refresh = 0
  )
  expect_identical(seen_sample$stan_data$grainsize, 1L)

  # Validation error surfaces from public entry points
  expect_error(
    dcvar_multilevel(sim_ml$data, vars = c("y1", "y2"), threads_per_chain = 0),
    "threads_per_chain"
  )
  expect_error(
    do.call(dcvar_causal_sem, c(sim_c$args, list(threads_per_chain = -1))),
    "threads_per_chain"
  )
})

test_that(".compile_cmdstanr() and .sample_cmdstanr() forward stan_threads and threads_per_chain", {
  tmp_dir <- tempfile("dcvar-cmdstanr-unit-")
  dir.create(tmp_dir)
  stan_file <- file.path(tmp_dir, "mini.stan")
  writeLines("parameters { real y; } model { y ~ std_normal(); }", stan_file)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  recorded_invoke <- list()
  testthat::local_mocked_bindings(
    .resolve_backend = function(backend, ...) "cmdstanr",
    .invoke_cmdstanr_model = function(stan_file, exe_file, include_path,
                                      force_recompile, quiet,
                                      stan_threads = FALSE) {
      recorded_invoke <<- list(exe_file = exe_file, stan_threads = stan_threads)
      structure(list(exe = exe_file), class = "CmdStanModel")
    },
    .package = "dcvar"
  )

  .compile_model_backend(stan_file, backend = "cmdstanr", cache_dir = tmp_dir,
                         stan_threads = FALSE, quiet = TRUE)
  expect_false(recorded_invoke$stan_threads)
  expect_false(grepl("_threads(\\.exe)?$", recorded_invoke$exe_file))

  .compile_model_backend(stan_file, backend = "cmdstanr", cache_dir = tmp_dir,
                         stan_threads = TRUE, quiet = TRUE)
  expect_true(recorded_invoke$stan_threads)
  expect_match(basename(recorded_invoke$exe_file), "_threads(\\.exe)?$")

  # Verify .sample_cmdstanr forwards threads_per_chain only when > 1
  recorded_sample_args <- NULL
  fake_compiled <- list(
    sample = function(...) {
      recorded_sample_args <<- list(...)
      list(
        draws = function(...) array(0, c(5, 1, 1)),
        sampler_diagnostics = function() array(0, c(5, 1, 0)),
        init = function() list()
      )
    }
  )

  .sample_cmdstanr(
    compiled_model = fake_compiled, stan_data = list(N = 1L),
    chains = 1L, iter_warmup = 5L, iter_sampling = 5L,
    adapt_delta = 0.8, max_treedepth = 10L,
    seed = 1L, cores = 1L, init = NULL, refresh = 0L,
    threads_per_chain = NULL
  )
  expect_false("threads_per_chain" %in% names(recorded_sample_args))

  .sample_cmdstanr(
    compiled_model = fake_compiled, stan_data = list(N = 1L),
    chains = 1L, iter_warmup = 5L, iter_sampling = 5L,
    adapt_delta = 0.8, max_treedepth = 10L,
    seed = 1L, cores = 1L, init = NULL, refresh = 0L,
    threads_per_chain = 4L
  )
  expect_identical(recorded_sample_args$threads_per_chain, 4L)
})

test_that(".compile_rstan() isolates threaded .rds entries and scopes STAN_NUM_THREADS during compile and L2 @mk_cppmodule", {
  old_mem <- as.list(.rstan_model_cache, all.names = TRUE)
  old_env <- Sys.getenv("STAN_NUM_THREADS", unset = NA_character_)
  old_opt <- rstan::rstan_options("threads_per_chain")
  on.exit({
    rm(list = ls(envir = .rstan_model_cache, all.names = TRUE), envir = .rstan_model_cache)
    for (nm in names(old_mem)) assign(nm, old_mem[[nm]], envir = .rstan_model_cache)
    rstan::rstan_options(threads_per_chain = old_opt)
    if (is.na(old_env)) {
      Sys.unsetenv("STAN_NUM_THREADS")
    } else {
      Sys.setenv(STAN_NUM_THREADS = old_env)
    }
  }, add = TRUE)

  rm(list = ls(envir = .rstan_model_cache, all.names = TRUE), envir = .rstan_model_cache)
  rstan::rstan_options(threads_per_chain = 1L)
  Sys.unsetenv("STAN_NUM_THREADS")

  tmp_dir <- tempfile("dcvar-rstan-thread-cache-")
  dir.create(tmp_dir)
  stan_file <- file.path(tmp_dir, "mini.stan")
  writeLines("parameters { real y; } model { y ~ std_normal(); }", stan_file)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  compile_events <- list()
  testthat::local_mocked_bindings(
    .invoke_rstan_stan_model = function(stan_file, include_path) {
      compile_events[[length(compile_events) + 1L]] <<- list(
        opt = rstan::rstan_options("threads_per_chain"),
        env = Sys.getenv("STAN_NUM_THREADS", unset = NA_character_)
      )
      structure(list(tag = paste0("call-", length(compile_events))), class = "stanmodel")
    },
    .package = "dcvar"
  )

  # 1. Non-threaded compile -> 1st .rds entry, single-threaded options
  m_single <- .compile_model_backend(
    stan_file, backend = "rstan", cache_dir = tmp_dir,
    stan_threads = FALSE, quiet = TRUE
  )
  expect_length(compile_events, 1L)
  expect_identical(compile_events[[1L]]$opt, 1L)
  expect_true(is.na(compile_events[[1L]]$env))
  expect_true(.is_stan_file_cached(stan_file, "rstan", tmp_dir, stan_threads = FALSE))
  expect_false(.is_stan_file_cached(stan_file, "rstan", tmp_dir, stan_threads = TRUE))

  # 2. Threaded compile -> distinct 2nd .rds entry with threads_per_chain == 2L
  m_threaded <- .compile_model_backend(
    stan_file, backend = "rstan", cache_dir = tmp_dir,
    stan_threads = TRUE, threads_per_chain = 2L, quiet = TRUE
  )
  expect_length(compile_events, 2L)
  expect_identical(compile_events[[2L]]$opt, 2L)
  expect_identical(compile_events[[2L]]$env, "2")
  expect_false(identical(m_single$tag, m_threaded$tag))
  expect_true(.is_stan_file_cached(stan_file, "rstan", tmp_dir, stan_threads = TRUE))
  expect_length(list.files(tmp_dir, pattern = "_rstan\\.rds$"), 2L)

  # Caller session state restored after compile
  expect_identical(rstan::rstan_options("threads_per_chain"), 1L)
  expect_true(is.na(Sys.getenv("STAN_NUM_THREADS", unset = NA_character_)))

  # 3. L2 .rds reload sets STAN_NUM_THREADS during S4 @mk_cppmodule (dyn.load TBB init)
  include_path <- .stan_include_paths(
    stan_file,
    system.file("stan", package = "dcvar", mustWork = TRUE)
  )
  stan_hash <- .stan_cache_fingerprint(stan_file, include_path)
  threaded_key <- .rstan_cache_key(stan_hash, stan_threads = TRUE)
  threaded_rds <- .rstan_cache_path(tmp_dir, threaded_key)

  record_file <- file.path(tmp_dir, "dso_load_state.rds")
  s4_threaded <- methods::new(
    "stanmodel",
    mk_cppmodule = bquote(function(object) {
      saveRDS(
        list(
          opt = rstan::rstan_options("threads_per_chain"),
          env = Sys.getenv("STAN_NUM_THREADS", unset = NA_character_)
        ),
        .(record_file)
      )
      TRUE
    }) |> eval(envir = baseenv())
  )
  saveRDS(s4_threaded, threaded_rds)
  rm(list = ls(envir = .rstan_model_cache, all.names = TRUE), envir = .rstan_model_cache)

  reloaded <- .compile_model_backend(
    stan_file, backend = "rstan", cache_dir = tmp_dir,
    stan_threads = TRUE, threads_per_chain = 3L, quiet = TRUE
  )
  expect_s4_class(reloaded, "stanmodel")
  expect_true(.compile_cache_state$last_hit)
  expect_true(file.exists(record_file))
  dso_load_state <- readRDS(record_file)
  expect_identical(dso_load_state$opt, 3L)
  expect_identical(dso_load_state$env, "3")
  expect_identical(rstan::rstan_options("threads_per_chain"), 1L)
  expect_true(is.na(Sys.getenv("STAN_NUM_THREADS", unset = NA_character_)))
})

test_that("content-addressed cmdstanr cache treats restored older mtime binaries as hits and refreshes mtime", {
  tmp_dir <- tempfile("dcvar-cmdstanr-mtime-")
  dir.create(tmp_dir)
  stan_file <- file.path(tmp_dir, "mini.stan")
  writeLines("parameters { real y; } model { y ~ std_normal(); }", stan_file)
  on.exit(unlink(tmp_dir, recursive = TRUE), add = TRUE)

  include_path <- .stan_include_paths(
    stan_file,
    system.file("stan", package = "dcvar", mustWork = TRUE)
  )
  stan_hash <- .stan_cache_fingerprint(stan_file, include_path)

  for (threaded in c(FALSE, TRUE)) {
    ck <- .cmdstanr_cache_key(stan_hash, stan_threads = threaded)
    exe_file <- .compiled_exe_path(tmp_dir, ck)
    writeLines("restored-ci-binary", exe_file)

    # Simulate actions/checkout making stan_file newer than restored cache binary
    past_time <- Sys.time() - 3600
    now_time <- Sys.time()
    Sys.setFileTime(exe_file, past_time)
    Sys.setFileTime(stan_file, now_time)
    expect_lt(file.mtime(exe_file), file.mtime(stan_file))

    expect_true(.is_stan_file_cached(stan_file, "cmdstanr", tmp_dir, stan_threads = threaded))

    seen_mtime_ge <- FALSE
    testthat::local_mocked_bindings(
      .resolve_backend = function(backend, ...) "cmdstanr",
      .invoke_cmdstanr_model = function(stan_file, exe_file, include_path,
                                        force_recompile, quiet, ...) {
        seen_mtime_ge <<- isTRUE(file.mtime(exe_file) >= file.mtime(stan_file))
        structure(list(exe = exe_file), class = "CmdStanModel")
      },
      .package = "dcvar"
    )

    .compile_model_backend(
      stan_file, backend = "cmdstanr", cache_dir = tmp_dir,
      stan_threads = threaded, quiet = TRUE
    )
    expect_true(.compile_cache_state$last_hit)
    expect_true(seen_mtime_ge)
  }
})


# -- Exact log_prob() + gradient equivalence across all 6 Stan models ---------

test_that("reduce_sum (grainsize > 0) matches single-thread log_prob and gradients to 1e-12 on all 6 models", {
  skip_if_no_rstan()

  assert_exact_log_prob <- function(stan_model, base_data, label) {
    d0 <- base_data
    d0$grainsize <- 0L
    d1 <- base_data
    d1$grainsize <- 1L
    d3 <- base_data
    d3$grainsize <- 3L

    f0 <- suppressMessages(rstan::sampling(stan_model, data = d0, chains = 0))
    f1 <- suppressMessages(rstan::sampling(stan_model, data = d1, chains = 0))
    f3 <- suppressMessages(rstan::sampling(stan_model, data = d3, chains = 0))

    n_upars <- rstan::get_num_upars(f0)
    expect_gt(n_upars, 0L)

    for (draw_idx in 1:3) {
      set.seed(1000L + draw_idx)
      upars <- rnorm(n_upars, mean = 0, sd = 0.25)

      lp0 <- rstan::log_prob(f0, upars = upars, adjust_transform = TRUE, gradient = TRUE)
      lp1 <- rstan::log_prob(f1, upars = upars, adjust_transform = TRUE, gradient = TRUE)
      lp3 <- rstan::log_prob(f3, upars = upars, adjust_transform = TRUE, gradient = TRUE)

      expect_true(is.finite(as.numeric(lp0)), info = paste(label, "draw", draw_idx))
      expect_equal(
        as.numeric(lp1), as.numeric(lp0),
        tolerance = 1e-12,
        info = paste(label, "grainsize=1 log_prob draw", draw_idx)
      )
      expect_equal(
        as.numeric(lp3), as.numeric(lp0),
        tolerance = 1e-12,
        info = paste(label, "grainsize=3 log_prob draw", draw_idx)
      )
      expect_equal(
        attr(lp1, "gradient"), attr(lp0, "gradient"),
        tolerance = 1e-12,
        info = paste(label, "grainsize=1 gradient draw", draw_idx)
      )
      expect_equal(
        attr(lp3, "gradient"), attr(lp0, "gradient"),
        tolerance = 1e-12,
        info = paste(label, "grainsize=3 gradient draw", draw_idx)
      )
    }
  }

  # 1. multilevel_mixed.stan (normal margins + mixed skew_normal/gamma margins)
  sm_ml <- .compile_model_backend(
    dcvar_stan_path("multilevel"),
    backend = "rstan",
    quiet = TRUE
  )
  sim_ml_norm <- simulate_dcvar_multilevel(N = 7, n_time = 8, seed = 401)
  sd_ml_norm <- .as_hier_mixed_stan_data(
    prepare_multilevel_data(sim_ml_norm$data, vars = c("y1", "y2")),
    "multilevel", "normal"
  )
  assert_exact_log_prob(sm_ml, sd_ml_norm, "multilevel_mixed [normal]")

  sim_ml_mix <- simulate_dcvar_multilevel(
    N = 7, n_time = 8,
    margins = c("skew_normal", "gamma"),
    skew_direction = c(1, 1),
    skew_params = list(list(alpha = 2), list(shape = 2)),
    seed = 402
  )
  sd_ml_mix <- .as_hier_mixed_stan_data(
    prepare_multilevel_data(
      sim_ml_mix$data, vars = c("y1", "y2"),
      margins = c("skew_normal", "gamma"),
      skew_direction = c(1, 1)
    ),
    "multilevel", c("skew_normal", "gamma"),
    skew_direction = c(1, 1)
  )
  assert_exact_log_prob(sm_ml, sd_ml_mix, "multilevel_mixed [skew_normal, gamma]")

  # 2. multilevel_tv_mixed.stan (time-varying Phi + sigma, normal & mixed margins)
  sm_ml_tv <- .compile_model_backend(
    dcvar_stan_path("multilevel_tv"),
    backend = "rstan",
    quiet = TRUE
  )
  sd_ml_tv <- prepare_multilevel_data(
    sim_ml_norm$data, vars = c("y1", "y2"),
    tv_phi = "cross", tv_sigma = TRUE
  )
  assert_exact_log_prob(sm_ml_tv, sd_ml_tv, "multilevel_tv_mixed [normal, tv_phi+tv_sigma]")

  sd_ml_tv_mix <- prepare_multilevel_data(
    sim_ml_mix$data, vars = c("y1", "y2"),
    margins = c("skew_normal", "gamma"),
    skew_direction = c(1, 1),
    tv_phi = TRUE, tv_sigma = FALSE
  )
  assert_exact_log_prob(sm_ml_tv, sd_ml_tv_mix, "multilevel_tv_mixed [mixed, tv_phi]")

  # 3-6. All four causal_sem_*.stan models
  causal_models <- c(
    "latent_covariate",
    "latent_outcome",
    "latent_mediator",
    "latent_mediator_baseline"
  )
  for (m_idx in seq_along(causal_models)) {
    m_name <- causal_models[[m_idx]]
    sm_c <- .compile_model_backend(
      .causal_sem_stan_path(m_name),
      backend = "rstan",
      quiet = TRUE
    )
    sim_c <- simulate_dcvar_causal_sem(n = c(9, 8), model = m_name, seed = 500L + m_idx)
    prep_c <- do.call(prepare_causal_sem_data, sim_c$args)
    assert_exact_log_prob(sm_c, prep_c$stan_data, paste0("causal_sem_", m_name))
  }
})


# -- Live multithreaded MCMC smoke tests (rstan & cmdstanr) -------------------

test_that("dcvar_multilevel() and dcvar_causal_sem() sample cleanly with threads_per_chain = 2 via rstan", {
  skip_if_no_rstan()

  pre_opt <- rstan::rstan_options("threads_per_chain")
  pre_env <- Sys.getenv("STAN_NUM_THREADS", unset = NA_character_)
  on.exit({
    expect_identical(rstan::rstan_options("threads_per_chain"), pre_opt)
    expect_identical(Sys.getenv("STAN_NUM_THREADS", unset = NA_character_), pre_env)
  }, add = TRUE)

  sim_ml <- simulate_dcvar_multilevel(N = 4, n_time = 6, seed = 701)
  fit_ml <- suppressWarnings(dcvar_multilevel(
    sim_ml$data, vars = c("y1", "y2"),
    backend = "rstan",
    chains = 1, cores = 1, threads_per_chain = 2,
    iter_warmup = 50, iter_sampling = 50,
    refresh = 0, seed = 1701
  ))
  expect_s3_class(fit_ml, "dcvar_multilevel_fit")
  expect_identical(fit_ml$meta$threads_per_chain, 2L)
  expect_identical(fit_ml$meta$grainsize, 1L)
  expect_true(all(is.finite(unlist(coef(fit_ml)))))

  skip_if_not_slow()

  fit_ml_tv <- suppressWarnings(dcvar_multilevel(
    sim_ml$data, vars = c("y1", "y2"),
    tv_phi = "ar", tv_sigma = FALSE,
    backend = "rstan",
    chains = 1, cores = 1, threads_per_chain = 2,
    iter_warmup = 50, iter_sampling = 50,
    refresh = 0, seed = 1702
  ))
  expect_s3_class(fit_ml_tv, "dcvar_multilevel_tv_fit")
  expect_identical(fit_ml_tv$meta$threads_per_chain, 2L)
  expect_true(all(is.finite(unlist(coef(fit_ml_tv)))))

  sim_c <- simulate_dcvar_causal_sem(n = c(10, 10), model = "latent_covariate", seed = 703)
  fit_c <- suppressWarnings(do.call(dcvar_causal_sem, c(sim_c$args, list(
    backend = "rstan",
    chains = 1, cores = 1, threads_per_chain = 2,
    iter_warmup = 50, iter_sampling = 50,
    refresh = 0, seed = 1703
  ))))
  expect_s3_class(fit_c, "dcvar_causal_sem_fit")
  expect_identical(fit_c$sampling$threads_per_chain, 2L)
  expect_identical(fit_c$sampling$grainsize, 1L)
  expect_true(all(is.finite(coef(fit_c))))
  expect_true(all(is.finite(causal_effects(fit_c)$mean)))
})

test_that("dcvar_multilevel() compiles with stan_threads and samples via cmdstanr", {
  skip_if_no_cmdstanr_backend()

  tmp_cache <- tempfile("dcvar-cmdstanr-threads-")
  old_cache_opt <- options(dcvar.cache_dir = tmp_cache)
  on.exit({
    options(old_cache_opt)
    unlink(tmp_cache, recursive = TRUE)
  }, add = TRUE)

  sim_ml <- simulate_dcvar_multilevel(N = 4, n_time = 6, seed = 801)
  fit_ml_t2 <- suppressWarnings(dcvar_multilevel(
    sim_ml$data, vars = c("y1", "y2"),
    backend = "cmdstanr",
    chains = 1, cores = 1, threads_per_chain = 2,
    iter_warmup = 50, iter_sampling = 50,
    refresh = 0, seed = 1801
  ))
  expect_s3_class(fit_ml_t2, "dcvar_multilevel_fit")
  expect_identical(fit_ml_t2$meta$threads_per_chain, 2L)
  expect_identical(fit_ml_t2$meta$grainsize, 1L)
  expect_true(all(is.finite(unlist(coef(fit_ml_t2)))))
  expect_true(any(grepl("_threads(\\.exe)?$", list.files(tmp_cache))))

  skip_if_not_slow()

  # Extended multi-model cmdstanr threading suite (opt-in via DCVAR_SLOW_TESTS=true)
  fit_ml_t1 <- suppressWarnings(dcvar_multilevel(
    sim_ml$data, vars = c("y1", "y2"),
    backend = "cmdstanr",
    chains = 1, cores = 1, threads_per_chain = 1,
    iter_warmup = 50, iter_sampling = 50,
    refresh = 0, seed = 1801
  ))
  expect_s3_class(fit_ml_t1, "dcvar_multilevel_fit")
  expect_identical(fit_ml_t1$meta$threads_per_chain, 1L)
  expect_identical(fit_ml_t1$meta$grainsize, 0L)

  cached_exes <- list.files(tmp_cache, pattern = "_cmdstanr_")
  expect_true(any(grepl("_threads(\\.exe)?$", cached_exes)))
  expect_true(any(!grepl("_threads(\\.exe)?$", cached_exes)))

  fit_ml_tv <- suppressWarnings(dcvar_multilevel(
    sim_ml$data, vars = c("y1", "y2"),
    tv_phi = "ar", tv_sigma = FALSE,
    backend = "cmdstanr",
    chains = 1, cores = 1, threads_per_chain = 2,
    iter_warmup = 50, iter_sampling = 50,
    refresh = 0, seed = 1802
  ))
  expect_s3_class(fit_ml_tv, "dcvar_multilevel_tv_fit")
  expect_true(all(is.finite(unlist(coef(fit_ml_tv)))))

  sim_c <- simulate_dcvar_causal_sem(n = c(10, 10), model = "latent_covariate", seed = 803)
  fit_c <- suppressWarnings(do.call(dcvar_causal_sem, c(sim_c$args, list(
    backend = "cmdstanr",
    chains = 1, cores = 1, threads_per_chain = 2, grainsize = 4,
    iter_warmup = 50, iter_sampling = 50,
    refresh = 0, seed = 1803
  ))))
  expect_s3_class(fit_c, "dcvar_causal_sem_fit")
  expect_identical(fit_c$sampling$threads_per_chain, 2L)
  expect_identical(fit_c$sampling$grainsize, 4L)
  expect_true(all(is.finite(coef(fit_c))))
  expect_true(all(is.finite(causal_effects(fit_c)$mean)))
})
