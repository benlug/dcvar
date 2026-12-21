# ============================================================================
# Tests for persistent Stan compilation cache & precompilation utilities
# ============================================================================

.snapshot_cache_env <- function() {
  old_opt_cache <- getOption("dcvar.cache_dir")
  old_opt_backend <- getOption("dcvar.backend")
  old_env_cache <- Sys.getenv("DCVAR_CACHE_DIR", unset = NA_character_)
  old_mem <- as.list(.rstan_model_cache, all.names = TRUE)
  old_hit <- .compile_cache_state$last_hit

  function() {
    options(dcvar.cache_dir = old_opt_cache, dcvar.backend = old_opt_backend)
    if (is.na(old_env_cache)) {
      Sys.unsetenv("DCVAR_CACHE_DIR")
    } else {
      Sys.setenv(DCVAR_CACHE_DIR = old_env_cache)
    }
    rm(list = ls(envir = .rstan_model_cache, all.names = TRUE), envir = .rstan_model_cache)
    for (nm in names(old_mem)) {
      assign(nm, old_mem[[nm]], envir = .rstan_model_cache)
    }
    if (is.null(old_hit)) {
      if (exists("last_hit", envir = .compile_cache_state, inherits = FALSE)) {
        rm("last_hit", envir = .compile_cache_state)
      }
    } else {
      .compile_cache_state$last_hit <- old_hit
    }
  }
}

.dcvar_rscript_context <- function() {
  # Under R CMD check / installed runs, load from parent .libPaths(); under dev
  # pkgload::load_all() runs where the installed package may be absent or older,
  # load from the source tree via pkgload::load_all().
  parent_libs <- .libPaths()
  is_dev_loaded <- !is.null(asNamespace("dcvar")$.__DEVTOOLS__)
  pkg_source_root <- normalizePath(testthat::test_path("..", ".."), winslash = "/", mustWork = FALSE)

  load_snippet <- if (!is_dev_loaded) {
    paste(
      sprintf(".libPaths(%s)", paste(deparse(parent_libs), collapse = "")),
      "library(dcvar)",
      sep = "\n"
    )
  } else {
    paste(
      sprintf(".libPaths(%s)", paste(deparse(parent_libs), collapse = "")),
      sprintf("pkgload::load_all(%s, quiet = TRUE)", deparse(pkg_source_root)),
      sep = "\n"
    )
  }

  rscript_bin <- file.path(
    R.home("bin"),
    if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript"
  )

  list(rscript_bin = rscript_bin, load_snippet = load_snippet)
}

.make_mock_stanmodel <- function(tag = "v1") {
  structure(list(mock_tag = tag), class = "stanmodel")
}


# -- dcvar_cache_dir() --------------------------------------------------------

test_that("dcvar_cache_dir() defaults to session tempdir without touching R_user_dir", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  fake_user_root <- tempfile("dcvar-fake-user-cache-")
  old_env <- Sys.getenv("R_USER_CACHE_DIR", unset = NA_character_)
  Sys.setenv(R_USER_CACHE_DIR = fake_user_root)
  on.exit({
    if (is.na(old_env)) {
      Sys.unsetenv("R_USER_CACHE_DIR")
    } else {
      Sys.setenv(R_USER_CACHE_DIR = old_env)
    }
    unlink(fake_user_root, recursive = TRUE)
  }, add = TRUE)

  options(dcvar.cache_dir = NULL)
  Sys.unsetenv("DCVAR_CACHE_DIR")

  active <- dcvar_cache_dir()
  expect_equal(active, .normalize_cache_path(file.path(tempdir(), "dcvar-cache")))
  expect_null(getOption("dcvar.cache_dir"))
  expect_false(dir.exists(fake_user_root))

  # Un-normalized options(dcvar.cache_dir = ...) are returned normalized
  rel_work <- tempfile("dcvar-rel-opt-")
  dir.create(rel_work)
  old_wd <- getwd()
  setwd(rel_work)
  on.exit({
    setwd(old_wd)
    unlink(rel_work, recursive = TRUE)
  }, add = TRUE)
  options(dcvar.cache_dir = "rel-sub-cache/")
  norm_active <- dcvar_cache_dir()
  expect_equal(norm_active, .normalize_cache_path(file.path(rel_work, "rel-sub-cache")))
  expect_false(grepl("/$", norm_active))
})

test_that("dcvar_cache_dir() configures custom and persistent directories", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  custom_dir <- file.path(tempfile("dcvar-custom-cache-"), "nested")
  on.exit(unlink(dirname(custom_dir), recursive = TRUE), add = TRUE)

  configured <- dcvar_cache_dir(paste0(custom_dir, "/"))
  expect_true(dir.exists(configured))
  expect_false(grepl("/$", configured))
  expect_equal(dcvar_cache_dir(), configured)
  expect_equal(getOption("dcvar.cache_dir"), configured)

  # Test persist = TRUE safely inside an isolated R_USER_CACHE_DIR
  fake_user_root <- tempfile("dcvar-persist-cache-")
  old_env <- Sys.getenv("R_USER_CACHE_DIR", unset = NA_character_)
  Sys.setenv(R_USER_CACHE_DIR = fake_user_root)
  on.exit({
    if (is.na(old_env)) {
      Sys.unsetenv("R_USER_CACHE_DIR")
    } else {
      Sys.setenv(R_USER_CACHE_DIR = old_env)
    }
    unlink(fake_user_root, recursive = TRUE)
  }, add = TRUE)

  persisted <- dcvar_cache_dir(persist = TRUE)
  expected_user_dir <- .normalize_cache_path(tools::R_user_dir("dcvar", "cache"))
  expect_equal(persisted, expected_user_dir)
  expect_true(dir.exists(persisted))
  expect_equal(dcvar_cache_dir(), persisted)
})

test_that("dcvar_cache_dir() validates path, persist, and existing files", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  expect_error(dcvar_cache_dir(path = ""), "non-empty character string")
  expect_error(dcvar_cache_dir(path = "   "), "non-empty character string")
  expect_error(dcvar_cache_dir(path = NA_character_), "non-empty character string")
  expect_error(dcvar_cache_dir(path = c("a", "b")), "non-empty character string")
  expect_error(dcvar_cache_dir(path = 42), "non-empty character string")

  expect_error(dcvar_cache_dir(persist = NA), "persist")
  expect_error(dcvar_cache_dir(persist = "true"), "persist")
  expect_error(dcvar_cache_dir(persist = c(TRUE, FALSE)), "persist")

  regular_file <- tempfile("dcvar-not-a-dir-")
  writeLines("hello", regular_file)
  on.exit(unlink(regular_file), add = TRUE)
  expect_error(
    dcvar_cache_dir(path = regular_file),
    "points to an existing file"
  )

  options(dcvar.cache_dir = "")
  expect_error(dcvar_cache_dir(), "dcvar.cache_dir")
})

test_that("dcvar_cache_dir() honors DCVAR_CACHE_DIR fallback, precedence, and persist = FALSE", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  tmp_root <- tempfile("dcvar-env-fallback-")
  dir.create(tmp_root)
  on.exit(unlink(tmp_root, recursive = TRUE), add = TRUE)

  env_dir <- file.path(tmp_root, "env-cache")
  opt_dir <- file.path(tmp_root, "opt-cache")

  # 1. Empty or whitespace-only DCVAR_CACHE_DIR falls back to tempdir()
  options(dcvar.cache_dir = NULL)
  Sys.setenv(DCVAR_CACHE_DIR = "   ")
  expect_equal(
    dcvar_cache_dir(),
    .normalize_cache_path(file.path(tempdir(), "dcvar-cache"))
  )

  # 2. Non-empty DCVAR_CACHE_DIR is trimmed and normalized without creating dir eagerly
  Sys.setenv(DCVAR_CACHE_DIR = paste0("  ", env_dir, "/  "))
  expect_equal(dcvar_cache_dir(), .normalize_cache_path(env_dir))
  expect_false(dir.exists(env_dir))

  # 3. Default compilation uses DCVAR_CACHE_DIR when options(dcvar.cache_dir) is NULL
  stan_file <- file.path(tmp_root, "mini.stan")
  writeLines("parameters { real y; } model { y ~ std_normal(); }", stan_file)
  compile_calls <- 0L
  testthat::local_mocked_bindings(
    .invoke_rstan_stan_model = function(stan_file, include_path) {
      compile_calls <<- compile_calls + 1L
      .make_mock_stanmodel(paste0("env-", compile_calls))
    }
  )

  m1 <- .compile_model_backend(stan_file, backend = "rstan", quiet = TRUE)
  expect_equal(compile_calls, 1L)
  expect_equal(m1$mock_tag, "env-1")
  expect_length(list.files(env_dir, pattern = "_rstan\\.rds$"), 1L)

  rm(list = ls(envir = .rstan_model_cache, all.names = TRUE), envir = .rstan_model_cache)
  m2 <- .compile_model_backend(stan_file, backend = "rstan", quiet = TRUE)
  expect_equal(compile_calls, 1L)
  expect_equal(m2$mock_tag, "env-1")
  expect_true(.compile_cache_state$last_hit)

  # 4. options(dcvar.cache_dir) takes precedence over DCVAR_CACHE_DIR
  regular_file <- file.path(tmp_root, "not-a-dir")
  writeLines("hello", regular_file)
  Sys.setenv(DCVAR_CACHE_DIR = regular_file)
  configured_opt <- dcvar_cache_dir(opt_dir)
  expect_equal(configured_opt, .normalize_cache_path(opt_dir))
  expect_equal(dcvar_cache_dir(), configured_opt)

  # 5. dcvar_cache_dir(persist = FALSE) clears option and falls back to env or tempdir
  Sys.setenv(DCVAR_CACHE_DIR = env_dir)
  reset_to_env <- dcvar_cache_dir(persist = FALSE)
  expect_null(getOption("dcvar.cache_dir"))
  expect_equal(reset_to_env, .normalize_cache_path(env_dir))

  dcvar_cache_dir(opt_dir)
  Sys.unsetenv("DCVAR_CACHE_DIR")
  reset_to_tmp <- dcvar_cache_dir(persist = FALSE)
  expect_null(getOption("dcvar.cache_dir"))
  expect_equal(reset_to_tmp, .normalize_cache_path(file.path(tempdir(), "dcvar-cache")))
})

test_that("dcvar_cache_dir() rejects invalid DCVAR_CACHE_DIR values", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  regular_file <- tempfile("dcvar-invalid-env-")
  writeLines("not a directory", regular_file)
  on.exit(unlink(regular_file), add = TRUE)

  options(dcvar.cache_dir = NULL)
  Sys.setenv(DCVAR_CACHE_DIR = regular_file)

  expect_error(dcvar_cache_dir(), "DCVAR_CACHE_DIR.*points to an existing file")
  expect_error(.default_cache_dir(), "DCVAR_CACHE_DIR.*points to an existing file")
})

test_that("DCVAR_CACHE_DIR propagates into fresh Rscript --vanilla child processes", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  tmp_root <- tempfile("dcvar-subproc-env-")
  dir.create(tmp_root)
  on.exit(unlink(tmp_root, recursive = TRUE), add = TRUE)

  parent_opt_dir <- file.path(tmp_root, "parent-opt")
  child_env_dir <- file.path(tmp_root, "child-env")
  child_opt_dir <- file.path(tmp_root, "child-opt")
  dir.create(parent_opt_dir)

  options(dcvar.cache_dir = parent_opt_dir)
  Sys.setenv(DCVAR_CACHE_DIR = child_env_dir)

  ctx <- .dcvar_rscript_context()
  child_script <- file.path(tmp_root, "check_env_cache.R")
  writeLines(
    c(
      ctx$load_snippet,
      "stopifnot(is.null(getOption('dcvar.cache_dir')))",
      sprintf("expected_env <- %s", deparse(.normalize_cache_path(child_env_dir))),
      "stopifnot(identical(dcvar_cache_dir(), expected_env))",
      sprintf("child_opt <- dcvar_cache_dir(%s)", deparse(child_opt_dir)),
      "stopifnot(!identical(child_opt, expected_env))",
      "stopifnot(identical(dcvar_cache_dir(), child_opt))",
      "stopifnot(identical(dcvar_cache_dir(persist = FALSE), expected_env))",
      "stopifnot(is.null(getOption('dcvar.cache_dir')))",
      "cat('CHILD_ENV_OK\\n')"
    ),
    child_script
  )

  out <- system2(ctx$rscript_bin, c("--vanilla", child_script), stdout = TRUE, stderr = TRUE)
  status <- attr(out, "status") %||% 0L
  expect_equal(status, 0L, info = paste(out, collapse = "\n"))
  expect_true(any(grepl("CHILD_ENV_OK", out)), info = paste(out, collapse = "\n"))
})


# -- ABI-salted cache keys ----------------------------------------------------

test_that(".rstan_cache_key() incorporates Stan hash and all ABI dimensions", {
  expect_equal(.r_minor_version("4", "5.2"), "4.5")
  expect_equal(.r_minor_version("4", "5.0"), "4.5")
  expect_false(identical(.r_minor_version("4", "4.3"), .r_minor_version("4", "5.0")))

  base_key <- .rstan_cache_key(
    stan_hash = "0123456789abcdef0123456789abcdef",
    platform = "x86_64-pc-linux-gnu",
    r_version = "4.5",
    rstan_version = "2.32.7",
    stanheaders_version = "2.32.10",
    rcppeigen_version = "0.3.4.0.2",
    rcpp_version = "1.1.1",
    rcppparallel_version = "5.1.10",
    bh_version = "1.87.0.1"
  )
  expect_match(base_key, "^[0-9a-f]{32}$")

  # Deterministic when inputs match
  expect_equal(
    base_key,
    .rstan_cache_key(
      stan_hash = "0123456789abcdef0123456789abcdef",
      platform = "x86_64-pc-linux-gnu",
      r_version = "4.5",
      rstan_version = "2.32.7",
      stanheaders_version = "2.32.10",
      rcppeigen_version = "0.3.4.0.2",
      rcpp_version = "1.1.1",
      rcppparallel_version = "5.1.10",
      bh_version = "1.87.0.1"
    )
  )

  # Changing any single dimension produces a distinct key
  base_args <- list(
    stan_hash = "0123456789abcdef0123456789abcdef",
    platform = "x86_64-pc-linux-gnu",
    r_version = "4.5",
    rstan_version = "2.32.7",
    stanheaders_version = "2.32.10",
    rcppeigen_version = "0.3.4.0.2",
    rcpp_version = "1.1.1",
    rcppparallel_version = "5.1.10",
    bh_version = "1.87.0.1"
  )
  mutations <- list(
    stan_hash = "fedcba9876543210fedcba9876543210",
    platform = "aarch64-apple-darwin20",
    r_version = "4.4",
    rstan_version = "2.32.6",
    stanheaders_version = "2.32.9",
    rcppeigen_version = "0.3.3.9.4",
    rcpp_version = "1.0.14",
    rcppparallel_version = "5.1.9",
    bh_version = "1.84.0.0"
  )
  for (dim_name in names(mutations)) {
    mut_args <- base_args
    mut_args[[dim_name]] <- mutations[[dim_name]]
    expect_false(
      identical(base_key, do.call(.rstan_cache_key, mut_args)),
      info = paste("dimension:", dim_name)
    )
  }

  rds_path <- .rstan_cache_path("/tmp/cache", base_key)
  expect_equal(basename(rds_path), paste0(base_key, "_rstan.rds"))
})

test_that(".stan_cache_fingerprint() is invariant to library relocation when content matches", {
  lib_v1 <- tempfile("stan-lib-v1-")
  lib_v2 <- tempfile("stan-lib-v2-")
  dir.create(file.path(lib_v1, "functions"), recursive = TRUE)
  dir.create(file.path(lib_v2, "functions"), recursive = TRUE)
  on.exit(unlink(c(lib_v1, lib_v2), recursive = TRUE), add = TRUE)

  for (lib_dir in c(lib_v1, lib_v2)) {
    writeLines("#include functions/shared.stan\nmodel {}", file.path(lib_dir, "model.stan"))
    writeLines("functions { real helper() { return 1.0; } }", file.path(lib_dir, "functions", "shared.stan"))
  }

  fp_v1 <- .stan_cache_fingerprint(file.path(lib_v1, "model.stan"), lib_v1)
  fp_v2 <- .stan_cache_fingerprint(file.path(lib_v2, "model.stan"), lib_v2)
  expect_equal(fp_v1, fp_v2)

  # Changing an included file's content still invalidates the fingerprint
  writeLines("functions { real helper() { return 2.0; } }", file.path(lib_v2, "functions", "shared.stan"))
  fp_v2_changed <- .stan_cache_fingerprint(file.path(lib_v2, "model.stan"), lib_v2)
  expect_false(identical(fp_v1, fp_v2_changed))
})


# -- L1 & L2 rstan cache mechanics (mocked, fast) -----------------------------

test_that(".compile_model_backend() uses L1 memory cache, L2 disk cache, and force_recompile", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  tmp_cache <- tempfile("dcvar-l1-l2-cache-")
  tmp_stan_dir <- tempfile("dcvar-mini-stan-")
  dir.create(tmp_stan_dir)
  stan_file <- file.path(tmp_stan_dir, "mini.stan")
  writeLines("parameters { real y; } model { y ~ std_normal(); }", stan_file)
  on.exit(unlink(c(tmp_cache, tmp_stan_dir), recursive = TRUE), add = TRUE)

  compile_calls <- 0L
  testthat::local_mocked_bindings(
    .invoke_rstan_stan_model = function(stan_file, include_path) {
      compile_calls <<- compile_calls + 1L
      .make_mock_stanmodel(paste0("compile-", compile_calls))
    }
  )

  # 1. Cold compile -> populates L1 and L2 atomically with no leftover .tmp files
  m1 <- .compile_model_backend(stan_file, backend = "rstan", cache_dir = tmp_cache, quiet = TRUE)
  expect_equal(compile_calls, 1L)
  expect_s3_class(m1, "stanmodel")
  expect_equal(m1$mock_tag, "compile-1")

  cache_files <- list.files(tmp_cache)
  expect_length(cache_files, 1L)
  expect_match(cache_files[[1L]], "^[0-9a-f]{32}_rstan\\.rds$")
  expect_false(any(grepl("\\.tmp$", cache_files)))

  # 2. Warm L1 hit -> no recompile
  m2 <- .compile_model_backend(stan_file, backend = "rstan", cache_dir = tmp_cache, quiet = TRUE)
  expect_equal(compile_calls, 1L)
  expect_equal(m2$mock_tag, "compile-1")

  # 3. Clear L1 memory only -> hits L2 disk .rds without recompiling
  rm(list = ls(envir = .rstan_model_cache, all.names = TRUE), envir = .rstan_model_cache)
  m3 <- .compile_model_backend(stan_file, backend = "rstan", cache_dir = tmp_cache, quiet = TRUE)
  expect_equal(compile_calls, 1L)
  expect_equal(m3$mock_tag, "compile-1")
  expect_true(.compile_cache_state$last_hit)

  # 4. force_recompile = TRUE -> bypasses both L1 and L2 and updates disk .rds
  m4 <- .compile_model_backend(
    stan_file,
    backend = "rstan",
    cache_dir = tmp_cache,
    force_recompile = TRUE,
    quiet = TRUE
  )
  expect_equal(compile_calls, 2L)
  expect_equal(m4$mock_tag, "compile-2")
  expect_false(.compile_cache_state$last_hit)

  # Disk .rds now holds the updated model
  rm(list = ls(envir = .rstan_model_cache, all.names = TRUE), envir = .rstan_model_cache)
  m5 <- .compile_model_backend(stan_file, backend = "rstan", cache_dir = tmp_cache, quiet = TRUE)
  expect_equal(compile_calls, 2L)
  expect_equal(m5$mock_tag, "compile-2")

  # 5. Self-heal L2 disk .rds on L1 memory hit when disk .rds was cleared with memory = FALSE
  dcvar_clear_cache(tmp_cache, memory = FALSE)
  expect_length(list.files(tmp_cache, pattern = "_rstan\\.rds$"), 0L)
  m6 <- .compile_model_backend(stan_file, backend = "rstan", cache_dir = tmp_cache, quiet = TRUE)
  expect_equal(compile_calls, 2L)
  expect_equal(m6$mock_tag, "compile-2")
  expect_true(.compile_cache_state$last_hit)
  expect_length(list.files(tmp_cache, pattern = "_rstan\\.rds$"), 1L)
})

test_that(".compile_model_backend() normalizes relative and ~-prefixed cache_dir before dispatch", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  work_dir <- tempfile("dcvar-norm-dispatch-")
  dir.create(work_dir)
  stan_file <- file.path(work_dir, "mini.stan")
  writeLines("parameters { real y; } model { y ~ std_normal(); }", stan_file)
  old_wd <- getwd()
  setwd(work_dir)
  on.exit({
    setwd(old_wd)
    unlink(work_dir, recursive = TRUE)
  }, add = TRUE)

  seen_exe <- NULL
  testthat::local_mocked_bindings(
    .resolve_backend = function(backend, ...) backend,
    .invoke_rstan_stan_model = function(stan_file, include_path) {
      .make_mock_stanmodel("rel-ok")
    },
    .invoke_cmdstanr_model = function(stan_file, exe_file, include_path, force_recompile, quiet) {
      seen_exe <<- exe_file
      structure(list(exe = exe_file), class = "CmdStanModel")
    }
  )

  # Relative cache_dir with rstan normalizes before L1/L2 lookup
  .compile_model_backend(stan_file, backend = "rstan", cache_dir = "rel-cache/", quiet = TRUE)
  abs_rel_cache <- .normalize_cache_path(file.path(work_dir, "rel-cache"))
  expect_true(.is_stan_file_cached(stan_file, "rstan", "rel-cache"))
  expect_true(.is_stan_file_cached(stan_file, "rstan", abs_rel_cache))

  # Relative and ~-prefixed cache_dir with cmdstanr pass fully expanded absolute exe_file
  .compile_model_backend(stan_file, backend = "cmdstanr", cache_dir = "rel-cmd-cache", quiet = TRUE)
  expect_equal(dirname(seen_exe), .normalize_cache_path(file.path(work_dir, "rel-cmd-cache")))
  expect_false(grepl("^~", seen_exe))
})

test_that(".compile_rstan() recovers cleanly from corrupted or invalid .rds files", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  tmp_cache <- tempfile("dcvar-corrupt-cache-")
  dir.create(tmp_cache)
  tmp_stan_dir <- tempfile("dcvar-corrupt-stan-")
  dir.create(tmp_stan_dir)
  stan_file <- file.path(tmp_stan_dir, "mini.stan")
  writeLines("parameters { real y; } model { y ~ std_normal(); }", stan_file)
  on.exit(unlink(c(tmp_cache, tmp_stan_dir), recursive = TRUE), add = TRUE)

  include_path <- .stan_include_paths(stan_file, system.file("stan", package = "dcvar", mustWork = TRUE))
  stan_hash <- .stan_cache_fingerprint(stan_file, include_path)
  rds_file <- .rstan_cache_path(tmp_cache, .rstan_cache_key(stan_hash))

  compile_calls <- 0L
  testthat::local_mocked_bindings(
    .invoke_rstan_stan_model = function(stan_file, include_path) {
      compile_calls <<- compile_calls + 1L
      .make_mock_stanmodel(paste0("recovered-", compile_calls))
    }
  )

  # Case A: truncated / corrupted binary bytes in rds_file
  writeBin(as.raw(c(0x1f, 0x8b, 0x08, 0x00, 0xff)), rds_file)
  expect_no_warning(
    m_corrupt <- .compile_model_backend(stan_file, backend = "rstan", cache_dir = tmp_cache, quiet = TRUE)
  )
  expect_equal(compile_calls, 1L)
  expect_equal(m_corrupt$mock_tag, "recovered-1")
  expect_false(.compile_cache_state$last_hit)
  expect_s3_class(readRDS(rds_file), "stanmodel")

  # Case B: valid RDS containing a non-stanmodel object
  rm(list = ls(envir = .rstan_model_cache, all.names = TRUE), envir = .rstan_model_cache)
  saveRDS(list(not_a_stanmodel = TRUE), rds_file)
  m_wrong_class <- .compile_model_backend(stan_file, backend = "rstan", cache_dir = tmp_cache, quiet = TRUE)
  expect_equal(compile_calls, 2L)
  expect_equal(m_wrong_class$mock_tag, "recovered-2")
  expect_false(.compile_cache_state$last_hit)
  expect_s3_class(readRDS(rds_file), "stanmodel")

  # Case C: genuine S4 stanmodel whose embedded DSO / @mk_cppmodule fails to load
  rm(list = ls(envir = .rstan_model_cache, all.names = TRUE), envir = .rstan_model_cache)
  broken_s4 <- new("stanmodel", mk_cppmodule = function(object) stop("broken DSO module"))
  expect_true(isS4(broken_s4) && inherits(broken_s4, "stanmodel"))
  saveRDS(broken_s4, rds_file)

  expect_no_warning(
    m_broken_dso <- .compile_model_backend(stan_file, backend = "rstan", cache_dir = tmp_cache, quiet = TRUE)
  )
  expect_equal(compile_calls, 3L)
  expect_equal(m_broken_dso$mock_tag, "recovered-3")
  expect_false(.compile_cache_state$last_hit)
})

test_that(".compile_rstan() succeeds even when disk cache write fails (read-only cache_dir)", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  tmp_stan_dir <- tempfile("dcvar-ro-stan-")
  dir.create(tmp_stan_dir)
  stan_file <- file.path(tmp_stan_dir, "mini.stan")
  writeLines("parameters { real y; } model { y ~ std_normal(); }", stan_file)
  on.exit(unlink(tmp_stan_dir, recursive = TRUE), add = TRUE)

  ro_dir <- tempfile("dcvar-ro-cache-")
  dir.create(ro_dir)
  Sys.chmod(ro_dir, mode = "0555")
  on.exit({
    Sys.chmod(ro_dir, mode = "0755")
    unlink(ro_dir, recursive = TRUE)
  }, add = TRUE)

  testthat::local_mocked_bindings(
    .invoke_rstan_stan_model = function(stan_file, include_path) {
      .make_mock_stanmodel("ro-ok")
    }
  )

  expect_no_warning(
    m <- .compile_model_backend(stan_file, backend = "rstan", cache_dir = ro_dir, quiet = TRUE)
  )
  expect_s3_class(m, "stanmodel")
  expect_equal(m$mock_tag, "ro-ok")

  # Also test atomic rename failure cleanup (target rds_file blocked by a directory)
  blocked_dir <- tempfile("dcvar-blocked-cache-")
  dir.create(blocked_dir)
  on.exit(unlink(blocked_dir, recursive = TRUE), add = TRUE)
  include_path <- .stan_include_paths(stan_file, system.file("stan", package = "dcvar", mustWork = TRUE))
  stan_hash <- .stan_cache_fingerprint(stan_file, include_path)
  blocked_rds <- .rstan_cache_path(blocked_dir, .rstan_cache_key(stan_hash))
  dir.create(blocked_rds)

  expect_no_warning(
    m_blocked <- .compile_model_backend(stan_file, backend = "rstan", cache_dir = blocked_dir, quiet = TRUE)
  )
  expect_s3_class(m_blocked, "stanmodel")
  expect_false(any(grepl("\\.tmp$", list.files(blocked_dir))))
})


# -- dcvar_compile() ----------------------------------------------------------

test_that("dcvar_compile() precompiles default, 'all', and causal SEM models", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  tmp_cache <- tempfile("dcvar-precompile-")
  on.exit(unlink(tmp_cache, recursive = TRUE), add = TRUE)

  compile_calls <- 0L
  testthat::local_mocked_bindings(
    .invoke_rstan_stan_model = function(stan_file, include_path) {
      compile_calls <<- compile_calls + 1L
      .make_mock_stanmodel(basename(stan_file))
    }
  )

  # Default models (quiet = TRUE suppresses CLI output, returns invisibly)
  expect_silent(
    vis <- withVisible(dcvar_compile(backend = "rstan", cache_dir = tmp_cache, quiet = TRUE))
  )
  expect_false(vis$visible)
  res1 <- vis$value

  expect_s3_class(res1, "data.frame")
  expect_named(res1, c("model", "backend", "stan_file", "cache_dir", "elapsed_sec", "cached"))
  default_expected <- c("dcvar", "dcvar_dynamic", "constant", "hmm", "multilevel", "sem")
  expect_equal(res1$model, default_expected)
  expect_equal(res1$backend, rep("rstan", length(default_expected)))
  expect_true(all(file.exists(res1$stan_file)))
  expect_true(all(res1$elapsed_sec >= 0))
  # Merge-order safe: if two default model names resolve to the same .stan file,
  # the second hits L1 cache without compiling a duplicate translation unit.
  expect_equal(res1$cached, duplicated(res1$stan_file))
  n_default_unique <- length(unique(res1$stan_file))
  expect_equal(compile_calls, n_default_unique)

  # Second call reports cached = TRUE for all default models without recompiling
  res2 <- dcvar_compile(backend = "rstan", cache_dir = tmp_cache, quiet = TRUE)
  expect_equal(res2$cached, rep(TRUE, length(default_expected)))
  expect_equal(compile_calls, n_default_unique)

  # Clearing L1 only still reports cached = TRUE via L2 disk hit
  rm(list = ls(envir = .rstan_model_cache, all.names = TRUE), envir = .rstan_model_cache)
  res3 <- dcvar_compile("constant", backend = "rstan", cache_dir = tmp_cache, quiet = TRUE)
  expect_equal(res3$cached, TRUE)
  expect_equal(compile_calls, n_default_unique)

  # "all" + causal SEM models + deduplication; already-cached subset stays cached = TRUE
  already_cached_files <- unique(res1$stan_file)
  res_all <- dcvar_compile(
    models = c("all", "constant", "latent_covariate", "latent_mediator_baseline"),
    backend = "rstan",
    cache_dir = tmp_cache,
    quiet = TRUE
  )
  expect_equal(
    res_all$model,
    c("dcvar", "dcvar_dynamic", "constant", "hmm", "hmm_switching",
      "multilevel", "sem", "latent_covariate", "latent_mediator_baseline")
  )
  expected_all_cached <- res_all$stan_file %in% already_cached_files | duplicated(res_all$stan_file)
  expect_equal(res_all$cached, expected_all_cached)
  expect_equal(compile_calls, length(unique(c(already_cached_files, res_all$stan_file))))

  # quiet = FALSE emits informative progress messages
  expect_message(
    dcvar_compile("constant", backend = "rstan", cache_dir = tmp_cache, quiet = FALSE),
    "Stan cache ready"
  )
})

test_that("dcvar_compile() deduplicates compilation when multiple models alias one .stan file", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  tmp_cache <- tempfile("dcvar-alias-compile-")
  on.exit(unlink(tmp_cache, recursive = TRUE), add = TRUE)

  shared_stan <- dcvar_stan_path("dcvar_dynamic")
  compile_calls <- 0L
  testthat::local_mocked_bindings(
    .resolve_compile_stan_path = function(model, ...) shared_stan,
    .invoke_rstan_stan_model = function(stan_file, include_path) {
      compile_calls <<- compile_calls + 1L
      .make_mock_stanmodel(paste0("alias-", compile_calls))
    }
  )

  res_cold <- dcvar_compile(c("dcvar", "dcvar_dynamic"), backend = "rstan", cache_dir = tmp_cache, quiet = TRUE)
  expect_equal(res_cold$model, c("dcvar", "dcvar_dynamic"))
  expect_equal(res_cold$cached, c(FALSE, TRUE))
  expect_equal(compile_calls, 1L)

  # Even with force_recompile = TRUE, the shared .stan file is compiled only once per call
  res_forced <- dcvar_compile(
    c("dcvar", "dcvar_dynamic"),
    backend = "rstan",
    cache_dir = tmp_cache,
    force_recompile = TRUE,
    quiet = TRUE
  )
  expect_equal(res_forced$cached, c(FALSE, TRUE))
  expect_equal(compile_calls, 2L)
})

test_that("dcvar_compile() supports cmdstanr cache tracking and validates inputs", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  tmp_cache <- tempfile("dcvar-cmdstanr-mock-")
  on.exit(unlink(tmp_cache, recursive = TRUE), add = TRUE)

  testthat::local_mocked_bindings(
    .resolve_backend = function(backend, ...) "cmdstanr",
    .invoke_cmdstanr_model = function(stan_file, exe_file, include_path, force_recompile, quiet) {
      writeLines("mock-binary", exe_file)
      Sys.setFileTime(exe_file, Sys.time() + 5)
      structure(list(exe = exe_file), class = "CmdStanModel")
    }
  )

  r1 <- dcvar_compile("constant", backend = "cmdstanr", cache_dir = tmp_cache, quiet = TRUE)
  expect_equal(r1$backend, "cmdstanr")
  expect_false(r1$cached)

  r2 <- dcvar_compile("constant", backend = "cmdstanr", cache_dir = tmp_cache, quiet = TRUE)
  expect_true(r2$cached)

  r3 <- dcvar_compile(
    "constant",
    backend = "cmdstanr",
    cache_dir = tmp_cache,
    force_recompile = TRUE,
    quiet = TRUE
  )
  expect_false(r3$cached)

  # Validation errors
  expect_error(dcvar_compile(character(0)), "non-empty character vector")
  expect_error(dcvar_compile(NA_character_), "non-empty character vector")
  expect_error(dcvar_compile("not_a_model"), "Unknown model")
  expect_error(dcvar_compile("latent_covariate", margins = "gamma"), "Causal SEM")
  expect_error(dcvar_compile("latent_outcome", copula = "clayton"), "Causal SEM")
  expect_error(dcvar_compile("constant", force_recompile = NA), "force_recompile")
  expect_error(dcvar_compile("constant", quiet = NA), "quiet")
})

test_that(".install_cmdstanr_exe_atomic() installs and overwrites cached executables cleanly", {
  tmp_root <- tempfile("dcvar-atomic-exe-")
  src_dir <- file.path(tmp_root, "build")
  cache_dir <- file.path(tmp_root, "cache")
  dir.create(src_dir, recursive = TRUE)
  on.exit(unlink(tmp_root, recursive = TRUE), add = TRUE)

  built_1 <- file.path(src_dir, "model_v1")
  built_2 <- file.path(src_dir, "model_v2")
  writeLines("binary-v1", built_1)
  writeLines("binary-v2", built_2)

  exe_file <- .compiled_exe_path(
    cache_dir,
    .cmdstanr_cache_key("0123456789abcdef0123456789abcdef", cmdstan_ver = "2.40.0")
  )

  # Creates cache_dir on demand and leaves no .tmp artifacts behind
  out_1 <- .install_cmdstanr_exe_atomic(built_1, exe_file)
  expect_identical(out_1, exe_file)
  expect_true(file.exists(exe_file))
  expect_equal(readLines(exe_file), "binary-v1")
  expect_equal(list.files(cache_dir, all.files = TRUE, no.. = TRUE), basename(exe_file))
  expect_true(.is_dcvar_cache_file(exe_file))

  # Overwriting an existing cached executable replaces its contents cleanly
  .install_cmdstanr_exe_atomic(built_2, exe_file)
  expect_equal(readLines(exe_file), "binary-v2")
  expect_equal(list.files(cache_dir, all.files = TRUE, no.. = TRUE), basename(exe_file))
})


# -- dcvar_clear_cache() ------------------------------------------------------

test_that("dcvar_clear_cache() removes only dcvar artifacts and honors memory flag", {
  restore <- .snapshot_cache_env()
  on.exit(restore(), add = TRUE)

  tmp_cache <- tempfile("dcvar-clear-cache-")
  dir.create(tmp_cache)
  on.exit(unlink(tmp_cache, recursive = TRUE), add = TRUE)

  # Populate real-shaped dcvar cache artifacts
  rstan_art <- file.path(tmp_cache, "0123456789abcdef0123456789abcdef_rstan.rds")
  cmdstan_art <- file.path(tmp_cache, "fedcba9876543210fedcba9876543210_cmdstanr_2.35.0")
  cmdstan_exe <- file.path(tmp_cache, "fedcba9876543210fedcba9876543210_cmdstanr_2.35.0.exe")
  stale_tmp <- file.path(tmp_cache, "0123456789abcdef0123456789abcdef_a1b2c3.tmp")
  for (f in c(rstan_art, cmdstan_art, cmdstan_exe, stale_tmp)) {
    writeLines("artifact", f)
  }

  # Populate unrelated files and directories that MUST NOT be deleted
  user_rds <- file.path(tmp_cache, "my_saved_fit.rds")
  short_rds <- file.path(tmp_cache, "abc_rstan.rds")
  user_txt <- file.path(tmp_cache, "README.txt")
  sub_dir <- file.path(tmp_cache, "0123456789abcdef0123456789abcdef_rstan.rds_dir")
  writeLines("keep", user_rds)
  writeLines("keep", short_rds)
  writeLines("keep", user_txt)
  dir.create(sub_dir)

  assign("sentinel_key", .make_mock_stanmodel("mem"), envir = .rstan_model_cache)

  # memory = FALSE preserves .rstan_model_cache
  vis <- withVisible(dcvar_clear_cache(tmp_cache, memory = FALSE))
  expect_false(vis$visible)
  expect_length(vis$value, 4L)
  expect_false(any(file.exists(c(rstan_art, cmdstan_art, cmdstan_exe, stale_tmp))))
  expect_true(all(file.exists(c(user_rds, short_rds, user_txt))))
  expect_true(dir.exists(sub_dir))
  expect_true(exists("sentinel_key", envir = .rstan_model_cache, inherits = FALSE))

  # memory = TRUE clears .rstan_model_cache as well
  dcvar_clear_cache(tmp_cache, memory = TRUE)
  expect_false(exists("sentinel_key", envir = .rstan_model_cache, inherits = FALSE))

  # Non-existent cache directory returns character(0) cleanly
  missing_dir <- tempfile("dcvar-nonexistent-cache-")
  expect_equal(dcvar_clear_cache(missing_dir, memory = FALSE), character(0))

  expect_error(dcvar_clear_cache("", memory = FALSE), "cache_dir")
  expect_error(dcvar_clear_cache(tmp_cache, memory = NA), "memory")
})


# -- Cross-session rstan persistence integration test -------------------------

test_that("rstan compiled model persists across fresh Rscript --vanilla sessions without recompiling", {
  skip_if_no_rstan()

  tmp_root <- tempfile("dcvar-cross-session-")
  tmp_cache <- file.path(tmp_root, "cache")
  dir.create(tmp_cache, recursive = TRUE)
  stan_file <- file.path(tmp_root, "mini_norm.stan")
  writeLines(
    c(
      "data { int<lower=1> N; vector[N] y; }",
      "parameters { real mu; }",
      "model { mu ~ normal(0, 5); y ~ normal(mu, 1); }"
    ),
    stan_file
  )
  on.exit(unlink(tmp_root, recursive = TRUE), add = TRUE)

  ctx <- .dcvar_rscript_context()
  load_snippet <- ctx$load_snippet
  rscript_bin <- ctx$rscript_bin

  # Subprocess 1: compile minimal Stan model from scratch into tmp_cache
  script_1 <- file.path(tmp_root, "subproc_compile.R")
  writeLines(
    c(
      load_snippet,
      sprintf("m <- dcvar:::.compile_model_backend(%s, backend = 'rstan', cache_dir = %s, quiet = TRUE)",
              deparse(stan_file), deparse(tmp_cache)),
      "stopifnot(inherits(m, 'stanmodel'))",
      "stopifnot(identical(dcvar:::.compile_cache_state$last_hit, FALSE))",
      "cat('SUBPROC1_OK\\n')"
    ),
    script_1
  )

  out_1 <- system2(rscript_bin, c("--vanilla", script_1), stdout = TRUE, stderr = TRUE)
  status_1 <- attr(out_1, "status") %||% 0L
  expect_equal(status_1, 0L, info = paste(out_1, collapse = "\n"))
  expect_true(any(grepl("SUBPROC1_OK", out_1)), info = paste(out_1, collapse = "\n"))

  rds_files <- list.files(tmp_cache, pattern = "_rstan\\.rds$", full.names = TRUE)
  expect_length(rds_files, 1L)

  # Subprocess 2: fresh Rscript --vanilla process reloads from tmp_cache WITHOUT
  # invoking rstan::stan_model (verified by poisoning .invoke_rstan_stan_model)
  # and draws valid MCMC samples from the reloaded DSO.
  script_2 <- file.path(tmp_root, "subproc_reload_sample.R")
  out_rds <- file.path(tmp_root, "subproc2_result.rds")
  writeLines(
    c(
      load_snippet,
      "utils::assignInNamespace('.invoke_rstan_stan_model', function(...) stop('UNEXPECTED_CPP_RECOMPILE'), ns = 'dcvar')",
      sprintf("m <- dcvar:::.compile_model_backend(%s, backend = 'rstan', cache_dir = %s, quiet = TRUE)",
              deparse(stan_file), deparse(tmp_cache)),
      "stopifnot(inherits(m, 'stanmodel'))",
      "stopifnot(isTRUE(dcvar:::.compile_cache_state$last_hit))",
      "fit <- dcvar:::.sample_model(",
      "  compiled_model = m,",
      "  stan_data = list(N = 6L, y = c(1.8, 2.1, 1.9, 2.2, 2.0, 2.0)),",
      "  backend = 'rstan',",
      "  chains = 1L, iter_warmup = 50L, iter_sampling = 50L,",
      "  adapt_delta = 0.8, max_treedepth = 10L,",
      "  seed = 123L, cores = 1L, init = 'random', refresh = 0L",
      ")",
      "draws_mat <- dcvar:::.fit_draws(fit, variables = 'mu', format = 'draws_matrix', backend = 'rstan')",
      sprintf("saveRDS(list(hit = dcvar:::.compile_cache_state$last_hit, nrow = nrow(draws_mat), mean_mu = mean(draws_mat[, 'mu'])), %s)",
              deparse(out_rds)),
      "cat('SUBPROC2_OK\\n')"
    ),
    script_2
  )

  out_2 <- system2(rscript_bin, c("--vanilla", script_2), stdout = TRUE, stderr = TRUE)
  status_2 <- attr(out_2, "status") %||% 0L
  expect_equal(status_2, 0L, info = paste(out_2, collapse = "\n"))
  expect_true(any(grepl("SUBPROC2_OK", out_2)), info = paste(out_2, collapse = "\n"))
  expect_true(file.exists(out_rds))

  res_2 <- readRDS(out_rds)
  expect_true(res_2$hit)
  expect_equal(res_2$nrow, 50L)
  expect_true(is.finite(res_2$mean_mu) && abs(res_2$mean_mu - 2.0) < 1.0)
})
