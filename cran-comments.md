## Test environments

* local Ubuntu 26.04.1 LTS, R 4.5.2 (release)
* GitHub Actions (`ubuntu-latest`): R release, R devel
* GitHub Actions (`macos-latest`, arm64): R release
* GitHub Actions (`windows-latest`, x86_64): R release

## R CMD check results

0 errors | 0 warnings | 0 notes

* On CRAN incoming checks, a `NOTE` is expected for
  `Additional_repositories: https://stan-dev.r-universe.dev`, which is used to
  provide the optional `Suggests` package `cmdstanr` (>= 0.8.0). All model
  fitting, examples, and tests default to `rstan` and run without `cmdstanr`.

## Release summary (dcvar 0.13.0, updating 0.9.3 on CRAN)

* Added two-group Bayesian causal structural equation models with ordinal
  indicators (`dcvar_causal_sem()`, `causal_effects()`,
  `prepare_causal_sem_data()`, `simulate_dcvar_causal_sem()`, and S3 methods),
  plus within-chain `reduce_sum()` multithreading (`threads_per_chain`,
  `grainsize`) for `dcvar_multilevel()` and `dcvar_causal_sem()`.
* Added cross-session Stan compilation caching (`dcvar_compile()`,
  `dcvar_cache_dir()`, `dcvar_clear_cache()`, keeping `tempdir()` as the
  CRAN-compliant default) and consolidated bundled Stan programs in
  `inst/stan/` into 18 canonical engines.
* Extended diagnostic/comparison methods (`plot_diagnostics()`,
  `as.data.frame()`, `loo()`), resolved RNG/plotting/extractor edge cases,
  and rewrote package vignettes and documentation.
