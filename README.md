# dcvar: Dynamic Copula VAR Models for Time-Varying Dependence <a href="https://benlug.github.io/dcvar/"><img src="man/figures/logo.png" align="right" height="138" alt="dcvar website" /></a>

<!-- badges: start -->
[![R-CMD-check](https://github.com/benlug/dcvar/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/benlug/dcvar/actions/workflows/R-CMD-check.yaml)
[![CRAN status](https://www.r-pkg.org/badges/version/dcvar)](https://CRAN.R-project.org/package=dcvar)
[![CRAN monthly downloads](https://cranlogs.r-pkg.org/badges/dcvar)](https://CRAN.R-project.org/package=dcvar)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![License: GPL v3+](https://img.shields.io/badge/License-GPL%20v3%2B-blue.svg)](https://www.gnu.org/licenses/gpl-3.0.en.html)
<!-- badges: end -->

When two variables are observed repeatedly over time, standard vector autoregressive (VAR) models treat the contemporaneous correlation between their innovations as fixed and assume Gaussian residuals. In many longitudinal applications—such as ecological momentary assessment, dyadic interaction, or macro-financial series—cross-series coupling changes over time and innovations can be skewed or bounded.

**dcvar** fits Bayesian first-order copula VAR models in [Stan](https://mc-stan.org/) (via [`rstan`](https://mc-stan.org/rstan/) or [`cmdstanr`](https://mc-stan.org/cmdstanr/)). Using Sklar's representation, each model separates univariate autoregressive dynamics and marginal innovation distributions from a copula that governs contemporaneous dependence. Depending on the substantive question, that dependence can drift smoothly as a random walk, switch between discrete Markov regimes, respond to observed covariates, or remain constant over time. Beyond time-series models, the package also includes two-group Bayesian causal structural equation models (SEMs) for cross-sectional designs with ordinal indicators.

## Installation

Install the latest CRAN release or the development version from GitHub:

```r
install.packages("dcvar")

# Development version
remotes::install_github("benlug/dcvar")
```

`rstan` is used by default. Optional support for `cmdstanr` and skew-normal simulation utilities can be added via:

```r
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()
install.packages("sn")
```

To avoid recompiling Stan models in new R sessions, you can enable persistent user-level model caching once:

```r
dcvar::dcvar_cache_dir(persist = TRUE)
dcvar::dcvar_compile()
```

## Quick Example

```r
library(dcvar)

# Simulate a bivariate VAR(1) with linearly decreasing copula correlation
sim <- simulate_dcvar(
  n_time = 150,
  rho_trajectory = rho_decreasing(150, rho_start = 0.7, rho_end = 0.3),
  seed = 42
)

# Fit competing dynamic, regime-switching, and constant dependence models
fit_dc  <- dcvar(sim$Y_df, vars = c("y1", "y2"))
fit_hmm <- dcvar_hmm(sim$Y_df, vars = c("y1", "y2"), K = 2)
fit_con <- dcvar_constant(sim$Y_df, vars = c("y1", "y2"))

# Inspect posterior estimates, visualize rho_t, and compare predictive fit
summary(fit_dc)
plot_rho(fit_dc, true_rho = sim$true_params$rho)
dcvar_compare(dcvar = fit_dc, hmm = fit_hmm, constant = fit_con)
```

## Overview of Model Classes

| Function | Model structure | How dependence and dynamics are modeled | Status |
| --- | --- | --- | --- |
| `dcvar()` | Single-series VAR(1) | Smooth Fisher-$z$ random walk in $\rho_t$; optional random-walk VAR slopes and scales | Core |
| `dcvar_hmm()` | Markov-switching VAR(1) | $K$-state hidden Markov switching in $\rho_t$ (and optionally intercepts, slopes, scales, or margins) | Core |
| `dcvar_constant()` | Single-series VAR(1) | Time-invariant Gaussian or Clayton copula | Core |
| `dcvar_covariate()` | Single-series VAR(1) | Fisher-$z$ correlation regressed on observed covariates, with optional residual drift | Core |
| `dcvar_multilevel()` | Hierarchical panel VAR(1) | Unit-specific random VAR slopes, global copula correlation, optional shared time drift | Experimental |
| `dcvar_sem()` | Latent-state VAR(1) | Fixed-loading measurement model or observed-score baseline; optional latent drift | Experimental |
| `dcvar_causal_sem()` | Cross-sectional two-group SEM | Ordinal probit measurement with group-specific structural paths and variances | Core |

### Flexible marginal distributions

Because marginal distributions enter the copula through their probability integral transforms, `dcvar()`, `dcvar_hmm()`, `dcvar_constant(copula = "gaussian")`, `dcvar_multilevel()`, and `dcvar_sem()` accept `"normal"`, `"exponential"`, `"skew_normal"`, and `"gamma"` innovations—either shared across both variables or mixed per series, such as `margins = c("normal", "exponential")`. Shifted exponential and gamma margins take a `skew_direction` vector (`1` for right-skewed, `-1` for left-skewed). `dcvar_constant(copula = "clayton")` supports normal and mixed margins for lower-tail dependence, while `dcvar_covariate()` assumes normal margins.

### Time-varying dynamics and regime switching

When autoregressive carry-over or volatility also changes over time, `dcvar()` lets you relax time invariance selectively: `tv_phi` (`TRUE`, `"ar"`, `"cross"`, or explicit names like `c("phi11", "phi22")`) adds non-centered random walks to the VAR(1) slopes, and `tv_sigma = TRUE` allows innovation standard deviations to drift over time. Both extensions carry over to `dcvar_multilevel()` (as shared population trends around person-specific random slopes) and to `dcvar_sem(method = "indicator")`.

In `dcvar_hmm()`, setting `switch = "rho"` (the default) switches only the copula correlation across ordered regimes, whereas passing subsets of `c("rho", "mu", "phi", "sigma")` or per-state `margins` estimates a broader Markov-switching VAR(1).

### Causal SEM with ordinal indicators

For cross-sectional treatment-control studies where a baseline covariate, mediator, or outcome is measured through ordinal Likert items rather than observed without error, `dcvar_causal_sem()` fits two-group ordered probit structural equation models (`"latent_covariate"`, `"latent_outcome"`, `"latent_mediator"`, and `"latent_mediator_baseline"`):

```r
sim_sem <- simulate_dcvar_causal_sem(n = c(100, 100), model = "latent_mediator", seed = 42)
fit_sem <- do.call(dcvar_causal_sem, c(sim_sem$args, list(seed = 42)))
causal_effects(fit_sem)
```

`causal_effects()` computes full posterior distributions for the average treatment effect (ATE), treatment-covariate interaction, average direct effect (ADE), and average indirect effect (AIE) under customizable target population weights.

## Workflow: Summaries, Diagnostics, and Comparison

- **Posterior extraction**: `summary()`, `coef()`, `var_params()`, `rho_trajectory()`, `phi_trajectory()`, `sigma_trajectory()`, `hmm_states()`, `random_effects()`, `latent_states()`, `draws()`, and `as.data.frame()` provide consistent access to posterior estimates and draws.
- **Predictions**: `fitted()` and `predict()` compute one-step-ahead conditional means and predictive intervals across time-series classes, while `predict()` on causal SEM fits simulates outcomes and ordinal item responses for new person factors.
- **Diagnostics**: `dcvar_diagnostics()` summarizes split-$\hat{R}$, bulk and tail effective sample sizes, divergences, tree-depth hits, and E-BFMI. Residual fit can be inspected with `plot_ppc()`, `pit_values()`, `pit_test()`, and `plot_pit()`, and `applicability_check()` screens skewed constant copula-VAR fits for boundary pile-up pathologies.
- **Model comparison**: `loo()` and `dcvar_compare()` evaluate Pareto-smoothed importance sampling leave-one-out cross-validation (`PSIS-LOO`), automatically flagging comparisons that mix state-marginalized and latent-conditioned likelihoods.

## Articles and Further Reading

- [Getting Started with dcvar](https://benlug.github.io/dcvar/articles/getting-started.html): first model fit, diagnostics, posterior trajectories, and baseline comparison.
- [Comparing Copula VAR Models](https://benlug.github.io/dcvar/articles/model-comparison.html): smooth drift vs. Markov regimes vs. constant coupling, mixed margins, and time-varying VAR parameters.
- [Simulation Study Tools](https://benlug.github.io/dcvar/articles/simulation-tools.html): trajectory generators, data-generating processes, standalone Stan data preparation, and Monte Carlo recovery metrics.
- [Bayesian Causal SEM with Ordinal Indicators](https://benlug.github.io/dcvar/articles/causal-sem.html): two-group ordered probit measurement, identification, target weights, and direct/indirect causal effects.
- [End-to-End Walkthrough](https://benlug.github.io/dcvar/articles/dcvar-walkthrough.html): side-by-side reference workflow across every model class in the package.
- Citation: `citation("dcvar")` · Issues & feature requests: <https://github.com/benlug/dcvar/issues>
