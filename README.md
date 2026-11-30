# dcvar: Dynamic Copula VAR Models for Time-Varying Dependence

[<img src="man/figures/logo.png" align="right" width="15%" height="15%" alt="dcvar logo"/>](https://github.com/benlug/dcvar)

<!-- badges: start -->
[![R-CMD-check](https://github.com/benlug/dcvar/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/benlug/dcvar/actions/workflows/R-CMD-check.yaml)
[![CRAN status](https://www.r-pkg.org/badges/version/dcvar)](https://CRAN.R-project.org/package=dcvar)
[![CRAN downloads](https://cranlogs.r-pkg.org/badges/grand-total/dcvar)](https://CRAN.R-project.org/package=dcvar)
[![CRAN monthly downloads](https://cranlogs.r-pkg.org/badges/dcvar)](https://CRAN.R-project.org/package=dcvar)
[![Lifecycle: experimental](https://img.shields.io/badge/lifecycle-experimental-orange.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![License: GPL v3+](https://img.shields.io/badge/License-GPL%20v3%2B-blue.svg)](https://www.gnu.org/licenses/gpl-3.0.en.html)
<!-- badges: end -->

`dcvar` estimates Bayesian copula vector autoregressive models of order one for
bivariate time series. Each specification decomposes the joint innovation
density into univariate marginal distributions and a copula governing
contemporaneous dependence. The marginal innovations may follow normal, shifted
exponential, skew-normal, or shifted gamma distributions, either homogeneously
or with distinct families across series, while a Gaussian copula (or a Clayton
copula in the time-invariant baseline) parameterizes cross-sectional
association. Posterior inference is performed via Hamiltonian Monte Carlo in
[Stan](https://mc-stan.org/) through [`rstan`](https://mc-stan.org/rstan/) or
[`cmdstanr`](https://mc-stan.org/cmdstanr/).

Across the time-series specifications, copula dependence can be held constant,
modeled as a Gaussian random walk on the Fisher z scale, governed by a discrete
Markov chain, or regressed on observed covariates, with hierarchical panel and
latent-process extensions available for multi-unit and measurement-error
settings. In addition, the package provides cross-sectional two-group Bayesian
structural equation models with ordinal probit indicators for estimating
average, conditional, direct, and indirect treatment effects.

## Installation

Install the CRAN release or the development version from GitHub:

```r
install.packages("dcvar")

# Development version
remotes::install_github("benlug/dcvar")
```

`rstan` is the default backend. Optional support for `cmdstanr` and skew-normal
simulation/utilities can be installed via:

```r
install.packages("cmdstanr", repos = c("https://stan-dev.r-universe.dev", getOption("repos")))
cmdstanr::install_cmdstan()
install.packages("sn")
```

## Example

```r
library(dcvar)

sim <- simulate_dcvar(
  n_time = 150,
  rho_trajectory = rho_decreasing(150, rho_start = 0.7, rho_end = 0.3),
  seed = 42
)

fit_dc  <- dcvar(sim$Y_df, vars = c("y1", "y2"))
fit_hmm <- dcvar_hmm(sim$Y_df, vars = c("y1", "y2"), K = 2)
fit_con <- dcvar_constant(sim$Y_df, vars = c("y1", "y2"))

summary(fit_dc)
plot_rho(fit_dc, true_rho = sim$true_params$rho)
dcvar_compare(dcvar = fit_dc, hmm = fit_hmm, constant = fit_con)
```

## Model Specifications

| Function | Structure | Dependence and dynamics | Scope |
| --- | --- | --- | --- |
| `dcvar()` | Single-series VAR(1) | Fisher z random-walk correlation; optional random-walk VAR slopes and scales | Core |
| `dcvar_hmm()` | Markov-switching VAR(1) | K-state regime switching in copula correlation, optionally in intercepts, slopes, scales, and margins | Core |
| `dcvar_constant()` | Single-series VAR(1) | Time-invariant Gaussian or Clayton copula | Core |
| `dcvar_covariate()` | Single-series VAR(1) | Fisher z correlation regressed on observed covariates, with optional residual drift | Core |
| `dcvar_multilevel()` | Hierarchical panel VAR(1) | Unit-specific random VAR slopes, global copula correlation, optional shared time drift | Experimental |
| `dcvar_sem()` | Latent VAR(1) | Fixed-loading measurement model or observed-score baseline; optional latent time drift | Experimental |
| `dcvar_causal_sem()` | Cross-sectional two-group SEM | Ordinal probit measurement with group-specific structural paths and variances | Core |

### Marginal families

Because the copula separates marginal behavior from cross-series association,
`dcvar()`, `dcvar_hmm()`, `dcvar_constant(copula = "gaussian")`,
`dcvar_multilevel()`, and `dcvar_sem()` accept `"normal"`, `"exponential"`,
`"skew_normal"`, and `"gamma"` either as a scalar or as a length-two vector
such as `margins = c("normal", "exponential")`. Exponential and gamma margins
require a `skew_direction` vector (`1` for right-skewed, `-1` for left-skewed).
`dcvar_constant(copula = "clayton")` supports normal and mixed margins;
`dcvar_covariate()` assumes normal margins.

### Time-varying parameters and regime switching

In `dcvar()`, `tv_phi` (`TRUE`, `"ar"`, `"cross"`, or explicit coefficient
names such as `c("phi11", "phi22")`) introduces non-centered random walks on
selected VAR(1) slopes, and `tv_sigma = TRUE` introduces log-scale random walks
(or a smooth softplus barrier for shifted exponential and gamma margins) on the
innovation scales. Analogous `tv_phi` and `tv_sigma` specifications are
available in `dcvar_multilevel()` as shared population drifts around
unit-specific random baselines and in `dcvar_sem(method = "indicator")` alongside
Fisher z correlation drift.

In `dcvar_hmm()`, the default `switch = "rho"` restricts regime switching to
the ordered state correlations, whereas passing subsets of
`c("rho", "mu", "phi", "sigma")` or a length-K list of `margins` estimates a
fuller Markov-switching VAR(1); `hmm_state_params()` extracts the resulting
regime-specific parameters.

### Causal SEM with ordinal indicators

`dcvar_causal_sem()` fits two-group structural equation models in which a
latent covariate (`"latent_covariate"`), latent outcome (`"latent_outcome"`),
post-treatment mediator (`"latent_mediator"`), or baseline mediator
(`"latent_mediator_baseline"`) is measured by three ordinal probit indicators
with shared loadings and thresholds across groups and free treated-group item
residual standard deviations:

```r
sim_sem <- simulate_dcvar_causal_sem(n = c(100, 100), model = "latent_mediator", seed = 42)
fit_sem <- do.call(dcvar_causal_sem, c(sim_sem$args, list(seed = 42)))
causal_effects(fit_sem)
```

`causal_effects()` evaluates posterior draws and summaries of the average
treatment effect, treatment-covariate interaction, average direct effect, and
average indirect effect under user-specified `target_weights`.

## Inference, Diagnostics, and Model Comparison

Posterior summaries and draws are accessed via `summary()`, `coef()`,
`var_params()`, `rho_trajectory()`, `phi_trajectory()`, `sigma_trajectory()`,
`dependence_summary()`, `draws()`, and `as.data.frame()`. One-step-ahead
`fitted()` and `predict()` methods are provided for the time-series classes
(unit-specific for multilevel models; on the latent `"link"` or indicator
`"response"` scale for `dcvar_sem()`), while `predict()` on
`dcvar_causal_sem_fit` objects simulates replicated outcomes and ordinal
indicators integrating over new person factors.

`dcvar_diagnostics()` reports split-Rhat, bulk and tail effective sample sizes,
divergent transitions, tree-depth saturations, and E-BFMI. Heuristic residual
checks via posterior-mean probability integral transforms (`pit_values()`,
`pit_test()`) are available for single-level models, and posterior predictive
density overlays (`plot_ppc()`) are supported for normal and exponential
margins. For constant copula-VAR fits under skewed margins,
`applicability_check()` screens for boundary point masses and autoregressive
dynamics collapse against an OLS VAR(1) anchor.

Approximate leave-one-out cross-validation via `loo()` and `dcvar_compare()` is
implemented for single-level, covariate, multilevel, and naive-score SEM fits;
comparisons that combine state-marginalized likelihoods with latent-conditioned
likelihoods emit a diagnostic warning.

## Documentation and Citation

- Vignettes: [Getting started](vignettes/getting-started.Rmd),
  [Model comparison](vignettes/model-comparison.Rmd),
  [Simulation tools](vignettes/simulation-tools.Rmd), and
  [Bayesian causal SEM](vignettes/causal-sem.Rmd)
- End-to-end Quarto walkthrough:
  [vignettes/dcvar-walkthrough.qmd](https://github.com/benlug/dcvar/blob/main/vignettes/dcvar-walkthrough.qmd)
- Package citation: `citation("dcvar")`
- Bug reports and feature requests: <https://github.com/benlug/dcvar/issues>
