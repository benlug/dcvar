#' dcvar: Copula VAR models for bivariate time series
#'
#' `dcvar` focuses on copula VAR(1) workflows for bivariate time series. Most
#' bundled models use Gaussian copulas. The core single-level Gaussian-copula
#' models [dcvar()], [dcvar_hmm()], and [dcvar_constant()] support normal,
#' exponential, skew-normal, and gamma margins. [dcvar_constant()] additionally
#' supports a Clayton copula baseline with normal margins or a per-variable
#' (mixed) margin vector.
#'
#' Per-variable (mixed) margins let each variable take its own marginal family.
#' Across all model families a length-2 `margins` vector may combine any of
#' normal, exponential, skew-normal, and gamma per dimension (routing to a
#' generic mixed-margins Stan model). Homogeneous skew-normal and gamma
#' multilevel/SEM fits also route through the mixed engines internally.
#'
#' Experimental extensions via [dcvar_multilevel()] and [dcvar_sem()] provide a
#' narrower diagnostic interface than the core models. Both support normal,
#' exponential, skew-normal, and gamma margins for single-family and
#' per-variable specifications; the SEM model also provides a naive row-mean
#' score method.
#'
#' Estimation uses Stan through `rstan` by default, with optional `cmdstanr`
#' backend support. PIT diagnostics are approximate posterior-mean plug-in
#' diagnostics. PSIS-LOO model comparison is available for the supported
#' single-level models.
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
#' @importFrom stats coef complete.cases cor quantile qnorm rnorm runif sd setNames
#' @importFrom utils head
#' @importFrom rlang .data %||% arg_match caller_env hash
#' @importFrom rstan sampling stan_model
#' @importFrom cli cli_abort cli_warn cli_inform cli_alert_success
## usethis namespace: end
NULL
