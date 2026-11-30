# ============================================================================
# Margin Type Infrastructure
# ============================================================================

#' Valid margin types
#' @noRd
.valid_margins <- c("normal", "exponential", "skew_normal", "gamma")

#' Valid copula families
#' @noRd
.valid_copulas <- c("gaussian", "clayton")

#' Declarative mapping from margin family to sampled Stan parameter roots
#' @noRd
.margin_sampled_roots <- list(
  normal = "sigma_eps",
  exponential = "eta",
  skew_normal = c("omega", "delta"),
  gamma = c("eta", "shape_gam")
)

#' Declarative mapping from margin family to reportable Stan scale/shape roots
#' @noRd
.margin_report_roots <- list(
  normal = "sigma_eps",
  exponential = "sigma_exp",
  skew_normal = c("omega", "delta"),
  gamma = c("sigma_gam", "shape_gam")
)

#' Skew-normal residual SD as a fraction of omega
#' @noRd
.skew_normal_residual_sd_factor <- function(delta) {
  sqrt(1 - 2 * delta^2 / pi)
}

#' Per-dimension margin family codes passed to the generic mixed Stan model
#' @noRd
.family_codes <- c(normal = 1L, exponential = 2L, skew_normal = 3L, gamma = 4L)

#' Collapse an all-identical margins vector to a single string
#' @noRd
.normalize_margins_spec <- function(margins) {
  if (length(margins) > 1L && length(unique(margins)) == 1L) {
    margins[[1L]]
  } else {
    margins
  }
}

#' Is this a genuinely mixed (per-variable) margin specification?
#' @noRd
.is_mixed_margins <- function(margins) {
  length(margins) > 1L && length(unique(margins)) > 1L
}

#' Does this SEM/multilevel margin spec use the generic mixed engine?
#' @noRd
.uses_sem_multilevel_mixed_engine <- function(model_type, margins) {
  if (!model_type %in% c("multilevel", "sem", "sem_naive")) {
    return(FALSE)
  }
  if (.is_mixed_margins(margins)) {
    return(TRUE)
  }

  length(margins) >= 1L &&
    length(unique(margins)) == 1L &&
    margins[[1L]] %in% c("skew_normal", "gamma")
}

#' Margin vector passed to a SEM/multilevel mixed engine
#' @noRd
.sem_multilevel_engine_margins <- function(model_type, margins, D = 2L) {
  if (!.uses_sem_multilevel_mixed_engine(model_type, margins)) {
    return(margins)
  }
  if (.is_mixed_margins(margins)) {
    return(margins)
  }

  rep(margins[[1L]], D)
}

#' Sampled per-dimension margin parameters to monitor for a mixed fit
#' @noRd
.mixed_diagnostic_margin_vars <- function(margins) {
  unlist(lapply(seq_along(margins), function(i) {
    paste0(.margin_sampled_roots[[margins[[i]]]], "[", i, "]")
  }), use.names = FALSE)
}

#' Per-dimension scale/shape variables to display in trace plots for a mixed fit
#' @noRd
.mixed_plot_margin_vars <- function(margins) {
  unlist(lapply(seq_along(margins), function(i) {
    paste0(.margin_report_roots[[margins[[i]]]], "[", i, "]")
  }), use.names = FALSE)
}

#' Per-dimension scale/shape variables to report for a mixed fit
#' @noRd
.mixed_margin_report_vars <- function(margins) {
  out <- list()
  for (fam in names(.margin_report_roots)) {
    dims <- which(margins == fam)
    if (length(dims) > 0L) {
      for (root in .margin_report_roots[[fam]]) {
        out[[root]] <- paste0(root, "[", dims, "]")
      }
    }
  }
  out
}

#' Reportable per-state, per-dimension scale/shape variables for the switching HMM
#' @noRd
.hmm_switching_report_vars <- function(margins_char, Mrg_K) {
  D <- ncol(margins_char)
  groups <- list()
  for (m in seq_len(Mrg_K)) {
    for (d in seq_len(D)) {
      for (nm in .margin_report_roots[[margins_char[m, d]]]) {
        groups[[nm]] <- c(groups[[nm]], paste0(nm, "[", m, ",", d, "]"))
      }
    }
  }
  groups
}

#' Sampled per-state, per-dimension margin parameters for the switching HMM
#' @noRd
.hmm_switching_diagnostic_margin_vars <- function(margins_char, Mrg_K) {
  D <- ncol(margins_char)
  grid <- expand.grid(d = seq_len(D), m = seq_len(Mrg_K))
  unlist(lapply(seq_len(nrow(grid)), function(idx) {
    m <- grid$m[[idx]]
    d <- grid$d[[idx]]
    paste0(.margin_sampled_roots[[margins_char[m, d]]], "[", m, ",", d, "]")
  }), use.names = FALSE)
}

#' Validate copula specification
#' @noRd
.validate_copula <- function(copula, call = caller_env()) {
  if (!is.character(copula) || length(copula) != 1L || is.na(copula)) {
    cli_abort("{.arg copula} must be a single character string.", call = call)
  }
  if (!copula %in% .valid_copulas) {
    cli_abort(
      "{.arg copula} must be one of {.val {(.valid_copulas)}}, got {.val {copula}}.",
      call = call
    )
  }

  invisible(TRUE)
}

#' Validate margin family names (length and membership only)
#' @noRd
.validate_margin_families <- function(margins, call = caller_env()) {
  if (!is.character(margins) || length(margins) < 1L || length(margins) > 2L ||
      anyNA(margins)) {
    cli_abort("{.arg margins} must be a character vector of length 1 or 2.", call = call)
  }
  invalid <- setdiff(margins, .valid_margins)
  if (length(invalid) > 0L) {
    cli_abort(
      "{.arg margins} must be one of {.val {(.valid_margins)}}, got {.val {invalid}}.",
      call = call
    )
  }
  invisible(TRUE)
}

#' Validate margin specification and skew_direction
#' @noRd
.validate_margins <- function(margins, skew_direction = NULL, call = caller_env()) {
  .validate_margin_families(margins, call = call)

  needs_skew <- intersect(margins, c("exponential", "gamma"))
  if (length(needs_skew) > 0L && is.null(skew_direction)) {
    cli_abort(
      "{.arg skew_direction} is required for {.val {needs_skew}} margins.",
      call = call
    )
  }
  if (!is.null(skew_direction)) {
    if (!is.numeric(skew_direction) || is.logical(skew_direction) ||
        length(skew_direction) != 2L || anyNA(skew_direction) ||
        !all(skew_direction %in% c(-1, 1))) {
      cli_abort(
        "{.arg skew_direction} must be a length-2 vector of +1 or -1.",
        call = call
      )
    }
  }

  invisible(TRUE)
}

#' Get Stan model suffix for a given margin type
#' @noRd
.margin_stan_suffix <- function(margins, call = caller_env()) {
  switch(margins,
    normal = "",
    exponential = "_EG",
    skew_normal = "_SNG",
    gamma = "_GG",
    cli_abort("Unknown margin type: {.val {margins}}", call = call)
  )
}

#' Get Stan file name for a given model type and margin
#' @noRd
.margin_stan_file <- function(model_type, margins, copula = "gaussian",
                              call = caller_env()) {
  .validate_copula(copula, call = call)
  .validate_margin_families(margins, call = call)

  if (identical(model_type, "dcvar_dynamic")) {
    if (!identical(copula, "gaussian")) {
      cli_abort(c(
        "Time-varying VAR components are currently implemented only for the Gaussian copula.",
        "i" = "Use {.code copula = \"gaussian\"} (the default) with {.arg tv_phi} / {.arg tv_sigma}."
      ), call = call)
    }
    return("dcvar_dynamic.stan")
  }

  if (identical(model_type, "hmm_switching")) {
    if (!identical(copula, "gaussian")) {
      cli_abort(c(
        "State-specific HMM switching is currently implemented only for the Gaussian copula.",
        "i" = "Use {.code copula = \"gaussian\"} (the default)."
      ), call = call)
    }
    return("hmm_switching.stan")
  }

  if (identical(model_type, "dcvar_tv")) {
    if (!identical(copula, "gaussian")) {
      cli_abort(c(
        "Time-varying VAR components are currently implemented only for the Gaussian copula.",
        "i" = "Use {.code copula = \"gaussian\"} (the default) with {.arg tv_phi} / {.arg tv_sigma}."
      ), call = call)
    }
    return("dcvar_tv_mixed.stan")
  }

  if (model_type %in% c("sem_tv", "multilevel_tv")) {
    if (!identical(copula, "gaussian")) {
      cli_abort(c(
        "Time-varying SEM and multilevel components are currently implemented only for the Gaussian copula.",
        "i" = "Use {.code copula = \"gaussian\"} (the default) with {.arg tv_phi} / {.arg tv_sigma}."
      ), call = call)
    }
    return(switch(model_type,
      sem_tv = "sem_tv_mixed.stan",
      multilevel_tv = "multilevel_tv_mixed.stan"
    ))
  }

  if (.is_mixed_margins(margins) ||
      .uses_sem_multilevel_mixed_engine(model_type, margins)) {
    if (identical(copula, "clayton")) {
      if (!identical(model_type, "constant")) {
        cli_abort(c(
          "Mixed margins with the Clayton copula are currently implemented only for the constant model.",
          "i" = "Use {.fun dcvar_constant} with {.code copula = \"clayton\"}."
        ), call = call)
      }
      return("constant_mixed_clayton.stan")
    }
    mixed_file <- switch(model_type,
      constant = "constant_mixed.stan",
      dcvar = "dcvar_mixed_ncp.stan",
      hmm = "hmm_mixed.stan",
      multilevel = "multilevel_mixed.stan",
      sem = "sem_mixed.stan",
      sem_naive = "sem_naive_mixed.stan",
      cli_abort(c(
        "Mixed per-variable margins are not implemented for the {.val {model_type}} model.",
        "i" = "Supported: {.val constant}, {.val dcvar}, {.val hmm}, {.val multilevel}, {.val sem}, {.val sem_naive}."
      ), call = call)
    )
    return(mixed_file)
  }
  margins <- margins[[1L]]

  if (identical(copula, "clayton")) {
    if (identical(model_type, "constant") && identical(margins, "normal")) {
      return("constant_NCl.stan")
    }
    cli_abort(c(
      "The Clayton copula is currently implemented only for the constant model with normal margins.",
      "i" = "Use {.code model_type = 'constant'}, {.code margins = 'normal'}, and {.code copula = 'clayton'}."
    ), call = call)
  }

  if (identical(model_type, "multilevel")) {
    return(if (margins == "normal") "multilevel_copula_var.stan" else "multilevel_EG.stan")
  }
  if (identical(model_type, "sem")) {
    return(if (margins == "normal") "sem_copula_var.stan" else "sem_EG.stan")
  }
  if (identical(model_type, "sem_naive")) {
    return(if (margins == "normal") "sem_naive_NG.stan" else "sem_naive_EG.stan")
  }

  base_files <- c(
    constant = "constant_copula_var",
    dcvar = "dcvar_model_ncp",
    hmm = "hmm_copula_model"
  )
  if (!model_type %in% names(base_files)) {
    cli_abort("Unknown model type: {.val {model_type}}.", call = call)
  }
  if (margins == "normal") {
    paste0(base_files[[model_type]], ".stan")
  } else {
    suffix <- .margin_stan_suffix(margins, call = call)
    ncp <- if (model_type == "dcvar") "_ncp" else ""
    paste0(model_type, suffix, ncp, ".stan")
  }
}
