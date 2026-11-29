# ============================================================================
# Internal Utility, Validation, Extraction & Print Helpers
# ============================================================================

# -- Shared Input Validators --------------------------------------------------

#' Validate a credible/prediction interval level
#' @noRd
.validate_interval_level <- function(level, arg_name = "ci_level",
                                     call = caller_env()) {
  if (!is.numeric(level) || is.logical(level) || length(level) != 1L ||
      !is.finite(level) || level <= 0 || level >= 1) {
    cli_abort(
      "{.arg {arg_name}} must be a single numeric value strictly between 0 and 1.",
      call = call
    )
  }

  invisible(level)
}

#' Validate quantile probability arguments
#' @noRd
.validate_probs <- function(probs, arg_name = "probs", call = caller_env()) {
  if (!is.numeric(probs) || is.logical(probs) || length(probs) == 0L ||
      any(!is.finite(probs)) || any(probs < 0 | probs > 1)) {
    cli_abort("{.arg {arg_name}} must be finite numeric values in [0, 1].", call = call)
  }

  invisible(probs)
}

#' Validate a positive finite numeric scalar
#' @noRd
.validate_positive_scalar <- function(x, arg_name, call = caller_env()) {
  if (!is.numeric(x) || is.logical(x) || length(x) != 1L || !is.finite(x) || x <= 0) {
    cli_abort("{.arg {arg_name}} must be a single positive finite number.", call = call)
  }

  invisible(x)
}

#' Validate a single non-missing logical flag
#' @noRd
.validate_scalar_logical <- function(x, arg_name, call = caller_env()) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    cli_abort(
      "{.arg {arg_name}} must be a single logical value (TRUE or FALSE).",
      call = call
    )
  }

  invisible(x)
}

#' Validate an integer-valued numeric scalar within bounds
#' @noRd
.validate_integer_scalar <- function(x, arg_name, min_val = 1L,
                                     max_val = .Machine$integer.max,
                                     label = NULL, call = caller_env()) {
  if (!is.numeric(x) || is.logical(x) || !is.null(dim(x)) || length(x) != 1L ||
      !is.finite(x) || x < min_val || x > max_val || x != floor(x)) {
    if (!is.null(label)) {
      cli_abort(label, call = call)
    }
    if (min_val == 1L) {
      cli_abort("{.arg {arg_name}} must be a positive integer, got {.val {x}}.", call = call)
    }
    if (min_val == 0L) {
      cli_abort("{.arg {arg_name}} must be a non-negative integer, got {.val {x}}.", call = call)
    }
    cli_abort("{.arg {arg_name}} must be an integer >= {min_val}, got {.val {x}}.", call = call)
  }

  invisible(as.integer(x))
}

#' Validate an optional RNG seed
#' @noRd
.validate_seed <- function(seed, arg_name = "seed", call = caller_env()) {
  if (is.null(seed)) {
    return(invisible(NULL))
  }
  if (!is.numeric(seed) || is.logical(seed) || !is.null(dim(seed)) ||
      length(seed) != 1L || !is.finite(seed) ||
      seed < 0 || seed > .Machine$integer.max || seed != floor(seed)) {
    cli_abort("{.arg {arg_name}} must be NULL or a non-negative integer.", call = call)
  }

  invisible(as.integer(seed))
}

#' Validate a finite numeric vector of expected length
#' @noRd
.validate_numeric_vector <- function(x, arg_name, len = NULL, call = caller_env()) {
  if (!is.numeric(x) || is.logical(x) || length(x) == 0L || any(!is.finite(x))) {
    if (!is.null(len)) {
      cli_abort("{.arg {arg_name}} must be a finite numeric vector of length {len}.", call = call)
    }
    cli_abort("{.arg {arg_name}} must be a non-empty finite numeric vector.", call = call)
  }
  if (!is.null(len) && length(x) != len) {
    cli_abort("{.arg {arg_name}} must be a finite numeric vector of length {len}.", call = call)
  }

  invisible(x)
}

#' Validate soft-barrier sharpness when exponential/gamma scale paths vary
#' @noRd
.validate_tv_sigma_barrier <- function(sigma_mat, margins_vec, tv_sigma_k,
                                       dim_label = "dimension",
                                       call = caller_env()) {
  if (!is.null(tv_sigma_k)) {
    return(invisible(TRUE))
  }
  for (d in seq_along(margins_vec)) {
    if (margins_vec[d] %in% c("exponential", "gamma") &&
        max(sigma_mat[, d]) != min(sigma_mat[, d])) {
      cli_abort(c(
        "{.arg sigma_trajectory} is not constant on {dim_label} {d} ({.val {margins_vec[d]}} margin).",
        "i" = "Set {.arg tv_sigma_k} to simulate from the soft-barrier model, or keep the scale constant."
      ), call = call)
    }
  }

  invisible(FALSE)
}


# -- TV & Switching Selector Resolution ---------------------------------------

#' Row-major VAR(1) coefficient labels (phi11, phi12, phi21, phi22)
#' @noRd
.phi_coef_names <- c("phi11", "phi12", "phi21", "phi22")

#' Resolve a `tv_phi` specification to a length-4 coefficient mask
#' @noRd
.resolve_phi_tv_mask <- function(tv_phi, call = caller_env()) {
  mask <- stats::setNames(integer(4), .phi_coef_names)

  if (is.numeric(tv_phi) && !is.logical(tv_phi) &&
      length(tv_phi) == 4L && all(tv_phi %in% c(0, 1))) {
    mask[] <- as.integer(tv_phi)
    return(mask)
  }

  if (is.logical(tv_phi)) {
    if (length(tv_phi) != 1L || is.na(tv_phi)) {
      cli_abort(
        "{.arg tv_phi} must be a single non-missing logical, or a character selector.",
        call = call
      )
    }
    mask[] <- as.integer(tv_phi)
    return(mask)
  }

  if (is.character(tv_phi)) {
    if (length(tv_phi) == 0L) {
      cli_abort(
        "{.arg tv_phi} must not be an empty character vector; use {.code FALSE} for no time variation.",
        call = call
      )
    }
    selected <- unlist(lapply(tv_phi, function(token) {
      switch(token,
        ar = c("phi11", "phi22"),
        cross = ,
        crosslag = ,
        cl = c("phi12", "phi21"),
        token
      )
    }), use.names = FALSE)
    invalid <- setdiff(selected, .phi_coef_names)
    if (length(invalid) > 0L) {
      cli_abort(c(
        "Invalid {.arg tv_phi} selector{?s}: {.val {invalid}}.",
        "i" = "Use {.val TRUE}/{.val FALSE}, {.val ar}, {.val cross}, or names from {.val {(.phi_coef_names)}}."
      ), call = call)
    }
    mask[.phi_coef_names %in% selected] <- 1L
    return(mask)
  }

  cli_abort(
    "{.arg tv_phi} must be a logical scalar or a character selector ({.val ar}, {.val cross}, or coefficient names).",
    call = call
  )
}

#' Resolve a `switch` specification for the Markov-switching HMM
#' @noRd
.resolve_switch_spec <- function(switch, call = caller_env()) {
  if (isTRUE(switch)) {
    return(list(mu = 1L, phi_mask = .resolve_phi_tv_mask(TRUE, call = call), rho = 1L, margins = 1L))
  }
  if (isFALSE(switch) ||
      (is.character(switch) && (length(switch) == 0L || identical(switch, "none")))) {
    cli_abort(c(
      "{.arg switch} must select at least one switching component.",
      "i" = "A Markov-switching model with no state-specific parameter is not identified; use {.fun dcvar_constant} or {.fun dcvar_hmm} with {.code switch = \"rho\"}."
    ), call = call)
  }
  if (!is.character(switch)) {
    cli_abort(
      "{.arg switch} must be {.val TRUE} or a character selector (e.g. {.val rho}, {.val mu}, {.val phi}).",
      call = call
    )
  }

  valid <- c("rho", "mu", "sigma", "margins", "phi",
             "ar", "cross", "crosslag", "cl", .phi_coef_names)
  invalid <- setdiff(switch, valid)
  if (length(invalid) > 0L) {
    cli_abort(c(
      "Invalid {.arg switch} selector{?s}: {.val {invalid}}.",
      "i" = "Use {.val rho}, {.val mu}, {.val phi} (or {.val ar}/{.val cross}/coefficient names), {.val sigma}, or {.val TRUE}."
    ), call = call)
  }

  mu <- as.integer("mu" %in% switch)
  margins <- as.integer(any(c("sigma", "margins") %in% switch))
  phi_tokens <- intersect(switch, c("phi", "ar", "cross", "crosslag", "cl", .phi_coef_names))
  phi_mask <- if (length(phi_tokens) == 0L) {
    stats::setNames(integer(4), .phi_coef_names)
  } else if ("phi" %in% phi_tokens) {
    .resolve_phi_tv_mask(TRUE, call = call)
  } else {
    .resolve_phi_tv_mask(phi_tokens, call = call)
  }

  if (!("rho" %in% switch)) {
    cli_abort(c(
      "{.arg switch} must include {.val rho}: the copula correlation is the label-switching anchor.",
      "i" = "State-specific {.val mu}/{.val phi}/{.val sigma} without an ordered {.code rho} are not identified."
    ), call = call)
  }

  list(mu = mu, phi_mask = phi_mask, rho = 1L, margins = margins)
}


# -- Stan Variable Matching & Coefficient Extraction --------------------------

#' Build a regex that matches a Stan output group by base name
#' @noRd
.stan_output_group_pattern <- function(name) {
  base_name <- sub("\\[.*$", "", name)
  escaped <- gsub("([][{}()+*^$.|?\\\\])", "\\\\\\1", base_name)
  paste0("^", escaped, "(\\[|$)")
}

#' Internal: extract required coefficient summaries
#' @noRd
.extract_required_coef <- function(summ, pattern, label = NULL, context = NULL,
                                   call = caller_env()) {
  rows <- grep(pattern, summ$variable)
  if (length(rows) == 0L) {
    if (is.null(label)) label <- pattern
    if (is.null(context)) context <- "Coefficient extraction"
    cli_abort(c(
      "{context} requires Stan output that is not present in the fitted model.",
      "i" = "Missing coefficient group: {.val {label}}.",
      "i" = "Custom Stan files must preserve the expected parameter names."
    ), call = call)
  }

  setNames(summ$mean[rows], summ$variable[rows])
}

#' Extract posterior means from a fit summary by regex pattern
#' @noRd
.extract_coef <- function(summ, pattern) {
  rows <- grep(pattern, summ$variable)
  if (length(rows) == 0L) return(NULL)
  setNames(summ$mean[rows], summ$variable[rows])
}

#' Extract margin-specific coefficients from a summary
#' @noRd
.extract_margin_coefs <- function(summ, margins) {
  if (length(margins) > 1L) {
    specs <- .mixed_margin_report_vars(margins)
    out <- lapply(specs, function(vars) {
      rows <- match(vars, summ$variable)
      rows <- rows[!is.na(rows)]
      if (length(rows) == 0L) return(NULL)
      setNames(summ$mean[rows], summ$variable[rows])
    })
    return(Filter(Negate(is.null), out))
  }
  switch(margins[[1L]],
    normal = list(sigma_eps = .extract_coef(summ, "^sigma_eps\\[")),
    exponential = list(sigma_exp = .extract_coef(summ, "^sigma_exp\\[")),
    skew_normal = list(
      omega = .extract_coef(summ, "^omega\\["),
      delta = .extract_coef(summ, "^delta\\[")
    ),
    gamma = list(
      sigma_gam = .extract_coef(summ, "^sigma_gam\\["),
      shape_gam = .extract_coef(summ, "^shape_gam(\\[1\\])?$")
    ),
    list(sigma_eps = .extract_coef(summ, "^sigma_eps\\["))
  )
}


# -- Shared Summary & Print Helpers -------------------------------------------

#' Summarise a dynamic rho trajectory data frame into summary stats
#' @noRd
.rho_trajectory_stats <- function(rho_df) {
  data.frame(
    statistic = c("start", "end", "delta", "min", "max", "mean"),
    value = c(
      rho_df$mean[1L],
      rho_df$mean[nrow(rho_df)],
      rho_df$mean[nrow(rho_df)] - rho_df$mean[1L],
      min(rho_df$mean),
      max(rho_df$mean),
      mean(rho_df$mean)
    )
  )
}

#' Print margin-specific scale parameters from var_params
#' @noRd
.print_margin_params <- function(var_params) {
  cols <- c("variable", "mean", "q2.5", "q97.5")
  for (nm in c("sigma_eps", "sigma_exp", "omega", "delta", "sigma_gam", "shape_gam")) {
    if (!is.null(var_params[[nm]])) {
      cat(sprintf("\n  %s:\n", nm))
      print(var_params[[nm]][, cols], row.names = FALSE)
    }
  }
  invisible(NULL)
}

#' Print shared diagnostics block for summary objects
#' @noRd
.print_diagnostics_summary <- function(diagnostics) {
  cat("\nDiagnostics:\n")
  cat(sprintf("  Divergences: %d\n", diagnostics$n_divergent))
  cat(sprintf("  Max Rhat: %.3f\n", diagnostics$max_rhat))
  cat(sprintf("  Min ESS bulk: %.0f\n", diagnostics$min_ess_bulk))
  invisible(NULL)
}

#' Print shared header for all fit objects
#' @noRd
.print_fit_header <- function(x, model_label) {
  cat(model_label, "\n")
  cat(strrep("-", 40), "\n")
  cat(sprintf("Variables: %s\n", paste(x$vars, collapse = ", ")))
}

#' Print shared MCMC info and diagnostics footer
#' @noRd
.print_fit_footer <- function(x) {
  diag <- dcvar_diagnostics(x)
  meta <- x$meta
  if (is.null(meta$chains) && !is.null(x$sampling)) {
    meta <- x$sampling
  }
  cat(sprintf("Chains: %d | Warmup: %d | Sampling: %d\n",
              meta$chains, meta$iter_warmup, meta$iter_sampling))
  cat(sprintf("Divergences: %d | Max Rhat: %.3f\n",
              diag$n_divergent, diag$max_rhat))
}
