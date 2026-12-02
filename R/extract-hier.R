# ============================================================================
# Hierarchical and Latent Extraction Methods (Multilevel and SEM)
# ============================================================================

#' @rdname random_effects
#' @export
random_effects.dcvar_multilevel_fit <- function(object, ...) {
  N <- object$N
  unit_ids <- attr(object$stan_data, "ids") %||% seq_len(N)
  req_vars <- paste0(
    "phi_unit[",
    rep(seq_len(N), each = 4L),
    ",",
    rep(seq_len(4L), times = N),
    "]"
  )
  summ <- .fit_summary(
    object$fit, variables = "phi_unit", backend = object$backend,
    required = req_vars,
    required_type = "exact",
    context = "random_effects.dcvar_multilevel_fit()",
    output_type = "parameter",
    mean, sd,
    ~posterior::quantile2(.x, probs = c(0.025, 0.975))
  )

  rows <- match(req_vars, summ$variable)
  if (anyNA(rows)) {
    missing_var <- req_vars[which(is.na(rows))[1L]]
    cli_abort(c(
      "{.fun random_effects} requires unit-specific VAR coefficients that are not present in the fitted model.",
      "i" = "Missing parameter: {.val {missing_var}}.",
      "i" = "Custom Stan files must preserve the expected parameter names."
    ))
  }

  param_names <- c("phi11", "phi12", "phi21", "phi22")
  data.frame(
    unit = rep(unit_ids, each = 4L),
    parameter = rep(param_names, times = N),
    mean = summ$mean[rows],
    sd = summ$sd[rows],
    q2.5 = summ$q2.5[rows],
    q97.5 = summ$q97.5[rows],
    row.names = NULL
  )
}

#' @rdname latent_states
#' @export
latent_states.dcvar_sem_fit <- function(object, probs = c(0.025, 0.5, 0.975), ...) {
  if (identical(object$method %||% "indicator", "naive")) {
    cli_abort("{.fun latent_states} is not defined for naive SEM fits because no latent measurement model is estimated.")
  }
  .validate_probs(probs)

  state_draws <- posterior::as_draws_matrix(.fit_draws(
    object$fit, "state", backend = object$backend,
    required = .stan_output_group_pattern("state"),
    required_type = "pattern",
    context = "latent_states.dcvar_sem_fit()",
    output_type = "transformed parameter group"
  ))
  n_time_obs <- object$stan_data$n_time
  vars <- object$vars
  time_values <- .observed_time_values(object$stan_data)

  results <- lapply(1:2, function(d) {
    cols <- paste0("state[", seq_len(n_time_obs), ",", d, "]")
    df <- .summarise_rho_draws(as.matrix(state_draws[, cols, drop = FALSE]), probs, time_values)
    df$variable <- vars[d]
    df[, c("time", "variable", setdiff(names(df), c("time", "variable"))), drop = FALSE]
  })

  do.call(rbind, results)
}

#' @rdname var_params
#' @details
#' For multilevel models, returns population-level parameters `phi_bar`
#' (mean VAR coefficients), `tau_phi` (between-unit SDs), `sigma`
#' (innovation SDs), and `rho` (copula correlation). These correspond to
#' `Phi`, `sigma_eps`, and `rho` in single-level models.
#' @export
var_params.dcvar_multilevel_fit <- function(object, ...) {
  margins <- object$margins %||% "normal"
  mixed <- .uses_sem_multilevel_mixed_engine("multilevel", margins)
  engine_margins <- .sem_multilevel_engine_margins("multilevel", margins, 2L)
  specs <- if (mixed) .mixed_margin_report_vars(engine_margins) else NULL
  scale_pattern <- if (mixed) {
    paste0("^", names(specs), "\\[")
  } else if (identical(margins, "exponential")) {
    "^sigma_exp\\["
  } else {
    "^sigma\\["
  }
  scale_roots <- if (mixed) names(specs) else if (identical(margins, "exponential")) "sigma_exp" else "sigma"

  summ <- .summarise_var_param_fit(
    object,
    variables = c("phi_bar", "tau_phi", scale_roots, "rho"),
    required_patterns = c("^phi_bar\\[", "^tau_phi\\[", scale_pattern, "^rho$"),
    context = "var_params.dcvar_multilevel_fit()"
  )

  scale_param <- if (mixed) {
    lapply(specs, \(vars) .extract_param_exact(summ, vars))
  } else if (identical(margins, "exponential")) {
    list(sigma_exp = .extract_param_pattern(summ, "^sigma_exp\\["))
  } else {
    list(sigma = .extract_param_pattern(summ, "^sigma\\["))
  }

  c(list(
    phi_bar = .extract_param_pattern(summ, "^phi_bar\\["),
    tau_phi = .extract_param_pattern(summ, "^tau_phi\\[")
  ), scale_param, list(
    rho = .extract_param_pattern(summ, "^rho$")
  ))
}

#' @rdname var_params
#' @export
var_params.dcvar_sem_fit <- function(object, ...) {
  margins <- object$margins %||% "normal"
  mixed <- .uses_sem_multilevel_mixed_engine("sem", margins)
  engine_margins <- .sem_multilevel_engine_margins("sem", margins, 2L)
  specs <- if (mixed) .mixed_margin_report_vars(engine_margins) else NULL
  required_patterns <- c("^mu\\[", "^Phi\\[", "^rho$")
  target_vars <- c("mu", "Phi", "rho")
  if (mixed) {
    required_patterns <- c(required_patterns, paste0("^", names(specs), "\\["))
    target_vars <- c(target_vars, names(specs))
  } else if (identical(margins, "normal")) {
    required_patterns <- c(required_patterns, "^sigma\\[")
    target_vars <- c(target_vars, "sigma")
  } else if (identical(margins, "exponential")) {
    required_patterns <- c(required_patterns, "^sigma_exp\\[")
    target_vars <- c(target_vars, "sigma_exp")
  } else {
    cli_abort("Unsupported SEM margin type in {.fun var_params}: {.val {margins}}.")
  }

  summ <- .summarise_var_param_fit(
    object, target_vars, required_patterns, "var_params.dcvar_sem_fit()"
  )

  result <- list(
    mu = .extract_param_pattern(summ, "^mu\\["),
    Phi = .extract_param_pattern(summ, "^Phi\\["),
    rho = .extract_param_pattern(summ, "^rho$")
  )
  scale_param <- if (mixed) {
    lapply(specs, \(vars) .extract_param_exact(summ, vars))
  } else if (identical(margins, "normal")) {
    list(sigma = .extract_param_pattern(summ, "^sigma\\["))
  } else {
    list(sigma_exp = .extract_param_pattern(summ, "^sigma_exp\\["))
  }

  c(result[1:2], scale_param, result[3])
}

#' @rdname var_params
#' @export
var_params.dcvar_sem_tv_fit <- function(object, ...) {
  specs <- .mixed_margin_report_vars(rep(object$margins %||% "normal", length.out = 2L))
  margin_groups <- names(specs)
  required_patterns <- c("^mu\\[", "^Phi\\[", "^rho\\[", "^sigma_omega$",
                         paste0("^", margin_groups, "\\["))
  target_vars <- c("mu", "Phi", "rho", "sigma_omega", margin_groups)
  if (isTRUE(object$tv_phi)) {
    required_patterns <- c(required_patterns, "^tau_phi\\[")
    target_vars <- c(target_vars, "tau_phi")
  }
  if (isTRUE(object$tv_sigma)) {
    required_patterns <- c(required_patterns, "^tau_sigma\\[")
    target_vars <- c(target_vars, "tau_sigma")
  }

  summ <- .summarise_var_param_fit(
    object, target_vars, required_patterns, "var_params.dcvar_sem_tv_fit()"
  )

  result <- list(
    mu = .extract_param_pattern(summ, "^mu\\["),
    Phi = .extract_param_pattern(summ, "^Phi\\[")
  )
  for (group in margin_groups) {
    result[[group]] <- .extract_param_exact(summ, specs[[group]])
  }
  result$sigma_omega <- .extract_param_pattern(summ, "^sigma_omega$")
  if (isTRUE(object$tv_phi)) {
    tau_phi <- .extract_param_pattern(summ, "^tau_phi\\[")
    tau_phi$variable <- paste0("tau_phi[", .tv_active_phi_coefs(object), "]")
    result$tau_phi <- tau_phi
  }
  if (isTRUE(object$tv_sigma)) result$tau_sigma <- .extract_param_pattern(summ, "^tau_sigma\\[")
  result$rho <- .extract_param_pattern(summ, "^rho\\[")
  result
}

#' @rdname var_params
#' @export
var_params.dcvar_multilevel_tv_fit <- function(object, ...) {
  specs <- .mixed_margin_report_vars(rep(object$margins %||% "normal", length.out = 2L))
  margin_groups <- names(specs)
  required_patterns <- c("^phi_bar\\[", "^tau_phi\\[", "^rho$",
                         paste0("^", margin_groups, "\\["))
  target_vars <- c("phi_bar", "tau_phi", "rho", margin_groups)
  if (isTRUE(object$tv_phi)) {
    required_patterns <- c(required_patterns, "^tau_phi_tv\\[")
    target_vars <- c(target_vars, "tau_phi_tv")
  }
  if (isTRUE(object$tv_sigma)) {
    required_patterns <- c(required_patterns, "^tau_sigma\\[")
    target_vars <- c(target_vars, "tau_sigma")
  }

  summ <- .summarise_var_param_fit(
    object, target_vars, required_patterns, "var_params.dcvar_multilevel_tv_fit()"
  )

  result <- list(
    phi_bar = .extract_param_pattern(summ, "^phi_bar\\["),
    tau_phi = .extract_param_pattern(summ, "^tau_phi\\[")
  )
  for (group in margin_groups) {
    result[[group]] <- .extract_param_exact(summ, specs[[group]])
  }
  result$rho <- .extract_param_pattern(summ, "^rho$")
  if (isTRUE(object$tv_phi)) {
    tau_phi_tv <- .extract_param_pattern(summ, "^tau_phi_tv\\[")
    tau_phi_tv$variable <- paste0("tau_phi_tv[", .tv_active_phi_coefs(object), "]")
    result$tau_phi_tv <- tau_phi_tv
  }
  if (isTRUE(object$tv_sigma)) result$tau_sigma <- .extract_param_pattern(summ, "^tau_sigma\\[")
  result
}
