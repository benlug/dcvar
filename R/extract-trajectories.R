# ============================================================================
# Trajectory Extraction Methods (rho, phi, sigma, and dependence_summary)
# ============================================================================

#' Internal helper: dynamic rho trajectory
#' @noRd
.rho_trajectory_dynamic_impl <- function(object, probs, context,
                                         var_name = "rho",
                                         output_type = "transformed parameter group") {
  rho_draws <- posterior::as_draws_matrix(.fit_draws(
    object$fit, var_name, backend = object$backend,
    required = .stan_output_group_pattern(var_name),
    required_type = "pattern",
    context = context,
    output_type = output_type
  ))
  .summarise_rho_draws(rho_draws, probs, .observed_time_values(object$stan_data, drop_first = TRUE))
}

#' Internal helper: dynamic Gaussian-copula Kendall's tau trajectory
#' @noRd
.dependence_summary_dynamic_impl <- function(object, probs, context) {
  rho_draws <- posterior::as_draws_matrix(.fit_draws(
    object$fit, "rho", backend = object$backend,
    required = .stan_output_group_pattern("rho"),
    required_type = "pattern",
    context = context,
    output_type = "transformed parameter group"
  ))
  .summarise_rho_draws(
    2 / pi * asin(rho_draws),
    probs,
    .observed_time_values(object$stan_data, drop_first = TRUE)
  )
}

#' Internal helper: constant rho trajectory (shared by constant and multilevel)
#' @noRd
.rho_trajectory_constant_impl <- function(object, probs) {
  .validate_probs(probs)

  rho_draws <- posterior::as_draws_matrix(.fit_draws(
    object$fit, "rho", backend = object$backend,
    required = "rho",
    context = ".rho_trajectory_constant_impl()",
    output_type = "transformed parameter"
  ))

  n_time_obs <- object$stan_data$n_time
  n_time_eff <- n_time_obs - 1L

  rho_mean <- mean(rho_draws[, 1])
  rho_sd <- sd(rho_draws[, 1])
  quants <- quantile(rho_draws[, 1], probs = probs)
  time_values <- .observed_time_values(object$stan_data, drop_first = TRUE)

  rho_summary <- data.frame(
    time = time_values,
    mean = rep(rho_mean, n_time_eff),
    sd = rep(rho_sd, n_time_eff)
  )

  for (i in seq_along(probs)) {
    rho_summary[[paste0("q", probs[i] * 100)]] <- rep(quants[i], n_time_eff)
  }

  rho_summary
}

#' Internal helper: constant Kendall's tau summary.
#' @noRd
.dependence_summary_constant_impl <- function(object, probs) {
  .validate_probs(probs)

  copula <- object$copula %||% "gaussian"
  if (identical(copula, "clayton")) {
    theta_draws <- posterior::as_draws_matrix(.fit_draws(
      object$fit, "theta", backend = object$backend,
      required = "theta",
      context = ".dependence_summary_constant_impl()",
      output_type = "parameter"
    ))
    dep_draws <- theta_draws[, 1] / (theta_draws[, 1] + 2)
  } else {
    rho_draws <- posterior::as_draws_matrix(.fit_draws(
      object$fit, "rho", backend = object$backend,
      required = "rho",
      context = ".dependence_summary_constant_impl()",
      output_type = "transformed parameter"
    ))
    dep_draws <- 2 / pi * asin(rho_draws[, 1])
  }

  n_time_obs <- object$stan_data$n_time
  n_time_eff <- n_time_obs - 1L
  quants <- quantile(dep_draws, probs = probs)
  time_values <- .observed_time_values(object$stan_data, drop_first = TRUE)

  dep_summary <- data.frame(
    time = time_values,
    mean = rep(mean(dep_draws), n_time_eff),
    sd = rep(sd(dep_draws), n_time_eff)
  )

  for (i in seq_along(probs)) {
    dep_summary[[paste0("q", probs[i] * 100)]] <- rep(quants[i], n_time_eff)
  }

  dep_summary
}

#' @rdname rho_trajectory
#' @export
rho_trajectory.dcvar_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .rho_trajectory_dynamic_impl(object, probs, "rho_trajectory.dcvar_fit()")
}

#' @rdname dependence_summary
#' @export
dependence_summary.dcvar_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .dependence_summary_dynamic_impl(object, probs, "dependence_summary.dcvar_fit()")
}

#' @rdname rho_trajectory
#' @export
rho_trajectory.dcvar_covariate_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .rho_trajectory_dynamic_impl(object, probs, "rho_trajectory.dcvar_covariate_fit()")
}

#' @rdname dependence_summary
#' @export
dependence_summary.dcvar_covariate_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .dependence_summary_dynamic_impl(object, probs, "dependence_summary.dcvar_covariate_fit()")
}

#' @rdname rho_trajectory
#' @export
rho_trajectory.dcvar_hmm_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .rho_trajectory_dynamic_impl(
    object, probs, "rho_trajectory.dcvar_hmm_fit()",
    var_name = "rho_hmm", output_type = "generated quantity"
  )
}

#' @rdname dependence_summary
#' @export
dependence_summary.dcvar_hmm_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  # The HMM dependence at time t is a state mixture, so Kendall's tau must be
  # averaged on the tau scale: sum_k gamma[t, k] * (2/pi) asin(rho_state[k]).
  # Applying asin to the gamma-weighted average rho (rho_hmm) understates tau
  # whenever the smoothed state probabilities are mixed.
  gamma_draws <- posterior::as_draws_matrix(.fit_draws(
    object$fit, "gamma", backend = object$backend,
    required = .stan_output_group_pattern("gamma"),
    required_type = "pattern",
    context = "dependence_summary.dcvar_hmm_fit()",
    output_type = "generated quantity"
  ))
  rho_state_draws <- posterior::as_draws_matrix(.fit_draws(
    object$fit, "rho_state", backend = object$backend,
    required = .stan_output_group_pattern("rho_state"),
    required_type = "pattern",
    context = "dependence_summary.dcvar_hmm_fit()",
    output_type = "transformed parameter group"
  ))

  n_time_eff <- object$stan_data$n_time - 1L
  K <- ncol(rho_state_draws)
  tau_state <- 2 / pi * asin(rho_state_draws)

  tau_draws <- matrix(0, nrow(gamma_draws), n_time_eff)
  for (k in seq_len(K)) {
    gamma_cols <- paste0("gamma[", seq_len(n_time_eff), ",", k, "]")
    tau_draws <- tau_draws + as.matrix(gamma_draws[, gamma_cols, drop = FALSE]) * as.numeric(tau_state[, k])
  }
  .summarise_rho_draws(tau_draws, probs, .observed_time_values(object$stan_data, drop_first = TRUE))
}

#' @rdname rho_trajectory
#' @export
rho_trajectory.dcvar_constant_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  if (identical(object$copula %||% "gaussian", "clayton")) {
    cli_abort("Clayton fits do not have a Gaussian copula rho. Use {.fun dependence_summary} for Kendall's tau.")
  }
  .rho_trajectory_constant_impl(object, probs)
}

#' @rdname dependence_summary
#' @export
dependence_summary.dcvar_constant_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .dependence_summary_constant_impl(object, probs)
}

#' @rdname rho_trajectory
#' @export
rho_trajectory.dcvar_multilevel_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .rho_trajectory_constant_impl(object, probs)
}

#' @rdname dependence_summary
#' @export
dependence_summary.dcvar_multilevel_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .dependence_summary_constant_impl(object, probs)
}

#' @rdname rho_trajectory
#' @export
rho_trajectory.dcvar_sem_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .rho_trajectory_constant_impl(object, probs)
}

#' @rdname dependence_summary
#' @export
dependence_summary.dcvar_sem_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .dependence_summary_constant_impl(object, probs)
}

#' @rdname rho_trajectory
#' @export
rho_trajectory.dcvar_sem_tv_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .rho_trajectory_dynamic_impl(object, probs, "rho_trajectory.dcvar_sem_tv_fit()")
}

#' @rdname dependence_summary
#' @export
dependence_summary.dcvar_sem_tv_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .dependence_summary_dynamic_impl(object, probs, "dependence_summary.dcvar_sem_tv_fit()")
}

#' @rdname rho_trajectory
#' @export
rho_trajectory.dcvar_multilevel_tv_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .rho_trajectory_constant_impl(object, probs)
}

#' @rdname dependence_summary
#' @export
dependence_summary.dcvar_multilevel_tv_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .dependence_summary_constant_impl(object, probs)
}

#' Internal: coefficient labels in the row-major Stan column order
#' @noRd
.phi_tv_labels <- c("phi11", "phi12", "phi21", "phi22")

#' Internal: matching baseline Phi draw column for each phi_t column
#' @noRd
.phi_tv_baseline_cols <- c("Phi[1,1]", "Phi[1,2]", "Phi[2,1]", "Phi[2,2]")

.phi_trajectory_tv_matrix <- function(object, probs, context, draw_name = "phi_t") {
  n_time_eff <- object$stan_data$n_time - 1L
  time_values <- .observed_time_values(object$stan_data, drop_first = TRUE)
  phi_draws <- posterior::as_draws_matrix(.fit_draws(
    object$fit, draw_name, backend = object$backend,
    required = .stan_output_group_pattern(draw_name),
    required_type = "pattern",
    context = context,
    output_type = "generated quantity"
  ))
  out <- lapply(1:4, function(k) {
    cols <- paste0(draw_name, "[", seq_len(n_time_eff), ",", k, "]")
    df <- .summarise_rho_draws(as.matrix(phi_draws[, cols, drop = FALSE]), probs, time_values)
    df$coefficient <- .phi_tv_labels[k]
    df
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out[, c("time", "coefficient", setdiff(names(out), c("time", "coefficient")))]
}

.phi_trajectory_tile_baseline <- function(draws, cols, labels, probs, time_values) {
  n_time_eff <- length(time_values)
  out <- lapply(seq_along(cols), function(k) {
    one <- .summarise_rho_draws(
      as.matrix(draws[, cols[k], drop = FALSE]),
      probs,
      time_values[1]
    )
    df <- one[rep(1L, n_time_eff), , drop = FALSE]
    df$time <- time_values
    rownames(df) <- NULL
    df$coefficient <- labels[k]
    df
  })
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out[, c("time", "coefficient", setdiff(names(out), c("time", "coefficient")))]
}

#' @rdname phi_trajectory
#' @export
phi_trajectory.dcvar_tv_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  if (isTRUE(object$tv_phi)) {
    return(.phi_trajectory_tv_matrix(object, probs, "phi_trajectory.dcvar_tv_fit()"))
  }
  base_draws <- posterior::as_draws_matrix(.fit_draws(
    object$fit, "Phi", backend = object$backend,
    required = .stan_output_group_pattern("Phi"),
    required_type = "pattern",
    context = "phi_trajectory.dcvar_tv_fit()",
    output_type = "parameter group"
  ))
  .phi_trajectory_tile_baseline(
    base_draws, .phi_tv_baseline_cols, .phi_tv_labels, probs,
    .observed_time_values(object$stan_data, drop_first = TRUE)
  )
}

#' @rdname phi_trajectory
#' @export
phi_trajectory.dcvar_sem_tv_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  if (isTRUE(object$tv_phi)) {
    return(.phi_trajectory_tv_matrix(object, probs, "phi_trajectory.dcvar_sem_tv_fit()"))
  }
  base_draws <- posterior::as_draws_matrix(.fit_draws(
    object$fit, "Phi", backend = object$backend,
    required = .stan_output_group_pattern("Phi"),
    required_type = "pattern",
    context = "phi_trajectory.dcvar_sem_tv_fit()",
    output_type = "parameter group"
  ))
  .phi_trajectory_tile_baseline(
    base_draws, .phi_tv_baseline_cols, .phi_tv_labels, probs,
    .observed_time_values(object$stan_data, drop_first = TRUE)
  )
}

#' @rdname phi_trajectory
#' @export
phi_trajectory.dcvar_multilevel_tv_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975),
                                                   unit = NULL, ...) {
  n_time_eff <- object$stan_data$n_time - 1L
  time_values <- .observed_time_values(object$stan_data, drop_first = TRUE)
  unit_ids <- attr(object$stan_data, "ids") %||% seq_len(object$N)

  if (is.null(unit)) {
    if (isTRUE(object$tv_phi)) {
      return(.phi_trajectory_tv_matrix(object, probs, "phi_trajectory.dcvar_multilevel_tv_fit()"))
    }
    base_draws <- posterior::as_draws_matrix(.fit_draws(
      object$fit, "phi_bar", backend = object$backend,
      required = .stan_output_group_pattern("phi_bar"),
      required_type = "pattern",
      context = "phi_trajectory.dcvar_multilevel_tv_fit()",
      output_type = "parameter group"
    ))
    return(.phi_trajectory_tile_baseline(
      base_draws, paste0("phi_bar[", 1:4, "]"), .phi_tv_labels, probs, time_values
    ))
  }

  selected_units <- if (identical(unit, "all")) unit_ids else unit
  selected_idx <- match(as.character(selected_units), as.character(unit_ids))
  if (anyNA(selected_idx)) {
    cli_abort("Unknown {.arg unit} value{?s}: {.val {selected_units[is.na(selected_idx)]}}.")
  }

  if (isTRUE(object$tv_phi)) {
    unit_draws <- posterior::as_draws_matrix(.fit_draws(
      object$fit, "phi_unit_t", backend = object$backend,
      required = .stan_output_group_pattern("phi_unit_t"),
      required_type = "pattern",
      context = "phi_trajectory.dcvar_multilevel_tv_fit()",
      output_type = "generated quantity"
    ))
    out <- lapply(seq_along(selected_idx), function(ii) {
      i <- selected_idx[ii]
      rows <- lapply(1:4, function(k) {
        cols <- paste0("phi_unit_t[", i, ",", seq_len(n_time_eff), ",", k, "]")
        df <- .summarise_rho_draws(as.matrix(unit_draws[, cols, drop = FALSE]), probs, time_values)
        df$unit <- unit_ids[i]
        df$coefficient <- .phi_tv_labels[k]
        df
      })
      do.call(rbind, rows)
    })
  } else {
    base_draws <- posterior::as_draws_matrix(.fit_draws(
      object$fit, "phi_unit", backend = object$backend,
      required = .stan_output_group_pattern("phi_unit"),
      required_type = "pattern",
      context = "phi_trajectory.dcvar_multilevel_tv_fit()",
      output_type = "transformed parameter group"
    ))
    out <- lapply(seq_along(selected_idx), function(ii) {
      i <- selected_idx[ii]
      df <- .phi_trajectory_tile_baseline(
        base_draws, paste0("phi_unit[", i, ",", 1:4, "]"),
        .phi_tv_labels, probs, time_values
      )
      df$unit <- unit_ids[i]
      df
    })
  }
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out[, c("unit", "time", "coefficient", setdiff(names(out), c("unit", "time", "coefficient")))]
}

#' Internal: baseline scale draw column for one dimension of a TV fit
#' @noRd
.sigma_tv_baseline_col <- function(family, d) {
  switch(family,
    normal = paste0("sigma_eps[", d, "]"),
    exponential = paste0("sigma_exp[", d, "]"),
    skew_normal = paste0("omega[", d, "]"),
    gamma = paste0("sigma_gam[", d, "]")
  )
}

#' Internal: baseline scale draws on the sigma_trajectory() reporting scale
#' @noRd
.sigma_tv_baseline_draws <- function(object, family, d, context) {
  if (identical(family, "skew_normal")) {
    omega_col <- paste0("omega[", d, "]")
    delta_col <- paste0("delta[", d, "]")
    base_draws <- posterior::as_draws_matrix(.fit_draws(
      object$fit, c("omega", "delta"), backend = object$backend,
      required = c(paste0("^omega\\[", d, "\\]$"), paste0("^delta\\[", d, "\\]$")),
      required_type = "pattern",
      context = context,
      output_type = "Stan output group"
    ))
    out <- matrix(
      base_draws[, omega_col] *
        .skew_normal_residual_sd_factor(base_draws[, delta_col]),
      ncol = 1L
    )
    colnames(out) <- paste0("sigma_sd[", d, "]")
    return(out)
  }

  col <- .sigma_tv_baseline_col(family, d)
  base_draws <- posterior::as_draws_matrix(.fit_draws(
    object$fit, sub("\\[.*$", "", col), backend = object$backend,
    required = paste0("^", sub("\\[.*$", "\\\\[", col)),
    required_type = "pattern",
    context = context,
    output_type = "Stan output group"
  ))
  as.matrix(base_draws[, col, drop = FALSE])
}

.sigma_trajectory_tv_generic <- function(object, probs, context) {
  D <- object$stan_data$D %||% 2L
  n_time_eff <- object$stan_data$n_time - 1L
  time_values <- .observed_time_values(object$stan_data, drop_first = TRUE)
  margins_vec <- rep(object$margins %||% "normal", length.out = D)

  if (isTRUE(object$tv_sigma)) {
    sigma_draws <- posterior::as_draws_matrix(.fit_draws(
      object$fit, "sigma_t", backend = object$backend,
      required = .stan_output_group_pattern("sigma_t"),
      required_type = "pattern",
      context = context,
      output_type = "generated quantity"
    ))
    out <- lapply(seq_len(D), function(d) {
      cols <- paste0("sigma_t[", seq_len(n_time_eff), ",", d, "]")
      df <- .summarise_rho_draws(as.matrix(sigma_draws[, cols, drop = FALSE]), probs, time_values)
      df$variable <- object$vars[d]
      df
    })
  } else {
    out <- lapply(seq_len(D), function(d) {
      one <- .summarise_rho_draws(
        .sigma_tv_baseline_draws(object, margins_vec[d], d, context),
        probs,
        time_values[1]
      )
      df <- one[rep(1L, n_time_eff), , drop = FALSE]
      df$time <- time_values
      rownames(df) <- NULL
      df$variable <- object$vars[d]
      df
    })
  }

  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out[, c("time", "variable", setdiff(names(out), c("time", "variable")))]
}

#' @rdname sigma_trajectory
#' @export
sigma_trajectory.dcvar_tv_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .sigma_trajectory_tv_generic(object, probs, "sigma_trajectory.dcvar_tv_fit()")
}

#' @rdname sigma_trajectory
#' @export
sigma_trajectory.dcvar_sem_tv_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .sigma_trajectory_tv_generic(object, probs, "sigma_trajectory.dcvar_sem_tv_fit()")
}

#' @rdname sigma_trajectory
#' @export
sigma_trajectory.dcvar_multilevel_tv_fit <- function(object, probs = c(0.025, 0.1, 0.5, 0.9, 0.975), ...) {
  .sigma_trajectory_tv_generic(object, probs, "sigma_trajectory.dcvar_multilevel_tv_fit()")
}
