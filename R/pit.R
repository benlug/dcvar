# ============================================================================
# PIT (Probability Integral Transform) Diagnostics
# ============================================================================

utils::globalVariables("density")

#' Extract PIT values from a fitted model
#'
#' Computes approximate Probability Integral Transform values using posterior
#' mean residuals and posterior mean margin parameters. Large departures from
#' uniformity can indicate model misfit, but these are not exact posterior
#' predictive PIT values.
#'
#' @param object A fitted model object.
#' @param ... Additional arguments (unused).
#'
#' @return A data frame with columns `time`, `variable`, `pit`.
#'
#' @details
#' PIT values are computed from posterior mean residuals and posterior mean
#' margin parameters. Treat them as a fast plug-in diagnostic rather than an
#' exact posterior predictive transform that integrates over full posterior
#' uncertainty. PIT diagnostics are implemented for single-level fit classes
#' (`dcvar_fit`, `dcvar_tv_fit`, `dcvar_constant_fit`, `dcvar_covariate_fit`,
#' and non-switching `dcvar_hmm_fit`).
#' @export
pit_values <- function(object, ...) {
  UseMethod("pit_values")
}

#' @rdname pit_values
#' @export
pit_values.default <- function(object, ...) {
  cli_abort("{.fun pit_values} is not defined for objects of class {.cls {class(object)[[1]]}}.")
}

#' @rdname pit_values
#' @export
pit_values.dcvar_hmm_fit <- function(object, ...) {
  if (isTRUE(object$switching)) {
    cli_abort(c(
      "{.fun pit_values} is not yet available for state-specific HMM fits (residuals are per-state).",
      "i" = "Use {.fun hmm_states} / {.fun hmm_state_params} for state-specific summaries."
    ))
  }
  NextMethod()
}

#' Internal: extract posterior-mean residual matrix `eps[t, d]`
#' @noRd
.pit_eps_means <- function(object, context) {
  eps_draws <- posterior::as_draws_matrix(.fit_draws(
    object$fit, "eps", backend = object$backend,
    required = .stan_output_group_pattern("eps"),
    required_type = "pattern",
    context = context,
    output_type = "transformed parameter group"
  ))
  n_time_eff <- object$stan_data$n_time - 1L
  D <- object$stan_data$D
  eps_mean <- matrix(NA_real_, n_time_eff, D)
  for (d in seq_len(D)) {
    cols <- paste0("eps[", seq_len(n_time_eff), ",", d, "]")
    eps_mean[, d] <- colMeans(eps_draws[, cols, drop = FALSE])
  }
  eps_mean
}

#' Internal: plug-in marginal CDF evaluation for a single residual series
#' @noRd
.pit_transform_dim <- function(eps_d, family, scale_d, skew_dir_d = 1,
                               delta_d = NULL, shape_d = NULL,
                               scale_is_residual_sd = FALSE) {
  switch(family,
    normal = stats::pnorm(eps_d / scale_d),
    exponential = {
      u <- stats::pexp(scale_d + skew_dir_d * eps_d, rate = 1.0 / scale_d)
      if (skew_dir_d < 0) 1.0 - u else u
    },
    skew_normal = {
      alpha_d <- delta_d / sqrt(1 - delta_d^2)
      omega_d <- if (isTRUE(scale_is_residual_sd)) {
        scale_d / .skew_normal_residual_sd_factor(delta_d)
      } else {
        scale_d
      }
      xi_d <- -omega_d * delta_d * sqrt(2 / pi)
      sn::psn(eps_d, xi = xi_d, omega = omega_d, alpha = alpha_d)
    },
    gamma = {
      sqrt_shape <- sqrt(shape_d)
      mean_x <- sqrt_shape * scale_d
      u <- stats::pgamma(mean_x + skew_dir_d * eps_d, shape = shape_d, rate = sqrt_shape / scale_d)
      if (skew_dir_d < 0) 1.0 - u else u
    },
    cli_abort("Unknown margin type: {.val {family}}")
  )
}

#' @rdname pit_values
#' @export
pit_values.dcvar_model_fit <- function(object, ...) {
  margins <- object$margins %||% "normal"
  eps_mean <- .pit_eps_means(object, "pit_values.dcvar_model_fit()")
  n_time_eff <- nrow(eps_mean)
  D <- ncol(eps_mean)

  pit_mat <- .pit_compute(object, eps_mean, margins)

  time_values <- .observed_time_values(object$stan_data, drop_first = TRUE)
  data.frame(
    time = rep(time_values, D),
    variable = rep(object$vars, each = n_time_eff),
    pit = as.vector(pit_mat)
  )
}


#' Internal: posterior means for a margin parameter group, validated
#' @noRd
.pit_margin_means <- function(summ, pattern, expected, label) {
  rows <- grep(pattern, summ$variable)
  if (length(rows) != expected) {
    cli_abort(c(
      "PIT values require the Stan output {.val {label}}, which is missing from the fit.",
      "i" = "Custom Stan files must preserve the expected parameter names."
    ))
  }
  summ$mean[rows]
}


#' Internal: compute PIT values for given residuals and margin type
#' @noRd
.pit_compute <- function(object, eps_mean, margins) {
  T_eff <- nrow(eps_mean)
  D <- ncol(eps_mean)

  if (.is_mixed_margins(margins)) {
    return(.pit_mixed(object, eps_mean, margins))
  }

  fam <- margins[[1L]]
  if (!fam %in% c("normal", "exponential", "skew_normal", "gamma")) {
    cli_abort("Unknown margin type: {.val {fam}}")
  }
  if (identical(fam, "skew_normal") && !requireNamespace("sn", quietly = TRUE)) {
    cli_abort("Package {.pkg sn} is required for skew-normal PIT values.")
  }

  summ <- .fit_means(object$fit, backend = object$backend)
  skew_dir <- object$skew_direction %||% rep(1, D)
  pit_mat <- matrix(NA_real_, T_eff, D)

  switch(fam,
    normal = {
      sigma_mean <- .pit_margin_means(summ, "^sigma_eps\\[", D, "sigma_eps")
      for (d in seq_len(D)) {
        pit_mat[, d] <- .pit_transform_dim(eps_mean[, d], "normal", sigma_mean[d])
      }
    },
    exponential = {
      sigma_exp_mean <- .pit_margin_means(summ, "^sigma_exp\\[", D, "sigma_exp")
      for (d in seq_len(D)) {
        pit_mat[, d] <- .pit_transform_dim(
          eps_mean[, d], "exponential", sigma_exp_mean[d], skew_dir_d = skew_dir[d]
        )
      }
    },
    skew_normal = {
      omega_mean <- .pit_margin_means(summ, "^omega\\[", D, "omega")
      delta_mean <- .pit_margin_means(summ, "^delta\\[", D, "delta")
      for (d in seq_len(D)) {
        pit_mat[, d] <- .pit_transform_dim(
          eps_mean[, d], "skew_normal", omega_mean[d], delta_d = delta_mean[d]
        )
      }
    },
    gamma = {
      sigma_gam_mean <- .pit_margin_means(summ, "^sigma_gam\\[", D, "sigma_gam")
      shape_gam_mean <- .pit_margin_means(summ, "^shape_gam$", 1L, "shape_gam")
      for (d in seq_len(D)) {
        pit_mat[, d] <- .pit_transform_dim(
          eps_mean[, d], "gamma", sigma_gam_mean[d],
          skew_dir_d = skew_dir[d], shape_d = shape_gam_mean
        )
      }
    }
  )

  pit_mat
}


#' Internal: PIT for mixed (per-variable) margins
#' @noRd
.pit_mixed <- function(object, eps_mean, margins) {
  T_eff <- nrow(eps_mean)
  D <- ncol(eps_mean)
  if (any(margins == "skew_normal") && !requireNamespace("sn", quietly = TRUE)) {
    cli_abort("Package {.pkg sn} is required for skew-normal PIT values.")
  }

  summ <- .fit_means(object$fit, backend = object$backend)
  skew_dir <- object$skew_direction %||% rep(1, D)
  gm <- function(name) {
    row <- match(name, summ$variable)
    if (is.na(row)) {
      cli_abort("PIT for mixed margins requires Stan output {.val {name}}.")
    }
    summ$mean[row]
  }

  pit_mat <- matrix(NA_real_, T_eff, D)
  for (d in seq_len(D)) {
    fam <- margins[[d]]
    pit_mat[, d] <- switch(fam,
      normal = .pit_transform_dim(eps_mean[, d], "normal", gm(paste0("sigma_eps[", d, "]"))),
      exponential = .pit_transform_dim(
        eps_mean[, d], "exponential", gm(paste0("sigma_exp[", d, "]")), skew_dir_d = skew_dir[d]
      ),
      skew_normal = .pit_transform_dim(
        eps_mean[, d], "skew_normal", gm(paste0("omega[", d, "]")), delta_d = gm(paste0("delta[", d, "]"))
      ),
      gamma = .pit_transform_dim(
        eps_mean[, d], "gamma", gm(paste0("sigma_gam[", d, "]")),
        skew_dir_d = skew_dir[d], shape_d = gm(paste0("shape_gam[", d, "]"))
      )
    )
  }
  pit_mat
}


#' KS test for PIT uniformity
#'
#' Runs a Kolmogorov-Smirnov test per variable to assess whether PIT values
#' are approximately uniform. This is a heuristic check on the plug-in PIT
#' values returned by [pit_values()], not an exact posterior predictive test.
#'
#' @param object A fitted model object.
#' @param ... Additional arguments (unused).
#'
#' @return A data frame with columns `variable`, `ks_statistic`, `p_value`, `n`.
#'
#' @details
#' This applies a Kolmogorov-Smirnov test to the approximate PIT values
#' returned by [pit_values()]. The result is a heuristic check and does not
#' account for serial dependence or full posterior uncertainty. PIT tests are
#' currently implemented for single-level fits only.
#' @export
pit_test <- function(object, ...) {
  UseMethod("pit_test")
}

#' @rdname pit_test
#' @export
pit_test.default <- function(object, ...) {
  cli_abort("{.fun pit_test} is not defined for objects of class {.cls {class(object)[[1]]}}.")
}

#' @rdname pit_test
#' @export
pit_test.dcvar_model_fit <- function(object, ...) {
  pit_df <- pit_values(object)

  results <- lapply(unique(pit_df$variable), function(v) {
    pit_v <- pit_df$pit[pit_df$variable == v]
    ks <- stats::ks.test(pit_v, "punif")
    data.frame(
      variable = v,
      ks_statistic = unname(ks$statistic),
      p_value = ks$p.value,
      n = length(pit_v)
    )
  })

  do.call(rbind, results)
}


#' @rdname pit_values
#' @export
pit_values.dcvar_multilevel_fit <- function(object, ...) {
  cli_abort("PIT values are not yet supported for multilevel models.")
}

#' @rdname pit_values
#' @export
pit_values.dcvar_sem_fit <- function(object, ...) {
  cli_abort("PIT values are not yet supported for SEM models.")
}

#' @rdname pit_test
#' @export
pit_test.dcvar_multilevel_fit <- function(object, ...) {
  cli_abort("PIT tests are not yet supported for multilevel models.")
}

#' @rdname pit_test
#' @export
pit_test.dcvar_sem_fit <- function(object, ...) {
  cli_abort("PIT tests are not yet supported for SEM models.")
}


#' Plot PIT histograms
#'
#' Creates faceted histograms of the approximate PIT values returned by
#' [pit_values()]. Under good model fit, these histograms should be roughly
#' uniform, but they remain plug-in diagnostics rather than exact posterior
#' predictive checks.
#'
#' @param object A fitted model object.
#' @param bins Number of histogram bins (default: 20).
#' @param ... Additional arguments (unused).
#'
#' @return A ggplot object.
#'
#' @details PIT histograms visualize the approximate plug-in PIT values
#'   returned by [pit_values()] for single-level fit classes.
#' @export
plot_pit <- function(object, bins = 20, ...) {
  .validate_integer_scalar(bins, "bins", min_val = 1L)
  pit_df <- pit_values(object)

  ggplot2::ggplot(pit_df, ggplot2::aes(x = .data$pit)) +
    ggplot2::geom_histogram(
      binwidth = 1 / bins,
      boundary = 0,
      ggplot2::aes(y = ggplot2::after_stat(density)),
      fill = "steelblue", alpha = 0.7, color = "white"
    ) +
    ggplot2::geom_hline(yintercept = 1, linetype = "dashed", color = "red", linewidth = 0.8) +
    ggplot2::facet_wrap(~ variable) +
    ggplot2::labs(
      x = "PIT Value",
      y = "Density",
      title = "Approximate PIT Diagnostics",
      subtitle = "Red dashed line: uniform plug-in reference"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      strip.text = ggplot2::element_text(face = "bold")
    )
}


#' @rdname pit_values
#' @export
pit_values.dcvar_tv_fit <- function(object, ...) {
  D <- object$stan_data$D
  margins_vec <- rep(object$margins %||% "normal", length.out = D)
  skew_dir <- object$skew_direction %||% rep(1, D)

  if (any(margins_vec == "skew_normal") && !requireNamespace("sn", quietly = TRUE)) {
    cli_abort("Package {.pkg sn} is required for skew-normal PIT values.")
  }

  eps_mean <- .pit_eps_means(object, "pit_values.dcvar_tv_fit()")
  n_time_eff <- nrow(eps_mean)

  summ <- .fit_means(object$fit, backend = object$backend)
  gm <- function(name) {
    row <- match(name, summ$variable)
    if (is.na(row)) {
      cli_abort("PIT for time-varying fits requires Stan output {.val {name}}.")
    }
    summ$mean[row]
  }

  scale_mean <- matrix(NA_real_, n_time_eff, D)
  for (d in seq_len(D)) {
    if (isTRUE(object$tv_sigma)) {
      rows <- match(paste0("sigma_t[", seq_len(n_time_eff), ",", d, "]"), summ$variable)
      if (anyNA(rows)) {
        cli_abort("PIT for time-varying fits requires Stan output {.val sigma_t}.")
      }
      scale_mean[, d] <- summ$mean[rows]
    } else {
      scale_mean[, d] <- switch(margins_vec[d],
        normal = gm(paste0("sigma_eps[", d, "]")),
        exponential = gm(paste0("sigma_exp[", d, "]")),
        skew_normal = gm(paste0("omega[", d, "]")),
        gamma = gm(paste0("sigma_gam[", d, "]"))
      )
    }
  }

  pit_mat <- matrix(NA_real_, n_time_eff, D)
  for (d in seq_len(D)) {
    fam <- margins_vec[d]
    pit_mat[, d] <- .pit_transform_dim(
      eps_d = eps_mean[, d],
      family = fam,
      scale_d = scale_mean[, d],
      skew_dir_d = skew_dir[d],
      delta_d = if (identical(fam, "skew_normal")) gm(paste0("delta[", d, "]")) else NULL,
      shape_d = if (identical(fam, "gamma")) gm(paste0("shape_gam[", d, "]")) else NULL,
      scale_is_residual_sd = isTRUE(object$tv_sigma) && identical(fam, "skew_normal")
    )
  }

  time_values <- .observed_time_values(object$stan_data, drop_first = TRUE)
  data.frame(
    time = rep(time_values, D),
    variable = rep(object$vars, each = n_time_eff),
    pit = as.vector(pit_mat)
  )
}
