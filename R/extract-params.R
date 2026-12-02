# ============================================================================
# Parameter and State Extraction Methods (VAR, Covariates, and HMM)
# ============================================================================

#' @rdname var_params
#' @export
var_params.dcvar_model_fit <- function(object, ...) {
  margins <- object$margins %||% "normal"
  copula <- object$copula %||% "gaussian"
  mixed <- .is_mixed_margins(margins)
  required_patterns <- c("^mu\\[", "^Phi\\[")
  target_vars <- c("mu", "Phi")

  if (mixed) {
    specs <- .mixed_margin_report_vars(margins)
    margin_groups <- names(specs)
    required_patterns <- c(required_patterns, paste0("^", margin_groups, "\\["))
    target_vars <- c(target_vars, margin_groups)
  } else {
    switch(margins[[1L]],
      normal = {
        required_patterns <- c(required_patterns, "^sigma_eps\\[")
        target_vars <- c(target_vars, "sigma_eps")
      },
      exponential = {
        required_patterns <- c(required_patterns, "^sigma_exp\\[")
        target_vars <- c(target_vars, "sigma_exp")
      },
      skew_normal = {
        required_patterns <- c(required_patterns, "^omega\\[", "^delta\\[")
        target_vars <- c(target_vars, "omega", "delta")
      },
      gamma = {
        required_patterns <- c(required_patterns, "^sigma_gam\\[", "^shape_gam$")
        target_vars <- c(target_vars, "sigma_gam", "shape_gam")
      },
      {
        required_patterns <- c(required_patterns, "^sigma_eps\\[")
        target_vars <- c(target_vars, "sigma_eps")
      }
    )
  }
  has_sigma_omega <- identical(object$model, "dcvar") ||
    identical(object$model, "dcvar_covariate")
  if (has_sigma_omega) {
    required_patterns <- c(required_patterns, "^sigma_omega$")
    target_vars <- c(target_vars, "sigma_omega")
  }
  if (identical(copula, "clayton")) {
    required_patterns <- c(required_patterns, "^theta$")
    target_vars <- c(target_vars, "theta")
  }

  summ <- .summarise_var_param_fit(
    object, target_vars, required_patterns, "var_params.dcvar_model_fit()"
  )

  result <- list(
    mu = .extract_param_pattern(summ, "^mu\\["),
    Phi = .extract_param_pattern(summ, "^Phi\\[")
  )

  if (mixed) {
    for (nm in names(specs)) {
      result[[nm]] <- .extract_param_exact(summ, specs[[nm]])
    }
  } else {
    switch(margins[[1L]],
      normal = {
        result$sigma_eps <- .extract_param_pattern(summ, "^sigma_eps\\[")
      },
      exponential = {
        result$sigma_exp <- .extract_param_pattern(summ, "^sigma_exp\\[")
      },
      skew_normal = {
        result$omega <- .extract_param_pattern(summ, "^omega\\[")
        result$delta <- .extract_param_pattern(summ, "^delta\\[")
      },
      gamma = {
        result$sigma_gam <- .extract_param_pattern(summ, "^sigma_gam\\[")
        result$shape_gam <- .extract_param_pattern(summ, "^shape_gam$")
      },
      {
        result$sigma_eps <- .extract_param_pattern(summ, "^sigma_eps\\[")
      }
    )
  }

  if (has_sigma_omega) {
    result$sigma_omega <- .extract_param_pattern(summ, "^sigma_omega$")
  }
  if (identical(copula, "clayton")) {
    result$theta <- .extract_param_pattern(summ, "^theta$")
  }

  result
}

#' @rdname var_params
#' @export
var_params.dcvar_tv_fit <- function(object, ...) {
  D <- object$stan_data$D
  margins_vec <- rep(object$margins %||% "normal", length.out = D)
  specs <- .mixed_margin_report_vars(margins_vec)
  margin_groups <- names(specs)

  required_patterns <- c("^mu\\[", "^Phi\\[", "^sigma_omega$",
                         paste0("^", margin_groups, "\\["))
  target_vars <- c("mu", "Phi", "sigma_omega", margin_groups)
  if (isTRUE(object$tv_phi)) {
    required_patterns <- c(required_patterns, "^tau_phi\\[")
    target_vars <- c(target_vars, "tau_phi")
  }
  if (isTRUE(object$tv_sigma)) {
    required_patterns <- c(required_patterns, "^tau_sigma\\[")
    target_vars <- c(target_vars, "tau_sigma")
  }

  summ <- .summarise_var_param_fit(
    object, target_vars, required_patterns, "var_params.dcvar_tv_fit()"
  )

  result <- list(
    mu = .extract_param_pattern(summ, "^mu\\["),
    Phi = .extract_param_pattern(summ, "^Phi\\[")
  )
  for (group in margin_groups) {
    result[[group]] <- .extract_param_exact(summ, specs[[group]])
  }
  if (isTRUE(object$tv_phi)) {
    tau_phi <- .extract_param_pattern(summ, "^tau_phi\\[")
    tau_phi$variable <- paste0("tau_phi[", .tv_active_phi_coefs(object), "]")
    result$tau_phi <- tau_phi
  }
  if (isTRUE(object$tv_sigma)) {
    result$tau_sigma <- .extract_param_pattern(summ, "^tau_sigma\\[")
  }
  result$sigma_omega <- .extract_param_pattern(summ, "^sigma_omega$")
  result
}

#' @rdname var_params
#' @details
#' For a Markov-switching HMM fit (`dcvar_hmm()` with `switch` beyond `"rho"` or
#' per-state `margins`), the VAR parameters are state-indexed: `mu[k, d]`, the Phi
#' baseline `Phi_base[i, j]` plus per-state deviations `Phi_dev[k, i, j]` on the
#' switching coefficients, and per-state margin scales. A non-switching HMM fit
#' delegates to the shared method. See [hmm_state_params()] for a per-state
#' assembled view.
#' @export
var_params.dcvar_hmm_fit <- function(object, ...) {
  if (!isTRUE(object$switching)) {
    return(NextMethod())
  }

  sw <- object$switch
  K <- object$K
  Mrg_K <- if (isTRUE(sw$margins == 1L)) K else 1L
  report <- .hmm_switching_report_vars(object$margins_matrix, Mrg_K)

  required_patterns <- c("^mu\\[", "^Phi_base\\[", "^rho_state\\[",
                         paste0("^", names(report), "\\["))
  target_vars <- c("mu", "Phi_base", "rho_state", names(report))
  if (any(sw$phi_mask > 0L)) {
    required_patterns <- c(required_patterns, "^Phi_dev\\[")
    target_vars <- c(target_vars, "Phi_dev")
  }

  summ <- .summarise_var_param_fit(
    object, target_vars, required_patterns, "var_params.dcvar_hmm_fit()"
  )

  result <- list(
    mu = .extract_param_pattern(summ, "^mu\\["),
    Phi = .extract_param_pattern(summ, "^Phi_base\\[")
  )
  if (any(sw$phi_mask > 0L)) {
    result$Phi_dev <- .extract_param_pattern(summ, "^Phi_dev\\[")
  }
  for (nm in names(report)) {
    result[[nm]] <- .extract_param_exact(summ, report[[nm]])
  }
  result$rho_state <- .extract_param_pattern(summ, "^rho_state\\[")
  result
}

#' @rdname covariate_effects
#' @export
covariate_effects.dcvar_covariate_fit <- function(object, probs = c(0.025, 0.5, 0.975), ...) {
  .validate_probs(probs)

  summ <- .fit_summary(
    object$fit,
    variables = c("beta_0", "beta"),
    backend = object$backend,
    required = c("^beta_0$", "^beta\\["),
    required_type = "pattern",
    context = "covariate_effects.dcvar_covariate_fit()",
    output_type = "parameter group",
    mean,
    sd,
    ~posterior::quantile2(.x, probs = probs)
  )

  rows <- c(
    grep("^beta_0$", summ$variable),
    grep("^beta\\[", summ$variable)
  )
  out <- data.frame(summ[rows, , drop = FALSE], row.names = NULL)
  out$term <- out$variable
  beta_rows <- grep("^beta\\[", out$variable)
  if (length(beta_rows) > 0L) {
    out$term[beta_rows] <- object$covariates
  }
  out$term[out$variable == "beta_0"] <- "(Intercept)"

  out[, c("term", setdiff(names(out), "term")), drop = FALSE]
}

#' Internal: Viterbi decoding for fixed log-scale HMM quantities
#' @noRd
.viterbi_path <- function(obs_ll, log_A, log_pi0) {
  n_time <- nrow(obs_ll)
  K <- ncol(obs_ll)

  log_delta <- matrix(-Inf, n_time, K)
  back_ptr <- matrix(NA_integer_, n_time, K)
  log_delta[1, ] <- log_pi0 + obs_ll[1, ]
  if (n_time >= 2) {
    for (t in 2:n_time) {
      for (k in seq_len(K)) {
        cand <- log_delta[t - 1, ] + log_A[, k]
        j <- which.max(cand)
        back_ptr[t, k] <- j
        log_delta[t, k] <- cand[j] + obs_ll[t, k]
      }
    }
  }

  path <- integer(n_time)
  path[n_time] <- which.max(log_delta[n_time, ])
  if (n_time >= 2) {
    for (t in seq(n_time - 1L, 1L)) {
      path[t] <- back_ptr[t + 1L, path[t + 1L]]
    }
  }
  path
}

#' @rdname hmm_states
#' @export
hmm_states.dcvar_hmm_fit <- function(object, ...) {
  K <- object$K
  n_time_eff <- object$stan_data$n_time - 1L
  hmm_vars <- c("gamma", "rho_state", "A", "obs_ll", "pi0", "rho_hmm")

  all_draws <- posterior::as_draws_matrix(.fit_draws(
    object$fit,
    variables = hmm_vars,
    backend = object$backend,
    required = vapply(hmm_vars, .stan_output_group_pattern, character(1)),
    required_type = "pattern",
    context = "hmm_states.dcvar_hmm_fit()",
    output_type = "Stan output group"
  ))
  draw_cols <- colnames(all_draws)

  expected_gamma_cols <- paste0("gamma[", rep(seq_len(n_time_eff), K), ",", rep(seq_len(K), each = n_time_eff), "]")
  missing_gamma <- setdiff(expected_gamma_cols, draw_cols)
  if (length(missing_gamma) > 0L) {
    cli_abort("Expected gamma columns missing from draws: {.val {head(missing_gamma, 5)}}")
  }

  gamma_mean <- matrix(
    colMeans(all_draws[, expected_gamma_cols, drop = FALSE]),
    nrow = n_time_eff, ncol = K
  )

  rho_state_cols <- paste0("rho_state[", seq_len(K), "]")
  rho_state_draws <- all_draws[, rho_state_cols, drop = FALSE]
  rho_state_mean <- colMeans(rho_state_draws)
  rho_state_lower <- apply(rho_state_draws, 2, quantile, 0.025)
  rho_state_upper <- apply(rho_state_draws, 2, quantile, 0.975)

  expected_A_cols <- paste0("A[", rep(seq_len(K), K), ",", rep(seq_len(K), each = K), "]")
  missing_A <- setdiff(expected_A_cols, draw_cols)
  if (length(missing_A) > 0L) {
    cli_abort("Expected transition matrix columns missing from draws: {.val {head(missing_A, 5)}}")
  }
  A_mean <- matrix(
    colMeans(all_draws[, expected_A_cols, drop = FALSE]),
    nrow = K, ncol = K
  )

  obs_ll_cols <- paste0("obs_ll[", rep(seq_len(n_time_eff), K), ",", rep(seq_len(K), each = n_time_eff), "]")
  obs_ll_mean <- matrix(
    colMeans(all_draws[, obs_ll_cols, drop = FALSE]),
    nrow = n_time_eff, ncol = K
  )
  pi0_mean <- colMeans(all_draws[, paste0("pi0[", seq_len(K), "]"), drop = FALSE])
  viterbi_map <- .viterbi_path(obs_ll_mean, log(A_mean), log(pi0_mean))

  rho_hmm_cols <- paste0("rho_hmm[", seq_len(n_time_eff), "]")
  rho_hmm_mean <- colMeans(all_draws[, rho_hmm_cols, drop = FALSE])

  list(
    gamma = gamma_mean,
    viterbi = viterbi_map,
    rho_state = list(
      mean = rho_state_mean,
      lower = rho_state_lower,
      upper = rho_state_upper
    ),
    A = A_mean,
    rho_hmm = rho_hmm_mean
  )
}

#' @rdname hmm_state_params
#' @export
hmm_state_params.dcvar_hmm_fit <- function(object, ...) {
  if (!isTRUE(object$switching)) {
    cli_abort(c(
      "{.fun hmm_state_params} is for state-specific HMM fits.",
      "i" = "This fit only switches the copula correlation; use {.fun hmm_states} and {.fun coef}."
    ))
  }
  K <- object$K
  D <- object$stan_data$D
  sw <- object$switch
  margins_char <- object$margins_matrix
  summ <- .fit_means(object$fit, backend = object$backend)
  pm <- function(name) {
    row <- match(name, summ$variable)
    if (is.na(row)) NA_real_ else summ$mean[row]
  }

  # Per-state intercepts (tiled when mu is global).
  mu <- matrix(NA_real_, nrow = K, ncol = D)
  for (k in seq_len(K)) {
    mk <- if (isTRUE(sw$mu == 1L)) k else 1L
    for (d in seq_len(D)) mu[k, d] <- pm(sprintf("mu[%d,%d]", mk, d))
  }

  # Effective per-state Phi = baseline + masked per-state deviation.
  phi_base <- matrix(NA_real_, nrow = D, ncol = D)
  for (i in seq_len(D)) for (j in seq_len(D)) phi_base[i, j] <- pm(sprintf("Phi_base[%d,%d]", i, j))
  ij <- list(c(1L, 1L), c(1L, 2L), c(2L, 1L), c(2L, 2L))
  active <- which(sw$phi_mask > 0L)
  Phi <- lapply(seq_len(K), function(k) {
    P <- phi_base
    for (a in active) {
      i <- ij[[a]][1]
      j <- ij[[a]][2]
      P[i, j] <- P[i, j] + pm(sprintf("Phi_dev[%d,%d,%d]", k, i, j))
    }
    P
  })

  rho_state <- vapply(seq_len(K), function(k) pm(sprintf("rho_state[%d]", k)), numeric(1))

  # Per-state margin scale/shape posterior means. Shared margin configs are
  # tiled across states so the returned shape is flag-agnostic.
  Mrg_K <- if (isTRUE(sw$margins == 1L)) K else 1L
  scale_rows <- list()
  row_idx <- 1L
  for (k in seq_len(K)) {
    mk <- if (Mrg_K == K) k else 1L
    for (d in seq_len(D)) {
      fam <- margins_char[k, d]
      vars <- switch(fam,
        normal = c(sigma_eps = sprintf("sigma_eps[%d,%d]", mk, d)),
        exponential = c(sigma_exp = sprintf("sigma_exp[%d,%d]", mk, d)),
        skew_normal = c(
          omega = sprintf("omega[%d,%d]", mk, d),
          delta = sprintf("delta[%d,%d]", mk, d)
        ),
        gamma = c(
          sigma_gam = sprintf("sigma_gam[%d,%d]", mk, d),
          shape_gam = sprintf("shape_gam[%d,%d]", mk, d)
        )
      )
      for (param in names(vars)) {
        scale_rows[[row_idx]] <- data.frame(
          state = k,
          variable = object$vars[d],
          dimension = d,
          family = fam,
          parameter = param,
          stan_variable = unname(vars[[param]]),
          mean = pm(unname(vars[[param]])),
          stringsAsFactors = FALSE
        )
        row_idx <- row_idx + 1L
      }
    }
  }
  scales <- do.call(rbind, scale_rows)
  rownames(scales) <- NULL

  list(
    families = margins_char,
    rho_state = rho_state,
    mu = mu,
    Phi = Phi,
    scales = scales
  )
}
