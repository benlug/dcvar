# ============================================================================
# Default MCMC Initialization Generators
#
# Moderate starting values chosen for standardized / centered data across all
# bundled Stan engines. Only active conditional parameters are materialized so
# zero-extent containers are never serialized to CmdStan.
# ============================================================================

#' Active mixed-margin parameter initializers for generic 1D margin engines
#' @noRd
.init_mixed_margin_union <- function(D, margins = NULL) {
  if (is.null(margins)) {
    return(list(
      sigma_eps = runif(D, 0.8, 1.2),
      eta = rnorm(D, 0, 0.3),
      omega = runif(D, 0.5, 1.5),
      delta = runif(D, -0.3, 0.3),
      shape_gam = runif(D, 0.5, 2.0)
    ))
  }

  m <- rep(margins, length.out = D)
  out <- list()
  if (any(m == "normal")) {
    out$sigma_eps <- runif(D, 0.8, 1.2)
  }
  if (any(m %in% c("exponential", "gamma"))) {
    out$eta <- rnorm(D, 0, 0.3)
  }
  if (any(m == "skew_normal")) {
    out$omega <- runif(D, 0.5, 1.5)
    out$delta <- runif(D, -0.3, 0.3)
  }
  if (any(m == "gamma")) {
    out$shape_gam <- runif(D, 0.5, 2.0)
  }
  out
}


#' Shared ordered state-correlation and sticky transition-matrix initializer
#' @noRd
.init_hmm_core <- function(K) {
  z_rho_init <- sort(seq(0.2, 0.8, length.out = K) + rnorm(K, 0, 0.1))

  A_init <- matrix(0.05 / (K - 1), K, K)
  diag(A_init) <- 0.95
  A_init <- A_init + matrix(runif(K * K, -0.01, 0.01), K, K)
  A_init <- pmax(A_init, 0.01)
  A_init <- A_init / rowSums(A_init)

  list(
    z_rho = z_rho_init,
    pi0 = rep(1 / K, K),
    A = A_init
  )
}


#' Generate default VAR initialization values
#'
#' @param D Number of variables.
#' @param margins Margin type.
#' @return A named list with `mu`, `Phi`, and margin-specific scale params.
#' @noRd
.init_var_params <- function(D, margins = "normal") {
  base <- list(
    mu = rnorm(D, 0, 0.1),
    Phi = diag(0.25, D) + matrix(rnorm(D^2, 0, 0.05), D, D)
  )

  if (.is_mixed_margins(margins)) {
    return(c(base, .init_mixed_margin_union(D, margins)))
  }

  switch(margins[[1L]],
    normal = c(base, list(sigma_eps = runif(D, 0.8, 1.2))),
    exponential = c(base, list(eta = rnorm(D, 0, 0.3))),
    skew_normal = c(base, list(
      omega = runif(D, 0.5, 1.5),
      delta = runif(D, -0.3, 0.3)
    )),
    gamma = c(base, list(
      eta = rnorm(D, 0, 0.3),
      shape_gam = runif(1, 0.5, 2.0)
    )),
    c(base, list(sigma_eps = runif(D, 0.8, 1.2)))
  )
}


#' Generate default DC-VAR initialization values
#' @noRd
.init_dcvar_params <- function(D, T_obs, margins = "normal") {
  c(
    .init_var_params(D, margins),
    list(
      sigma_omega = runif(1, 0.05, 0.15),
      z_rho_init = rnorm(1, 0, 0.1),
      omega_raw = rnorm(T_obs - 1, 0, 0.1)
    )
  )
}


#' Generate default initialization values for the unified dynamic engine
#' @noRd
.init_dcvar_dynamic_params <- function(D, T_obs, margins = "normal",
                                       tv_phi = FALSE, tv_sigma = FALSE,
                                       P = 0L, zero_init_eta = FALSE) {
  n_eff <- T_obs - 1L
  phi_mask <- .resolve_phi_tv_mask(tv_phi)
  n_phi_tv <- sum(phi_mask)
  n_omega <- n_eff - as.integer(isTRUE(zero_init_eta))

  base <- c(
    list(
      mu = rnorm(D, 0, 0.1),
      Phi = diag(0.25, D) + matrix(rnorm(D^2, 0, 0.05), D, D)
    ),
    .init_mixed_margin_union(D, margins),
    list(
      sigma_omega = runif(1, 0.05, 0.15),
      z_rho_init = rnorm(1, 0, 0.1),
      omega_raw = array(rnorm(n_omega, 0, 0.1), dim = n_omega)
    )
  )

  extra <- list()
  if (P > 0L) {
    extra$beta <- array(rnorm(P, 0, 0.05), dim = P)
  }
  if (n_phi_tv > 0L) {
    extra$tau_phi <- runif(n_phi_tv, 0.02, 0.08)
    extra$phi_raw <- matrix(rnorm(n_eff * n_phi_tv, 0, 0.1), n_eff, n_phi_tv)
  }
  if (isTRUE(tv_sigma)) {
    extra$tau_sigma <- runif(D, 0.02, 0.08)
    extra$sigma_raw <- matrix(rnorm(n_eff * D, 0, 0.1), n_eff, D)
  }

  c(base, extra)
}


#' Generate default covariate DC-VAR initialization values
#' @noRd
.init_dcvar_covariate_params <- function(D, T_obs, P, drift = TRUE,
                                         zero_init_eta = TRUE) {
  base <- c(
    .init_var_params(D, "normal"),
    list(
      beta_0 = rnorm(1, 0, 0.1),
      beta = array(rnorm(P, 0, 0.05), dim = P)
    )
  )

  if (!isTRUE(drift)) {
    return(base)
  }

  n_omega <- (T_obs - 1L) - as.integer(isTRUE(zero_init_eta))
  c(
    base,
    list(
      sigma_omega = runif(1, 0.05, 0.15),
      omega_raw = array(rnorm(n_omega, 0, 0.1), dim = n_omega)
    )
  )
}


#' Generate default HMM initialization values
#' @noRd
.init_hmm_params <- function(D, K, margins = "normal") {
  hmm_core <- .init_hmm_core(K)
  c(.init_var_params(D, margins), hmm_core)
}


#' Generate default initialization values for the Markov-switching HMM engine
#' @noRd
.init_hmm_switching_params <- function(D, K, switch_spec) {
  Mu_K <- if (isTRUE(switch_spec$mu == 1L)) K else 1L
  Mrg_K <- if (isTRUE(switch_spec$margins == 1L)) K else 1L
  any_phi <- sum(switch_spec$phi_mask) > 0L
  hmm_core <- .init_hmm_core(K)

  init <- list(
    mu = array(rnorm(Mu_K * D, 0, 0.1), dim = c(Mu_K, D)),
    Phi_base = diag(0.25, D) + matrix(rnorm(D^2, 0, 0.05), D, D),
    z_rho = hmm_core$z_rho,
    pi0 = hmm_core$pi0,
    A = hmm_core$A,
    sigma_eps = array(runif(Mrg_K * D, 0.8, 1.2), dim = c(Mrg_K, D)),
    eta = array(rnorm(Mrg_K * D, 0, 0.3), dim = c(Mrg_K, D)),
    omega = array(runif(Mrg_K * D, 0.5, 1.5), dim = c(Mrg_K, D)),
    delta = array(runif(Mrg_K * D, -0.3, 0.3), dim = c(Mrg_K, D)),
    shape_gam = array(runif(Mrg_K * D, 0.5, 2.0), dim = c(Mrg_K, D))
  )
  if (any_phi) {
    init$Phi_dev <- array(rnorm(K * D * D, 0, 0.05), dim = c(K, D, D))
  }
  init
}


#' Generate default constant copula initialization values
#' @noRd
.init_constant_params <- function(D, margins = "normal", copula = "gaussian") {
  dep_init <- if (identical(copula, "clayton")) {
    list(theta = runif(1, 0.2, 2.5))
  } else {
    list(z_rho = rnorm(1, 0, 0.3))
  }

  c(.init_var_params(D, margins), dep_init)
}


#' Generate default multilevel initialization values
#' @noRd
.init_multilevel_params <- function(D, N, margins = "normal") {
  base <- list(
    phi_bar = rnorm(4, 0, 0.1),
    tau_phi = runif(4, 0.05, 0.15),
    z_phi = matrix(rnorm(N * 4, 0, 0.5), N, 4),
    rho = runif(1, -0.3, 0.3)
  )
  if (.uses_sem_multilevel_mixed_engine("multilevel", margins)) {
    return(c(base, .init_mixed_margin_union(D, margins)))
  }
  if (identical(margins[[1L]], "exponential")) {
    c(base, list(eta = rep(log(0.2), D)))
  } else {
    c(base, list(sigma = runif(D, 0.8, 1.2)))
  }
}


#' Generate default TV multilevel initialization values
#' @noRd
.init_multilevel_tv_params <- function(D, N, T_obs, margins = "normal",
                                       tv_phi = FALSE, tv_sigma = FALSE) {
  n_eff <- T_obs - 1L
  phi_mask <- .resolve_phi_tv_mask(tv_phi)
  n_phi_tv <- sum(phi_mask)

  init <- c(
    list(
      phi_bar = rnorm(4, 0, 0.1),
      tau_phi = runif(4, 0.05, 0.15),
      z_phi = matrix(rnorm(N * 4, 0, 0.5), N, 4),
      rho = runif(1, -0.3, 0.3)
    ),
    .init_mixed_margin_union(D, margins)
  )
  if (n_phi_tv > 0L) {
    init$tau_phi_tv <- runif(n_phi_tv, 0.02, 0.08)
    init$phi_raw <- matrix(rnorm(n_eff * n_phi_tv, 0, 0.1), n_eff, n_phi_tv)
  }
  if (isTRUE(tv_sigma)) {
    init$tau_sigma <- runif(D, 0.02, 0.08)
    init$sigma_raw <- matrix(rnorm(n_eff * D, 0, 0.1), n_eff, D)
  }
  init
}


#' Generate default SEM initialization values
#' @noRd
.init_sem_params <- function(T_obs, margins = "normal") {
  init <- list(
    mu = rnorm(2, 0, 0.1),
    phi11 = runif(1, 0.1, 0.5),
    phi12 = runif(1, -0.2, 0.2),
    phi21 = runif(1, -0.2, 0.2),
    phi22 = runif(1, 0.1, 0.5),
    rho_raw = rnorm(1, 0, 0.3),
    zeta = matrix(rnorm(T_obs * 2, 0, 0.5), T_obs, 2)
  )

  if (.uses_sem_multilevel_mixed_engine("sem", margins)) {
    init <- c(init, .init_mixed_margin_union(2L, margins))
  } else if (identical(margins[[1L]], "exponential")) {
    init$eta <- rnorm(2, 0, 0.2)
  } else {
    init$sigma <- runif(2, 0.5, 1.5)
  }

  init
}


#' Generate default TV SEM initialization values
#' @noRd
.init_sem_tv_params <- function(T_obs, margins = "normal",
                                tv_phi = FALSE, tv_sigma = FALSE) {
  n_eff <- T_obs - 1L
  phi_mask <- .resolve_phi_tv_mask(tv_phi)
  n_phi_tv <- sum(phi_mask)

  init <- c(
    list(
      mu = rnorm(2, 0, 0.1),
      Phi = diag(c(runif(1, 0.1, 0.5), runif(1, 0.1, 0.5))) +
        matrix(c(0, runif(1, -0.2, 0.2), runif(1, -0.2, 0.2), 0), 2, 2),
      z_rho_init = rnorm(1, 0, 0.3),
      sigma_omega = runif(1, 0.05, 0.15),
      omega_raw = array(rnorm(n_eff, 0, 0.1), dim = n_eff),
      zeta = matrix(rnorm(T_obs * 2, 0, 0.5), T_obs, 2)
    ),
    .init_mixed_margin_union(2L, margins)
  )
  if (n_phi_tv > 0L) {
    init$tau_phi <- runif(n_phi_tv, 0.02, 0.08)
    init$phi_raw <- matrix(rnorm(n_eff * n_phi_tv, 0, 0.1), n_eff, n_phi_tv)
  }
  if (isTRUE(tv_sigma)) {
    init$tau_sigma <- runif(2, 0.02, 0.08)
    init$sigma_raw <- matrix(rnorm(n_eff * 2, 0, 0.1), n_eff, 2)
  }
  init
}


#' Generate default naive SEM initialization values
#' @noRd
.init_sem_naive_params <- function(y, margins = "normal") {
  y <- as.matrix(y)
  ylag <- rbind(c(0, 0), y[-nrow(y), , drop = FALSE])
  X <- cbind(1, ylag)

  ols_coef <- function(col_idx) {
    tryCatch(stats::lm.fit(X, y[, col_idx])$coefficients, error = \(e) NULL)
  }
  b1 <- ols_coef(1L)
  b2 <- ols_coef(2L)

  coef_or <- function(coefs, idx, fallback) {
    if (is.null(coefs) || length(coefs) < idx || !is.finite(coefs[[idx]])) {
      fallback
    } else {
      coefs[[idx]]
    }
  }
  clip_phi <- function(x) max(min(x, 0.9), -0.9)

  init <- list(
    mu = c(0, 0),
    phi11 = clip_phi(coef_or(b1, 2L, 0.55)),
    phi12 = clip_phi(coef_or(b1, 3L, 0.10)),
    phi21 = clip_phi(coef_or(b2, 2L, 0.10)),
    phi22 = clip_phi(coef_or(b2, 3L, 0.25)),
    rho_raw = rnorm(1, 0, 0.5)
  )

  if (.uses_sem_multilevel_mixed_engine("sem_naive", margins)) {
    init <- c(init, .init_mixed_margin_union(2L, margins))
  } else if (identical(margins[[1L]], "exponential")) {
    init$eta <- rep(log(0.2), 2)
  } else {
    init$sigma <- runif(2, 0.8, 1.2)
  }

  init
}


#' Set stable starts for the causal SEM measurement and structural models
#' @noRd
.causal_sem_init <- function(stan_data, model) {
  function() {
    out <- list(
      lambda_free = rep(1, 2),
      item_sd_treated = rep(1, 3),
      latent_raw = stats::rnorm(stan_data$N, 0, 0.1),
      sigma_y = rep(1, 2)
    )
    for (j in seq_len(3L)) {
      out[[paste0("threshold_", j)]] <-
        stats::qnorm(seq_len(stan_data$K[j] - 1L) / stan_data$K[j])
    }
    if (model %in% c("latent_covariate", "latent_outcome")) {
      out$sigma_v <- rep(1, 2)
      out$beta <- rep(0, 2)
      if (model == "latent_covariate") {
        out$alpha <- rep(0, 2)
        out$mu_v_treated <- 0
      } else {
        out$alpha_treated <- 0
        out$mu_v <- rep(0, 2)
      }
    } else {
      out$sigma_q <- matrix(1, 2, 2)
      out$L_q <- array(0, c(2, 2, 2))
      for (g in seq_len(2L)) out$L_q[g, , ] <- diag(2)
      out$B <- out$D <- matrix(0, 2, 2)
      out$alpha_y <- out$d <- rep(0, 2)
      out$sigma_m <- rep(1, 2)
      if (model == "latent_mediator") {
        out$mu_q <- matrix(0, 2, 2)
        out$alpha_m_treated <- 0
      } else {
        out$mu_q1_treated <- 0
        out$mu_q2 <- rep(0, 2)
        out$alpha_m <- rep(0, 2)
      }
    }
    out
  }
}
