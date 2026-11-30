test_that("rho_trajectory() returns correct structure for dcvar", {
  skip_if_no_rstan()

  fit <- get_dcvar_fit()
  rho_df <- rho_trajectory(fit)

  expect_s3_class(rho_df, "data.frame")
  expect_true(all(c("time", "mean", "sd") %in% names(rho_df)))
  expect_true("q2.5" %in% names(rho_df))
  expect_true("q97.5" %in% names(rho_df))
  expect_true(all(rho_df$mean >= -1 & rho_df$mean <= 1))
  expect_equal(rho_df$time, attr(fit$stan_data, "time_values")[-1])
})

test_that(".validate_probs rejects invalid probability vectors", {
  expect_invisible(.validate_probs(c(0, 0.5, 1)))

  expect_error(.validate_probs(numeric()), "finite numeric values")
  expect_error(.validate_probs(NA_real_), "finite numeric values")
  expect_error(.validate_probs(NaN), "finite numeric values")
  expect_error(.validate_probs(Inf), "finite numeric values")
  expect_error(.validate_probs(c(-0.1, 0.5)), "finite numeric values")
  expect_error(.validate_probs(c(0.5, 1.1)), "finite numeric values")
})

test_that("rho_trajectory() returns correct structure for hmm", {
  skip_if_no_rstan()

  fit <- get_hmm_fit()
  rho_df <- rho_trajectory(fit)

  expect_s3_class(rho_df, "data.frame")
  expect_true(all(c("time", "mean", "sd") %in% names(rho_df)))
  expect_equal(rho_df$time, attr(fit$stan_data, "time_values")[-1])
})

test_that("rho_trajectory() returns full trajectory for constant", {
  skip_if_no_rstan()

  fit <- get_constant_fit()
  rho_df <- rho_trajectory(fit)

  expect_s3_class(rho_df, "data.frame")
  # Constant model now expands rho to all T-1 time points
  expect_equal(nrow(rho_df), fit$stan_data$n_time - 1)
  expect_true(all(c("time", "mean", "sd") %in% names(rho_df)))
  # All means should be identical (constant)
  expect_equal(length(unique(rho_df$mean)), 1)
  expect_true(all(rho_df$mean >= -1 & rho_df$mean <= 1))
  expect_equal(rho_df$time, attr(fit$stan_data, "time_values")[-1])
})

test_that("var_params() returns correct structure", {
  skip_if_no_rstan()

  fit <- get_dcvar_fit()
  vp <- var_params(fit)

  expect_type(vp, "list")
  expect_true(all(c("mu", "Phi", "sigma_eps") %in% names(vp)))
  expect_true("sigma_omega" %in% names(vp))
  expect_true(all(c("variable", "mean", "sd", "q2.5", "q97.5") %in% names(vp$mu)))
})

test_that("extractors work for non-normal fitted objects", {
  skip_if_no_rstan()

  rho_df <- rho_trajectory(get_dcvar_exponential_fit())
  expect_s3_class(rho_df, "data.frame")
  expect_true(all(rho_df$mean >= -1 & rho_df$mean <= 1))

  gamma_params <- var_params(get_constant_gamma_fit())
  expect_true("sigma_gam" %in% names(gamma_params))
  expect_true("shape_gam" %in% names(gamma_params))

  skip_if_not_installed("sn")
  skew_params <- var_params(get_constant_skew_normal_fit())
  expect_true("omega" %in% names(skew_params))
  expect_true("delta" %in% names(skew_params))
})

test_that("hmm_states() returns correct structure", {
  skip_if_no_rstan()

  fit <- get_hmm_fit()
  states <- hmm_states(fit)

  expect_type(states, "list")
  expect_named(states, c("gamma", "viterbi", "rho_state", "A", "rho_hmm"))
  expect_equal(ncol(states$gamma), fit$K)
  expect_equal(dim(states$A), c(fit$K, fit$K))
})

test_that("hmm_states() returns a valid Viterbi path on posterior-mean quantities", {
  skip_if_no_rstan()

  fit <- get_hmm_fit()
  states <- hmm_states(fit)
  n_time_eff <- fit$stan_data$n_time - 1L

  expect_length(states$viterbi, n_time_eff)
  expect_true(all(states$viterbi %in% seq_len(fit$K)))
  # Decoding is deterministic given the fit
  expect_identical(states$viterbi, hmm_states(fit)$viterbi)
})

test_that(".viterbi_path decodes the MAP sequence for a known HMM", {
  # Two states; state 2 strongly favored by emissions except at t = 2, where
  # a sticky transition matrix keeps the path in state 2 anyway.
  obs_ll <- rbind(c(-5, -1), c(-1.5, -2), c(-5, -1))
  log_A <- log(matrix(c(0.9, 0.1, 0.1, 0.9), 2, 2, byrow = TRUE))
  log_pi0 <- log(c(0.5, 0.5))
  expect_identical(.viterbi_path(obs_ll, log_A, log_pi0), c(2L, 2L, 2L))

  # With a flat transition matrix, the emission at t = 2 wins instead.
  log_A_flat <- log(matrix(0.5, 2, 2))
  expect_identical(.viterbi_path(obs_ll, log_A_flat, log_pi0), c(2L, 1L, 2L))
})

test_that("draws() returns posterior draws", {
  skip_if_no_rstan()

  fit <- get_dcvar_fit()
  d <- draws(fit, variable = "mu")
  expect_true(inherits(d, "draws_array"))
})

test_that("dcvar_diagnostics() returns correct fields", {
  skip_if_no_rstan()

  fit <- get_dcvar_fit()
  diag <- dcvar_diagnostics(fit)

  expect_type(diag, "list")
  expect_named(diag, c("n_divergent", "n_max_treedepth", "max_rhat",
                        "min_ess_bulk", "min_ess_tail", "mean_accept_prob"))
  expect_true(diag$max_rhat >= 1)
})

test_that("rho_trajectory() supports a single quantile request", {
  skip_if_no_rstan()

  fit <- get_dcvar_fit()
  rho_df <- rho_trajectory(fit, probs = 0.5)

  expect_true("q50" %in% names(rho_df))
})

test_that("latent_states() supports a single quantile request", {
  skip_if_no_rstan()

  fit <- get_sem_fit()
  states <- latent_states(fit, probs = 0.5)

  expect_true("q50" %in% names(states))
})

test_that("rho_trajectory() and latent_states() honor preserved time values", {
  skip_if_no_rstan()

  fit <- get_dcvar_fit()
  attr(fit$stan_data, "time_values") <- 101:(100 + fit$stan_data$n_time)
  expect_equal(rho_trajectory(fit)$time, 102:(100 + fit$stan_data$n_time))

  sem_fit <- get_sem_fit()
  attr(sem_fit$stan_data, "time_values") <- seq.Date(
    as.Date("2020-01-01"),
    by = "day",
    length.out = sem_fit$stan_data$n_time
  )
  sem_rho <- rho_trajectory(sem_fit)
  sem_states <- latent_states(sem_fit)
  expect_equal(sem_rho$time, attr(sem_fit$stan_data, "time_values")[-1])
  expect_equal(
    unique(sem_states$time),
    attr(sem_fit$stan_data, "time_values")
  )
})

test_that("random_effects() preserves original unit ids", {
  skip_if_no_rstan()

  fit <- get_multilevel_fit()
  attr(fit$stan_data, "ids") <- c("A", "B", "C")
  re <- random_effects(fit)

  expect_equal(unique(re$unit), c("A", "B", "C"))
})

test_that("custom Stan output mismatches fail clearly in extractors", {
  make_stub_draws <- function(variables) {
    posterior::as_draws_array(
      array(
        seq_len(4L * length(variables)),
        dim = c(4L, 1L, length(variables)),
        dimnames = list(NULL, NULL, variables)
      )
    )
  }

  dcvar_fit <- structure(
    list(
      fit = make_stub_draws(c("Phi[1,1]", "Phi[1,2]", "Phi[2,1]", "Phi[2,2]", "sigma_eps[1]", "sigma_eps[2]", "sigma_omega")),
      stan_data = list(n_time = 5, D = 2),
      model = "dcvar",
      vars = c("y1", "y2"),
      standardized = TRUE,
      margins = "normal",
      backend = "rstan",
      priors = list(),
      meta = list()
    ),
    class = c("dcvar_fit", "dcvar_model_fit")
  )
  expect_error(coef(dcvar_fit), "Custom Stan files must preserve the expected parameter names")
  expect_error(var_params(dcvar_fit), "Custom Stan files must preserve")

  multilevel_fit <- structure(
    list(
      fit = make_stub_draws(c("phi_unit[1,2]", "phi_unit[1,3]", "phi_unit[1,4]")),
      stan_data = structure(list(n_time = 4), ids = c("A")),
      model = "multilevel",
      N = 1,
      vars = c("y1", "y2"),
      centered = TRUE,
      person_means = NULL,
      backend = "rstan",
      priors = list(),
      meta = list()
    ),
    class = c("dcvar_multilevel_fit", "dcvar_model_fit")
  )
  expect_error(random_effects(multilevel_fit), "Custom Stan files must preserve")

  sem_fit <- structure(
    list(
      fit = make_stub_draws("rho"),
      stan_data = list(n_time = 4),
      model = "sem",
      vars = c("latent1", "latent2"),
      backend = "rstan",
      priors = list(),
      meta = list()
    ),
    class = c("dcvar_sem_fit", "dcvar_model_fit")
  )
  expect_error(latent_states(sem_fit), "Custom Stan files must preserve the expected parameter and generated-quantity names")
})

test_that("var_params() scopes mixed-margin TV fits to active dimension parameters", {
  vars <- c(
    "mu[1]", "mu[2]",
    "Phi[1,1]", "Phi[1,2]", "Phi[2,1]", "Phi[2,2]",
    "sigma_eps[1]", "sigma_eps[2]",
    "sigma_gam[1]", "sigma_gam[2]",
    "shape_gam[1]", "shape_gam[2]",
    "sigma_omega", "rho[1]", "rho[2]",
    "phi_bar[1]", "phi_bar[2]", "phi_bar[3]", "phi_bar[4]",
    "tau_phi[1]", "tau_phi[2]", "tau_phi[3]", "tau_phi[4]", "rho"
  )
  draws_arr <- posterior::as_draws_array(array(
    seq_len(8L * length(vars)) / 10,
    dim = c(4L, 2L, length(vars)),
    dimnames = list(NULL, NULL, vars)
  ))

  tv_fit <- new_dcvar_tv_fit(
    fit = draws_arr,
    stan_data = list(n_time = 3L, D = 2L),
    vars = c("y1", "y2"),
    standardized = TRUE,
    margins = c("normal", "gamma"),
    skew_direction = c(1L, 1L),
    tv_phi = FALSE,
    tv_sigma = FALSE,
    backend = "rstan",
    priors = list(),
    meta = list(chains = 2L, iter_warmup = 4L, iter_sampling = 4L)
  )
  vp_tv <- var_params(tv_fit)
  expect_identical(vp_tv$sigma_eps$variable, "sigma_eps[1]")
  expect_identical(vp_tv$sigma_gam$variable, "sigma_gam[2]")
  expect_identical(vp_tv$shape_gam$variable, "shape_gam[2]")

  sem_tv_fit <- new_dcvar_sem_tv_fit(
    fit = draws_arr,
    stan_data = list(n_time = 3L),
    vars = c("y1", "y2"),
    J = 3L,
    lambda = rep(0.8, 3L),
    sigma_e = 0.2,
    indicators = list(y1 = paste0("y1_", 1:3), y2 = paste0("y2_", 1:3)),
    margins = c("normal", "gamma"),
    skew_direction = c(1L, 1L),
    tv_phi = FALSE,
    tv_sigma = FALSE,
    backend = "rstan",
    priors = list(),
    meta = list(chains = 2L, iter_warmup = 4L, iter_sampling = 4L)
  )
  vp_sem <- var_params(sem_tv_fit)
  expect_identical(vp_sem$sigma_eps$variable, "sigma_eps[1]")
  expect_identical(vp_sem$sigma_gam$variable, "sigma_gam[2]")
  expect_identical(vp_sem$shape_gam$variable, "shape_gam[2]")

  ml_tv_fit <- new_dcvar_multilevel_tv_fit(
    fit = draws_arr,
    stan_data = list(n_time = 3L),
    N = 2L,
    vars = c("y1", "y2"),
    centered = TRUE,
    person_means = matrix(0, 2L, 2L),
    priors = list(),
    meta = list(chains = 2L, iter_warmup = 4L, iter_sampling = 4L),
    margins = c("normal", "gamma"),
    skew_direction = c(1L, 1L),
    tv_phi = FALSE,
    tv_sigma = FALSE,
    backend = "rstan"
  )
  vp_ml <- var_params(ml_tv_fit)
  expect_identical(vp_ml$sigma_eps$variable, "sigma_eps[1]")
  expect_identical(vp_ml$sigma_gam$variable, "sigma_gam[2]")
  expect_identical(vp_ml$shape_gam$variable, "shape_gam[2]")
})

test_that("rho_trajectory.dcvar_sem_fit validates probs", {
  sem_fit <- structure(
    list(
      fit = posterior::as_draws_array(array(0.3, dim = c(4L, 1L, 1L), dimnames = list(NULL, NULL, "rho"))),
      stan_data = list(n_time = 4L),
      backend = "rstan"
    ),
    class = c("dcvar_sem_fit", "dcvar_model_fit")
  )
  expect_error(rho_trajectory(sem_fit, probs = c(-0.1, 0.5)), "probs")
})
