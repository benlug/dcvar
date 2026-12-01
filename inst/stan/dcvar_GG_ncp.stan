// DC-VAR(1) Model with Homogeneous Gamma Margins (NCP, shared scalar shape_gam)

functions {
#include functions/gaussian_copula_uv.stan
#include functions/var_residuals.stan
#include functions/ncp_random_walk.stan
#include functions/margins.stan
}

data {
  int<lower=2> n_time;
  int<lower=2, upper=2> D;
  matrix[n_time, D] Y;
  vector[D] skew_direction;

  real<lower=0> sigma_mu_prior;
  real<lower=0> sigma_phi_prior;
  real<lower=0> sigma_omega_prior;
  real<lower=0> rho_init_prior_sd;
}

transformed data {
  int n_time_eff = n_time - 1;
  array[2] int gamma_fams = {4, 4};
}

parameters {
  vector[D] mu;
  matrix[D, D] Phi;
  vector[D] eta;
  real<lower=0> shape_gam;

  real z_rho_init;
  real<lower=0.001> sigma_omega;
  vector[n_time_eff] omega_raw;
}

transformed parameters {
  matrix[n_time_eff, D] eps = compute_var_residuals(Y, mu, Phi, n_time_eff, D);
  vector[n_time_eff] z_rho = compute_z_rho_ncp(z_rho_init, sigma_omega, omega_raw, n_time_eff);
  vector[n_time_eff] rho;
  for (t in 1:n_time_eff) rho[t] = tanh(z_rho[t]);
}

model {
  vector[D] mean_gam;
  vector[D] rate_gam;
  real tiny = 1e-9;

  mu ~ normal(0, sigma_mu_prior);
  to_vector(Phi) ~ normal(0, sigma_phi_prior);
  z_rho_init ~ normal(0, rho_init_prior_sd);
  sigma_omega ~ exponential(1.0 / sigma_omega_prior);
  omega_raw ~ std_normal();
  shape_gam ~ lognormal(log(1), 0.5);

  for (i in 1:D) {
    real lb = shifted_support_lb(eps[, i], skew_direction[i], n_time_eff);
    mean_gam[i] = lb + exp(eta[i]) + tiny;
    rate_gam[i] = shape_gam / mean_gam[i];
    target += lognormal_lpdf(mean_gam[i] | 0, 0.5) + eta[i];
  }

  for (t in 1:n_time_eff) {
    vector[2] u_vec;
    for (i in 1:D) {
      vector[2] m_eval = gamma_shared_eval(
        eps[t, i], skew_direction[i], mean_gam[i], shape_gam, rate_gam[i]
      );
      target += m_eval[1];
      u_vec[i] = m_eval[2];
    }
    target += gaussian_copula_uv_lpdf(u_vec | rho[t]);
  }
}

generated quantities {
  vector[n_time_eff] log_lik;
  matrix[n_time_eff, D] eps_rep;
  vector[D] sigma_gam;

  {
    real sqrt_shape = sqrt(shape_gam);
    real tiny = 1e-9;
    vector[D] mean_gam;
    vector[D] rate_gam;
    vector[0] empty_vec;

    for (i in 1:D) {
      real lb = shifted_support_lb(eps[, i], skew_direction[i], n_time_eff);
      mean_gam[i] = lb + exp(eta[i]) + tiny;
      sigma_gam[i] = mean_gam[i] / sqrt_shape;
      rate_gam[i] = shape_gam / mean_gam[i];
    }

    for (t in 1:n_time_eff) {
      log_lik[t] = 0;
      vector[2] u_vec;
      for (i in 1:D) {
        vector[2] m_eval = gamma_shared_eval(
          eps[t, i], skew_direction[i], mean_gam[i], shape_gam, rate_gam[i]
        );
        log_lik[t] += m_eval[1];
        u_vec[i] = m_eval[2];
      }
      log_lik[t] += gaussian_copula_uv_lpdf(u_vec | rho[t]);

      eps_rep[t, ] = gaussian_copula_const_eps_rep_rng(
        rho[t], D, gamma_fams, skew_direction, empty_vec, empty_vec, empty_vec
      );
    }
  }
}
