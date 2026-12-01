// Unified Constant Clayton-Copula VAR(1) Engine
// Serves both homogeneous normal margins (half_normal_sigma_prior = 1) and
// per-variable mixed margins (half_normal_sigma_prior = 0) under a Clayton copula.

functions {
#include functions/clayton_copula.stan
#include functions/var_residuals.stan
#include functions/margins.stan
}

data {
  int<lower=2> n_time;
  int<lower=2, upper=2> D;
  matrix[n_time, D] Y;
  array[D] int<lower=1, upper=4> family;
  vector[D] skew_direction;

  real<lower=0> sigma_mu_prior;
  real<lower=0> sigma_phi_prior;
  real<lower=0> sigma_eps_prior;
  int<lower=0, upper=1> half_normal_sigma_prior;
}

transformed data {
  int n_time_eff = n_time - 1;
  int has_norm = (family[1] == 1 || family[2] == 1);
  int has_exp  = (family[1] == 2 || family[2] == 2);
  int has_sn   = (family[1] == 3 || family[2] == 3);
  int has_gam  = (family[1] == 4 || family[2] == 4);
  int has_eta  = (has_exp || has_gam);
}

parameters {
  vector[D] mu;
  matrix[D, D] Phi;
  real<lower=1e-6> theta;

  vector<lower=0.01>[has_norm ? D : 0] sigma_eps;
  vector[has_eta ? D : 0] eta;
  vector<lower=0>[has_sn ? D : 0] omega;
  vector<lower=-1, upper=1>[has_sn ? D : 0] delta;
  vector<lower=0>[has_gam ? D : 0] shape_gam;
}

transformed parameters {
  matrix[n_time_eff, D] eps = compute_var_residuals(Y, mu, Phi, n_time_eff, D);
  vector[has_sn ? D : 0] alpha = sn_alpha_vec(delta);
  vector[has_sn ? D : 0] xi = sn_xi_vec(omega, delta);
}

model {
  real tiny = 1e-9;
  vector[D] sigma_exp_loc = rep_vector(1, D);
  vector[D] rate_exp_loc = rep_vector(1, D);
  vector[D] mean_gam_loc = rep_vector(1, D);
  vector[D] rate_gam_loc = rep_vector(1, D);

  mu ~ normal(0, sigma_mu_prior);
  to_vector(Phi) ~ normal(0, sigma_phi_prior);
  theta ~ lognormal(0, 1);

  if (half_normal_sigma_prior == 1) {
    sigma_eps ~ normal(0, sigma_eps_prior);
  } else {
    sigma_eps ~ exponential(1.0 / sigma_eps_prior);
  }
  omega ~ normal(0, 1);
  delta ~ normal(0, 0.5);
  shape_gam ~ lognormal(log(1), 0.5);

  if (has_eta) {
    for (i in 1:D) {
      if (family[i] == 2 || family[i] == 4) {
        real lb = shifted_support_lb(eps[, i], skew_direction[i], n_time_eff);
        if (family[i] == 2) {
          sigma_exp_loc[i] = lb + exp(eta[i]) + tiny;
          rate_exp_loc[i] = 1.0 / sigma_exp_loc[i];
          target += lognormal_lpdf(sigma_exp_loc[i] | 0, 0.5) + eta[i];
        } else {
          mean_gam_loc[i] = lb + exp(eta[i]) + tiny;
          rate_gam_loc[i] = shape_gam[i] / mean_gam_loc[i];
          target += lognormal_lpdf(mean_gam_loc[i] | 0, 0.5) + eta[i];
        }
      } else {
        eta[i] ~ std_normal();
      }
    }
  }

  for (t in 1:n_time_eff) {
    vector[2] u_vec;
    for (i in 1:D) {
      vector[2] m_eval = margin_const_eval(
        eps[t, i], i, family[i], skew_direction[i],
        sigma_eps, sigma_exp_loc, rate_exp_loc,
        xi, omega, alpha, mean_gam_loc, shape_gam, rate_gam_loc
      );
      target += m_eval[1];
      u_vec[i] = m_eval[2];
    }
    target += clayton_copula_ld(u_vec[1], u_vec[2], theta);
  }
}

generated quantities {
  vector[n_time_eff] log_lik;
  matrix[n_time_eff, D] eps_rep;
  vector[has_exp ? D : 0] sigma_exp = rep_vector(0, has_exp ? D : 0);
  vector[has_gam ? D : 0] sigma_gam = rep_vector(0, has_gam ? D : 0);

  {
    real tiny = 1e-9;
    vector[D] sigma_exp_loc = rep_vector(1, D);
    vector[D] rate_exp_loc = rep_vector(1, D);
    vector[D] mean_gam_loc = rep_vector(1, D);
    vector[D] rate_gam_loc = rep_vector(1, D);

    for (i in 1:D) {
      if (family[i] == 2 || family[i] == 4) {
        real lb = shifted_support_lb(eps[, i], skew_direction[i], n_time_eff);
        if (family[i] == 2) {
          sigma_exp_loc[i] = lb + exp(eta[i]) + tiny;
          rate_exp_loc[i] = 1.0 / sigma_exp_loc[i];
          sigma_exp[i] = sigma_exp_loc[i];
        } else {
          mean_gam_loc[i] = lb + exp(eta[i]) + tiny;
          rate_gam_loc[i] = shape_gam[i] / mean_gam_loc[i];
          sigma_gam[i] = mean_gam_loc[i] / sqrt(shape_gam[i]);
        }
      }
    }

    for (t in 1:n_time_eff) {
      log_lik[t] = 0;
      vector[2] u_vec;
      for (i in 1:D) {
        vector[2] m_eval = margin_const_eval(
          eps[t, i], i, family[i], skew_direction[i],
          sigma_eps, sigma_exp_loc, rate_exp_loc,
          xi, omega, alpha, mean_gam_loc, shape_gam, rate_gam_loc
        );
        log_lik[t] += m_eval[1];
        u_vec[i] = m_eval[2];
      }
      log_lik[t] += clayton_copula_ld(u_vec[1], u_vec[2], theta);

      eps_rep[t, ] = clayton_copula_eps_rep_rng(
        theta, D, family, skew_direction, sigma_eps, sigma_exp_loc, rate_exp_loc
      );
    }
  }
}
