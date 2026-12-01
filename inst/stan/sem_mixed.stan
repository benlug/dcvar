// Unified Fixed-Measurement SEM Gaussian-Copula VAR(1) Engine
// Serves homogeneous normal (sigma), homogeneous exponential, skew-normal,
// gamma, and mixed per-variable latent innovation margins.

functions {
#include functions/gaussian_copula.stan
#include functions/gaussian_copula_uv.stan
#include functions/margins.stan
}

data {
  int<lower=1> n_time;
  int<lower=1> J;
  matrix[n_time, 2 * J] y;
  vector[J] lambda;
  real<lower=0> sigma_e;
  array[2] int<lower=1, upper=4> family;
  vector[2] skew_direction;

  real<lower=0> prior_mu_sd;
  real<lower=0> prior_phi_sd;
  real<lower=0> prior_sigma_sd;
  real<lower=0> prior_rho_sd;
  int<lower=0, upper=1> normal_uses_sigma;
}

transformed data {
  int has_norm = (family[1] == 1 || family[2] == 1);
  int has_exp  = (family[1] == 2 || family[2] == 2);
  int has_sn   = (family[1] == 3 || family[2] == 3);
  int has_gam  = (family[1] == 4 || family[2] == 4);
  int has_eta  = (has_exp || has_gam);
  int use_sigma = (has_norm && normal_uses_sigma == 1);
  int use_sigma_eps = (has_norm && normal_uses_sigma == 0);
}

parameters {
  vector[2] mu;
  real<lower=-0.99, upper=0.99> phi11;
  real<lower=-0.99, upper=0.99> phi12;
  real<lower=-0.99, upper=0.99> phi21;
  real<lower=-0.99, upper=0.99> phi22;
  real rho_raw;
  matrix[n_time, 2] zeta;

  vector<lower=0>[use_sigma ? 2 : 0] sigma;
  vector<lower=0>[use_sigma_eps ? 2 : 0] sigma_eps;
  vector[has_eta ? 2 : 0] eta;
  vector<lower=0>[has_sn ? 2 : 0] omega;
  vector<lower=-1, upper=1>[has_sn ? 2 : 0] delta;
  vector<lower=0>[has_gam ? 2 : 0] shape_gam;
}

transformed parameters {
  matrix[2, 2] B;
  matrix[n_time, 2] state;
  real rho = 0.97 * tanh(rho_raw);
  vector[has_sn ? 2 : 0] alpha = sn_alpha_vec(delta);
  vector[has_sn ? 2 : 0] xi = sn_xi_vec(omega, delta);

  B[1, 1] = phi11; B[1, 2] = phi12;
  B[2, 1] = phi21; B[2, 2] = phi22;

  {
    vector[2] s;
    for (t in 1:n_time) {
      vector[2] zt = to_vector(zeta[t]);
      s = (t == 1) ? (mu + zt) : (mu + B * s + zt);
      state[t, 1] = s[1];
      state[t, 2] = s[2];
    }
  }
}

model {
  vector[has_norm ? 2 : 0] s_norm;
  vector[2] sigma_exp_loc = rep_vector(1, 2);
  vector[2] rate_exp_loc = rep_vector(1, 2);
  vector[2] mean_gam_loc = rep_vector(1, 2);
  vector[2] rate_gam_loc = rep_vector(1, 2);

  if (use_sigma) {
    s_norm = sigma;
  } else if (use_sigma_eps) {
    s_norm = sigma_eps;
  }

  mu ~ normal(0, prior_mu_sd);
  phi11 ~ normal(0, prior_phi_sd);
  phi12 ~ normal(0, prior_phi_sd);
  phi21 ~ normal(0, prior_phi_sd);
  phi22 ~ normal(0, prior_phi_sd);
  rho_raw ~ normal(0, prior_rho_sd);

  sigma ~ lognormal(0, prior_sigma_sd);
  sigma_eps ~ lognormal(0, prior_sigma_sd);
  omega ~ normal(0, 1);
  delta ~ normal(0, 0.5);
  shape_gam ~ lognormal(log(1), 0.5);

  if (has_eta) {
    for (i in 1:2) {
      if (family[i] == 2 || family[i] == 4) {
        real lb = shifted_support_lb(zeta[, i], skew_direction[i], n_time);
        if (family[i] == 2) {
          sigma_exp_loc[i] = lb + exp(eta[i]) + 1e-9;
          rate_exp_loc[i] = 1.0 / sigma_exp_loc[i];
          target += lognormal_lpdf(sigma_exp_loc[i] | 0, prior_sigma_sd) + eta[i];
        } else {
          mean_gam_loc[i] = lb + exp(eta[i]) + 1e-9;
          rate_gam_loc[i] = shape_gam[i] / mean_gam_loc[i];
          target += lognormal_lpdf(mean_gam_loc[i] | 0, prior_sigma_sd) + eta[i];
        }
      } else {
        eta[i] ~ std_normal();
      }
    }
  }

  for (t in 1:n_time) {
    if (family[1] == 1 && family[2] == 1) {
      target += normal_lpdf(zeta[t, 1] | 0, s_norm[1])
                + normal_lpdf(zeta[t, 2] | 0, s_norm[2])
                + gaussian_copula_z_lpdf(to_vector(zeta[t, ] ./ s_norm') | rho);
    } else {
      vector[2] u_vec;
      for (i in 1:2) {
        vector[2] m_eval = margin_const_eval(
          zeta[t, i], i, family[i], skew_direction[i],
          s_norm, sigma_exp_loc, rate_exp_loc,
          xi, omega, alpha, mean_gam_loc, shape_gam, rate_gam_loc
        );
        target += m_eval[1];
        u_vec[i] = m_eval[2];
      }
      target += gaussian_copula_uv_lpdf(u_vec | rho);
    }
  }

  for (t in 1:n_time) {
    for (j in 1:J) {
      y[t, j]     ~ normal(lambda[j] * state[t, 1], sigma_e);
      y[t, J + j] ~ normal(lambda[j] * state[t, 2], sigma_e);
    }
  }
}

generated quantities {
  matrix[2, 2] Phi;
  vector[n_time] log_lik;
  vector[has_exp ? 2 : 0] sigma_exp = rep_vector(0, has_exp ? 2 : 0);
  vector[has_gam ? 2 : 0] sigma_gam = rep_vector(0, has_gam ? 2 : 0);

  Phi[1, 1] = phi11; Phi[1, 2] = phi12;
  Phi[2, 1] = phi21; Phi[2, 2] = phi22;

  {
    vector[has_norm ? 2 : 0] s_norm;
    vector[2] sigma_exp_loc = rep_vector(1, 2);
    vector[2] rate_exp_loc = rep_vector(1, 2);
    vector[2] mean_gam_loc = rep_vector(1, 2);
    vector[2] rate_gam_loc = rep_vector(1, 2);

    if (use_sigma) {
      s_norm = sigma;
    } else if (use_sigma_eps) {
      s_norm = sigma_eps;
    }

    for (i in 1:2) {
      if (family[i] == 2 || family[i] == 4) {
        real lb = shifted_support_lb(zeta[, i], skew_direction[i], n_time);
        if (family[i] == 2) {
          sigma_exp_loc[i] = lb + exp(eta[i]) + 1e-9;
          rate_exp_loc[i] = 1.0 / sigma_exp_loc[i];
          sigma_exp[i] = sigma_exp_loc[i];
        } else {
          mean_gam_loc[i] = lb + exp(eta[i]) + 1e-9;
          rate_gam_loc[i] = shape_gam[i] / mean_gam_loc[i];
          sigma_gam[i] = mean_gam_loc[i] / sqrt(shape_gam[i]);
        }
      }
    }

    for (t in 1:n_time) {
      vector[2] u_vec;
      log_lik[t] = 0;
      for (i in 1:2) {
        vector[2] m_eval = margin_const_eval(
          zeta[t, i], i, family[i], skew_direction[i],
          s_norm, sigma_exp_loc, rate_exp_loc,
          xi, omega, alpha, mean_gam_loc, shape_gam, rate_gam_loc
        );
        log_lik[t] += m_eval[1];
        u_vec[i] = m_eval[2];
      }
      if (family[1] == 1 && family[2] == 1) {
        log_lik[t] += gaussian_copula_z_lpdf(to_vector(zeta[t, ] ./ s_norm') | rho);
      } else {
        log_lik[t] += gaussian_copula_uv_lpdf(u_vec | rho);
      }

      for (j in 1:J) {
        log_lik[t] += normal_lpdf(y[t, j] | lambda[j] * state[t, 1], sigma_e);
        log_lik[t] += normal_lpdf(y[t, J + j] | lambda[j] * state[t, 2], sigma_e);
      }
    }
  }
}
