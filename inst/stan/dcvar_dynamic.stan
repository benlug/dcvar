// Unified Dynamic Copula VAR(1) Engine
// Serves classic DC-VAR (normal, exponential, skew-normal, and mixed margins),
// time-varying DC-VAR (tv_phi / tv_sigma across all margin families), and
// covariate DC-VAR with residual drift (P > 0). Homogeneous non-TV gamma routes
// to dcvar_GG_ncp.stan to preserve its shared scalar shape_gam parameter;
// no-drift covariate DC-VAR routes to dcvar_covariate_nodrift.stan.

functions {
#include functions/gaussian_copula.stan
#include functions/gaussian_copula_uv.stan
#include functions/var_residuals.stan
#include functions/ncp_random_walk.stan
#include functions/margins.stan
#include functions/softplus.stan
}

data {
  int<lower=2> n_time;
  int<lower=2, upper=2> D;
  matrix[n_time, D] Y;
  array[D] int<lower=1, upper=4> family;
  vector[D] skew_direction;

  int<lower=0, upper=1> tv_phi;
  array[4] int<lower=0, upper=1> phi_tv_mask;
  int<lower=0, upper=1> tv_sigma;

  real<lower=0> sigma_mu_prior;
  real<lower=0> sigma_phi_prior;
  real<lower=0> sigma_eps_prior;
  real<lower=0> sigma_omega_prior;
  real<lower=0> rho_init_prior_sd;
  real<lower=0> tau_phi_prior;
  real<lower=0> tau_sigma_prior;
  real<lower=0> barrier_k;

  int<lower=0> P;
  matrix[n_time, P] X;
  real<lower=0> sigma_beta_prior;
  int<lower=0, upper=1> zero_init_eta;
  int<lower=0, upper=1> copula_normal_fastpath;
}

transformed data {
  int n_time_eff = n_time - 1;
  int n_phi_tv = 0;
  for (k in 1:4) n_phi_tv += phi_tv_mask[k];
  int n_phi = tv_phi ? n_time_eff : 0;
  int n_sig = tv_sigma ? n_time_eff : 0;
  int n_omega = n_time_eff - zero_init_eta;

  int has_norm = (family[1] == 1 || family[2] == 1);
  int has_exp  = (family[1] == 2 || family[2] == 2);
  int has_sn   = (family[1] == 3 || family[2] == 3);
  int has_gam  = (family[1] == 4 || family[2] == 4);
  int has_eta  = (has_exp || has_gam);
}

parameters {
  vector[D] mu;
  matrix[D, D] Phi;

  real z_rho_init;
  real<lower=0.001> sigma_omega;
  vector[n_omega] omega_raw;

  vector[P] beta;

  vector<lower=0.01>[has_norm ? D : 0] sigma_eps;
  vector[has_eta ? D : 0] eta;
  vector<lower=0>[has_sn ? D : 0] omega;
  vector<lower=-1, upper=1>[has_sn ? D : 0] delta;
  vector<lower=0>[has_gam ? D : 0] shape_gam;

  vector<lower=0>[n_phi_tv] tau_phi;
  matrix[n_phi, n_phi_tv] phi_raw;
  vector<lower=0>[tv_sigma ? D : 0] tau_sigma;
  matrix[n_sig, D] sigma_raw;
}

transformed parameters {
  real beta_0 = z_rho_init;
  vector[n_time_eff] z_drift;
  vector[n_time_eff] z_rho;
  vector[n_time_eff] rho;

  matrix[n_phi, 4] phi_dev;
  matrix[n_sig, D] sigma_dev;
  matrix[n_time_eff, D] eps;

  vector[has_sn ? D : 0] alpha = sn_alpha_vec(delta);
  vector[has_sn ? D : 0] xi = sn_xi_vec(omega, delta);

  if (zero_init_eta == 1) {
    z_drift[1] = 0;
    for (t in 2:n_time_eff) {
      z_drift[t] = z_drift[t - 1] + sigma_omega * omega_raw[t - 1];
    }
  } else {
    z_drift = compute_rw_ncp(0, sigma_omega, omega_raw, n_time_eff);
  }

  for (t in 1:n_time_eff) {
    z_rho[t] = z_rho_init
               + (P > 0 ? dot_product(to_vector(X[t + 1, ]), beta) : 0)
               + z_drift[t];
    rho[t] = tanh(z_rho[t]);
  }

  if (tv_phi == 1) {
    matrix[n_time_eff, 4] phi_t_local;
    int idx = 0;
    for (k in 1:4) {
      if (phi_tv_mask[k] == 1) {
        idx += 1;
        phi_dev[, k] = compute_rw_ncp(0, tau_phi[idx], phi_raw[, idx], n_time_eff);
      } else {
        phi_dev[, k] = rep_vector(0, n_time_eff);
      }
    }
    phi_t_local[, 1] = phi_dev[, 1] + Phi[1, 1];
    phi_t_local[, 2] = phi_dev[, 2] + Phi[1, 2];
    phi_t_local[, 3] = phi_dev[, 3] + Phi[2, 1];
    phi_t_local[, 4] = phi_dev[, 4] + Phi[2, 2];
    eps = compute_var_residuals_tv(Y, mu, phi_t_local, n_time_eff, D);
  } else {
    eps = compute_var_residuals(Y, mu, Phi, n_time_eff, D);
  }

  if (tv_sigma == 1) {
    for (i in 1:D) {
      sigma_dev[, i] = compute_rw_ncp(0, tau_sigma[i], sigma_raw[, i], n_time_eff);
    }
  }
}

model {
  real tiny = 1e-9;
  vector[D] sigma_exp_loc = rep_vector(1, D);
  vector[D] rate_exp_loc = rep_vector(1, D);
  vector[D] mean_gam_loc = rep_vector(1, D);
  vector[D] rate_gam_loc = rep_vector(1, D);

  mu ~ normal(0, sigma_mu_prior);
  to_vector(Phi) ~ normal(0, sigma_phi_prior);
  z_rho_init ~ normal(0, rho_init_prior_sd);
  sigma_omega ~ exponential(1.0 / sigma_omega_prior);
  omega_raw ~ std_normal();
  beta ~ normal(0, sigma_beta_prior);

  sigma_eps ~ exponential(1.0 / sigma_eps_prior);
  omega ~ normal(0, 1);
  delta ~ normal(0, 0.5);
  shape_gam ~ lognormal(log(1), 0.5);

  tau_phi ~ exponential(1.0 / tau_phi_prior);
  to_vector(phi_raw) ~ std_normal();
  tau_sigma ~ exponential(1.0 / tau_sigma_prior);
  to_vector(sigma_raw) ~ std_normal();

  if (has_eta) {
    for (i in 1:D) {
      if (family[i] == 2 || family[i] == 4) {
        if (tv_sigma == 1) {
          eta[i] ~ normal(0, 0.5);
        } else {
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
        }
      } else {
        eta[i] ~ std_normal();
      }
    }
  }

  for (t in 1:n_time_eff) {
    if (copula_normal_fastpath == 1 && family[1] == 1 && family[2] == 1 && tv_sigma == 0) {
      target += normal_lpdf(eps[t, 1] | 0, sigma_eps[1])
                + normal_lpdf(eps[t, 2] | 0, sigma_eps[2])
                + gaussian_copula_z_lpdf(to_vector(eps[t, ] ./ sigma_eps') | rho[t]);
    } else {
      vector[2] u_vec;
      for (i in 1:D) {
        vector[2] m_eval = margin_tv_eval(
          eps[t, i], i, family[i], skew_direction[i],
          tv_sigma, sigma_dev, t, barrier_k,
          sigma_eps, eta, sigma_exp_loc, rate_exp_loc,
          xi, omega, delta, alpha, mean_gam_loc, shape_gam, rate_gam_loc
        );
        target += m_eval[1];
        u_vec[i] = m_eval[2];
      }
      target += gaussian_copula_uv_lpdf(u_vec | rho[t]);
    }
  }
}

generated quantities {
  vector[n_time_eff] log_lik;
  matrix[n_time_eff, D] eps_rep;
  vector[has_exp ? D : 0] sigma_exp = rep_vector(0, has_exp ? D : 0);
  vector[has_gam ? D : 0] sigma_gam = rep_vector(0, has_gam ? D : 0);

  matrix[n_phi, 4] phi_t;
  matrix[n_sig, D] sigma_t;
  vector[tv_phi ? n_time_eff : 1] spectral_radius;
  int<lower=0> n_nonstationary = 0;

  {
    real tiny = 1e-9;
    vector[D] sigma_exp_loc = rep_vector(1, D);
    vector[D] rate_exp_loc = rep_vector(1, D);
    vector[D] mean_gam_loc = rep_vector(1, D);
    vector[D] rate_gam_loc = rep_vector(1, D);

    for (i in 1:D) {
      if (family[i] == 2 || family[i] == 4) {
        if (tv_sigma == 1) {
          real m_base = exp(eta[i]);
          if (family[i] == 2) {
            sigma_exp[i] = m_base;
          } else {
            sigma_gam[i] = m_base / sqrt(shape_gam[i]);
          }
        } else {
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
    }

    if (tv_phi == 1) {
      for (t in 1:n_time_eff) {
        phi_t[t, 1] = Phi[1, 1] + phi_dev[t, 1];
        phi_t[t, 2] = Phi[1, 2] + phi_dev[t, 2];
        phi_t[t, 3] = Phi[2, 1] + phi_dev[t, 3];
        phi_t[t, 4] = Phi[2, 2] + phi_dev[t, 4];
        spectral_radius[t] = spectral_radius_2x2(
          phi_t[t, 1], phi_t[t, 2], phi_t[t, 3], phi_t[t, 4]
        );
        if (spectral_radius[t] >= 1.0) n_nonstationary += 1;
      }
    } else {
      spectral_radius[1] = spectral_radius_2x2(
        Phi[1, 1], Phi[1, 2], Phi[2, 1], Phi[2, 2]
      );
      if (spectral_radius[1] >= 1.0) n_nonstationary = 1;
    }

    if (tv_sigma == 1) {
      for (i in 1:D) {
        for (t in 1:n_time_eff) {
          if (family[i] == 1) {
            sigma_t[t, i] = sigma_eps[i] * exp(sigma_dev[t, i]);
          } else if (family[i] == 3) {
            sigma_t[t, i] = omega[i] * exp(sigma_dev[t, i]) *
              sqrt(1 - 2 * square(delta[i]) / pi());
          } else if (family[i] == 2) {
            sigma_t[t, i] = exp(eta[i] + sigma_dev[t, i]);
          } else {
            sigma_t[t, i] = exp(eta[i] + sigma_dev[t, i]) / sqrt(shape_gam[i]);
          }
        }
      }
    }

    for (t in 1:n_time_eff) {
      log_lik[t] = 0;
      vector[2] u_vec;
      for (i in 1:D) {
        vector[2] m_eval = margin_tv_eval(
          eps[t, i], i, family[i], skew_direction[i],
          tv_sigma, sigma_dev, t, barrier_k,
          sigma_eps, eta, sigma_exp_loc, rate_exp_loc,
          xi, omega, delta, alpha, mean_gam_loc, shape_gam, rate_gam_loc
        );
        log_lik[t] += m_eval[1];
        u_vec[i] = m_eval[2];
      }
      if (copula_normal_fastpath == 1 && family[1] == 1 && family[2] == 1 && tv_sigma == 0) {
        log_lik[t] += gaussian_copula_z_lpdf(to_vector(eps[t, ] ./ sigma_eps') | rho[t]);
      } else {
        log_lik[t] += gaussian_copula_uv_lpdf(u_vec | rho[t]);
      }

      eps_rep[t, ] = gaussian_copula_tv_eps_rep_rng(
        rho[t], D, family, skew_direction,
        tv_sigma, sigma_dev, t, barrier_k,
        sigma_eps, eta, sigma_exp_loc, rate_exp_loc
      );
    }
  }
}
