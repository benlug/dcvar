// Time-Varying Multilevel Gaussian-Copula VAR(1) Engine with Mixed Margins
// Unit-specific Phi baselines plus optional shared time-varying Phi(t) drift
// and/or log-scale innovation SD walks sigma(t).

functions {
#include functions/gaussian_copula_uv.stan
#include functions/var_residuals.stan
#include functions/ncp_random_walk.stan
#include functions/margins.stan
#include functions/softplus.stan

  real multilevel_tv_mixed_partial_sum_lpmf(
    array[] int slice_idx, int start, int end,
    int n_time,
    array[] matrix y,
    matrix phi_unit,
    int tv_phi,
    matrix phi_dev,
    array[] int family,
    vector skew_direction,
    int tv_sigma,
    matrix sigma_dev,
    real barrier_k,
    vector sigma_eps,
    vector eta,
    vector sigma_exp_loc,
    vector rate_exp_loc,
    vector xi,
    vector omega,
    vector delta,
    vector alpha,
    vector mean_gam_loc,
    vector shape_gam,
    vector rate_gam_loc,
    real rho
  ) {
    real lp = 0;
    int slice_len = end - start + 1;
    for (k in 1:slice_len) {
      int i = slice_idx[k];
      for (t in 2:n_time) {
        int tt = t - 1;
        matrix[2, 2] Phi_T;
        row_vector[2] res;
        vector[2] u;
        Phi_T[1, 1] = phi_unit[i, 1] + (tv_phi == 1 ? phi_dev[tt, 1] : 0);
        Phi_T[2, 1] = phi_unit[i, 2] + (tv_phi == 1 ? phi_dev[tt, 2] : 0);
        Phi_T[1, 2] = phi_unit[i, 3] + (tv_phi == 1 ? phi_dev[tt, 3] : 0);
        Phi_T[2, 2] = phi_unit[i, 4] + (tv_phi == 1 ? phi_dev[tt, 4] : 0);
        res = y[i][t] - y[i][t - 1] * Phi_T;

        for (j in 1:2) {
          vector[2] m_eval = margin_tv_eval(
            res[j], j, family[j], skew_direction[j],
            tv_sigma, sigma_dev, tt, barrier_k,
            sigma_eps, eta, sigma_exp_loc, rate_exp_loc,
            xi, omega, delta, alpha, mean_gam_loc, shape_gam, rate_gam_loc
          );
          lp += m_eval[1];
          u[j] = m_eval[2];
        }
        lp += gaussian_copula_uv_lpdf(u | rho);
      }
    }
    return lp;
  }
}

data {
  int<lower=1> N;
  int<lower=2> n_time;
  array[N] matrix[n_time, 2] y;
  array[2] int<lower=1, upper=4> family;
  vector[2] skew_direction;

  int<lower=0, upper=1> tv_phi;
  array[4] int<lower=0, upper=1> phi_tv_mask;
  int<lower=0, upper=1> tv_sigma;

  real<lower=0> prior_phi_bar_sd;
  real<lower=0> prior_tau_phi_scale;
  real<lower=0> prior_sigma_sd;
  real<lower=0> prior_rho_sd;
  real<lower=0> tau_phi_prior;
  real<lower=0> tau_sigma_prior;
  real<lower=0> barrier_k;
  int<lower=0> grainsize;
}

transformed data {
  array[N] int unit_idx = linspaced_int_array(N, 1, N);
  int n_time_eff = n_time - 1;
  int n_phi_tv = 0;
  for (k in 1:4) n_phi_tv += phi_tv_mask[k];
  int n_phi = tv_phi ? n_time_eff : 0;
  int n_sig = tv_sigma ? n_time_eff : 0;

  int has_norm = (family[1] == 1 || family[2] == 1);
  int has_exp  = (family[1] == 2 || family[2] == 2);
  int has_sn   = (family[1] == 3 || family[2] == 3);
  int has_gam  = (family[1] == 4 || family[2] == 4);
  int has_eta  = (has_exp || has_gam);
}

parameters {
  vector[4] phi_bar;
  vector<lower=0>[4] tau_phi;
  matrix[N, 4] z_phi;
  real<lower=-1, upper=1> rho;

  vector<lower=0.01>[has_norm ? 2 : 0] sigma_eps;
  vector[has_eta ? 2 : 0] eta;
  vector<lower=0>[has_sn ? 2 : 0] omega;
  vector<lower=-1, upper=1>[has_sn ? 2 : 0] delta;
  vector<lower=0>[has_gam ? 2 : 0] shape_gam;

  vector<lower=0>[n_phi_tv] tau_phi_tv;
  matrix[n_phi, n_phi_tv] phi_raw;
  vector<lower=0>[tv_sigma ? 2 : 0] tau_sigma;
  matrix[n_sig, 2] sigma_raw;
}

transformed parameters {
  matrix[N, 4] phi_unit;
  matrix[n_phi, 4] phi_dev;
  matrix[n_sig, 2] sigma_dev;

  vector[has_sn ? 2 : 0] alpha = sn_alpha_vec(delta);
  vector[has_sn ? 2 : 0] xi = sn_xi_vec(omega, delta);

  for (i in 1:N) {
    for (k in 1:4) phi_unit[i, k] = phi_bar[k] + tau_phi[k] * z_phi[i, k];
  }

  if (tv_phi == 1) {
    int idx = 0;
    for (k in 1:4) {
      if (phi_tv_mask[k] == 1) {
        idx += 1;
        phi_dev[, k] = compute_rw_ncp(0, tau_phi_tv[idx], phi_raw[, idx], n_time_eff);
      } else {
        phi_dev[, k] = rep_vector(0, n_time_eff);
      }
    }
  }

  if (tv_sigma == 1) {
    for (j in 1:2) {
      sigma_dev[, j] = compute_rw_ncp(0, tau_sigma[j], sigma_raw[, j], n_time_eff);
    }
  }
}

model {
  vector[2] sigma_exp_loc = rep_vector(1, 2);
  vector[2] rate_exp_loc = rep_vector(1, 2);
  vector[2] mean_gam_loc = rep_vector(1, 2);
  vector[2] rate_gam_loc = rep_vector(1, 2);
  real tiny = 1e-9;

  phi_bar ~ normal(0, prior_phi_bar_sd);
  tau_phi ~ student_t(3, 0, prior_tau_phi_scale);
  to_vector(z_phi) ~ std_normal();
  rho ~ normal(0, prior_rho_sd);

  sigma_eps ~ normal(0, prior_sigma_sd);
  omega ~ normal(0, 1);
  delta ~ normal(0, 0.5);
  shape_gam ~ lognormal(log(1), 0.5);

  tau_phi_tv ~ exponential(1.0 / tau_phi_prior);
  to_vector(phi_raw) ~ std_normal();
  tau_sigma ~ exponential(1.0 / tau_sigma_prior);
  to_vector(sigma_raw) ~ std_normal();

  if (has_eta) {
    for (j in 1:2) {
      if (family[j] == 2 || family[j] == 4) {
        if (tv_sigma == 1) {
          eta[j] ~ normal(0, prior_sigma_sd);
        } else {
          real m = negative_infinity();
          for (i in 1:N) {
            for (t in 2:n_time) {
              matrix[2, 2] Phi_T;
              row_vector[2] res;
              int tt = t - 1;
              Phi_T[1, 1] = phi_unit[i, 1] + (tv_phi == 1 ? phi_dev[tt, 1] : 0);
              Phi_T[2, 1] = phi_unit[i, 2] + (tv_phi == 1 ? phi_dev[tt, 2] : 0);
              Phi_T[1, 2] = phi_unit[i, 3] + (tv_phi == 1 ? phi_dev[tt, 3] : 0);
              Phi_T[2, 2] = phi_unit[i, 4] + (tv_phi == 1 ? phi_dev[tt, 4] : 0);
              res = y[i][t] - y[i][t - 1] * Phi_T;
              m = fmax(m, -skew_direction[j] * res[j]);
            }
          }
          real lb = fmax(m, 0);
          if (family[j] == 2) {
            sigma_exp_loc[j] = lb + exp(eta[j]) + tiny;
            rate_exp_loc[j] = 1.0 / sigma_exp_loc[j];
            target += lognormal_lpdf(sigma_exp_loc[j] | 0, prior_sigma_sd) + eta[j];
          } else {
            mean_gam_loc[j] = lb + exp(eta[j]) + tiny;
            rate_gam_loc[j] = shape_gam[j] / mean_gam_loc[j];
            target += lognormal_lpdf(mean_gam_loc[j] | 0, prior_sigma_sd) + eta[j];
          }
        }
      } else {
        eta[j] ~ std_normal();
      }
    }
  }

  if (grainsize > 0) {
    target += reduce_sum(
      multilevel_tv_mixed_partial_sum_lpmf, unit_idx, grainsize,
      n_time, y, phi_unit, tv_phi, phi_dev, family, skew_direction,
      tv_sigma, sigma_dev, barrier_k,
      sigma_eps, eta, sigma_exp_loc, rate_exp_loc,
      xi, omega, delta, alpha, mean_gam_loc, shape_gam, rate_gam_loc, rho
    );
  } else {
    target += multilevel_tv_mixed_partial_sum_lpmf(
      unit_idx | 1, N,
      n_time, y, phi_unit, tv_phi, phi_dev, family, skew_direction,
      tv_sigma, sigma_dev, barrier_k,
      sigma_eps, eta, sigma_exp_loc, rate_exp_loc,
      xi, omega, delta, alpha, mean_gam_loc, shape_gam, rate_gam_loc, rho
    );
  }
}

generated quantities {
  array[N] matrix[2, 2] Phi;
  vector[has_exp ? 2 : 0] sigma_exp = rep_vector(0, has_exp ? 2 : 0);
  vector[has_gam ? 2 : 0] sigma_gam = rep_vector(0, has_gam ? 2 : 0);
  matrix[n_phi, 4] phi_t;
  array[N] matrix[n_phi, 4] phi_unit_t;
  matrix[n_sig, 2] sigma_t;
  matrix[N, tv_phi ? n_time_eff : 1] spectral_radius;
  int<lower=0> n_nonstationary = 0;
  matrix[N, n_time_eff] log_lik;

  {
    vector[2] sigma_exp_loc = rep_vector(1, 2);
    vector[2] rate_exp_loc = rep_vector(1, 2);
    vector[2] mean_gam_loc = rep_vector(1, 2);
    vector[2] rate_gam_loc = rep_vector(1, 2);
    real tiny = 1e-9;

    for (j in 1:2) {
      if (family[j] == 2 || family[j] == 4) {
        if (tv_sigma == 1) {
          real m_base = exp(eta[j]);
          if (family[j] == 2) {
            sigma_exp[j] = m_base;
          } else {
            sigma_gam[j] = m_base / sqrt(shape_gam[j]);
          }
        } else {
          real m = negative_infinity();
          for (i in 1:N) {
            for (t in 2:n_time) {
              int tt = t - 1;
              matrix[2, 2] Phi_T;
              row_vector[2] res;
              Phi_T[1, 1] = phi_unit[i, 1] + (tv_phi == 1 ? phi_dev[tt, 1] : 0);
              Phi_T[2, 1] = phi_unit[i, 2] + (tv_phi == 1 ? phi_dev[tt, 2] : 0);
              Phi_T[1, 2] = phi_unit[i, 3] + (tv_phi == 1 ? phi_dev[tt, 3] : 0);
              Phi_T[2, 2] = phi_unit[i, 4] + (tv_phi == 1 ? phi_dev[tt, 4] : 0);
              res = y[i][t] - y[i][t - 1] * Phi_T;
              m = fmax(m, -skew_direction[j] * res[j]);
            }
          }
          real lb = fmax(m, 0);
          if (family[j] == 2) {
            sigma_exp_loc[j] = lb + exp(eta[j]) + tiny;
            rate_exp_loc[j] = 1.0 / sigma_exp_loc[j];
            sigma_exp[j] = sigma_exp_loc[j];
          } else {
            mean_gam_loc[j] = lb + exp(eta[j]) + tiny;
            rate_gam_loc[j] = shape_gam[j] / mean_gam_loc[j];
            sigma_gam[j] = mean_gam_loc[j] / sqrt(shape_gam[j]);
          }
        }
      }
    }

    for (i in 1:N) {
      Phi[i][1, 1] = phi_unit[i, 1];
      Phi[i][1, 2] = phi_unit[i, 2];
      Phi[i][2, 1] = phi_unit[i, 3];
      Phi[i][2, 2] = phi_unit[i, 4];
    }

    if (tv_phi == 1) {
      for (t in 1:n_time_eff) {
        phi_t[t, 1] = phi_bar[1] + phi_dev[t, 1];
        phi_t[t, 2] = phi_bar[2] + phi_dev[t, 2];
        phi_t[t, 3] = phi_bar[3] + phi_dev[t, 3];
        phi_t[t, 4] = phi_bar[4] + phi_dev[t, 4];
        for (i in 1:N) {
          for (k in 1:4) phi_unit_t[i][t, k] = phi_unit[i, k] + phi_dev[t, k];
        }
      }
    }

    if (tv_sigma == 1) {
      for (j in 1:2) {
        for (t in 1:n_time_eff) {
          if (family[j] == 1) {
            sigma_t[t, j] = sigma_eps[j] * exp(sigma_dev[t, j]);
          } else if (family[j] == 3) {
            sigma_t[t, j] = omega[j] * exp(sigma_dev[t, j]) *
              sqrt(1 - 2 * square(delta[j]) / pi());
          } else if (family[j] == 2) {
            sigma_t[t, j] = exp(eta[j] + sigma_dev[t, j]);
          } else {
            sigma_t[t, j] = exp(eta[j] + sigma_dev[t, j]) / sqrt(shape_gam[j]);
          }
        }
      }
    }

    for (i in 1:N) {
      int sr_len = tv_phi ? n_time_eff : 1;
      int unit_nonstationary = 0;
      for (s in 1:sr_len) {
        int tt = tv_phi ? s : 1;
        real p11 = phi_unit[i, 1] + (tv_phi == 1 ? phi_dev[tt, 1] : 0);
        real p12 = phi_unit[i, 2] + (tv_phi == 1 ? phi_dev[tt, 2] : 0);
        real p21 = phi_unit[i, 3] + (tv_phi == 1 ? phi_dev[tt, 3] : 0);
        real p22 = phi_unit[i, 4] + (tv_phi == 1 ? phi_dev[tt, 4] : 0);
        spectral_radius[i, s] = spectral_radius_2x2(p11, p12, p21, p22);
        if (spectral_radius[i, s] >= 1.0) unit_nonstationary = 1;
      }
      n_nonstationary += unit_nonstationary;
    }

    for (i in 1:N) {
      for (t in 2:n_time) {
        int tt = t - 1;
        matrix[2, 2] Phi_T;
        row_vector[2] res;
        vector[2] u;
        Phi_T[1, 1] = phi_unit[i, 1] + (tv_phi == 1 ? phi_dev[tt, 1] : 0);
        Phi_T[2, 1] = phi_unit[i, 2] + (tv_phi == 1 ? phi_dev[tt, 2] : 0);
        Phi_T[1, 2] = phi_unit[i, 3] + (tv_phi == 1 ? phi_dev[tt, 3] : 0);
        Phi_T[2, 2] = phi_unit[i, 4] + (tv_phi == 1 ? phi_dev[tt, 4] : 0);
        res = y[i][t] - y[i][t - 1] * Phi_T;
        log_lik[i, tt] = 0;
        for (j in 1:2) {
          vector[2] m_eval = margin_tv_eval(
            res[j], j, family[j], skew_direction[j],
            tv_sigma, sigma_dev, tt, barrier_k,
            sigma_eps, eta, sigma_exp_loc, rate_exp_loc,
            xi, omega, delta, alpha, mean_gam_loc, shape_gam, rate_gam_loc
          );
          log_lik[i, tt] += m_eval[1];
          u[j] = m_eval[2];
        }
        log_lik[i, tt] += gaussian_copula_uv_lpdf(u | rho);
      }
    }
  }
}
