// Unified Multilevel Gaussian-Copula VAR(1) Engine
// Serves homogeneous normal (sigma), homogeneous exponential, skew-normal,
// gamma, and mixed per-variable margins with unit-specific Phi_i and global rho.

functions {
#include functions/gaussian_copula.stan
#include functions/gaussian_copula_uv.stan
#include functions/var_residuals.stan
#include functions/margins.stan

  real multilevel_mixed_partial_sum_lpmf(
    array[] int slice_idx, int start, int end,
    int n_time,
    array[] matrix y,
    array[] matrix Phi_T,
    array[] int family,
    vector skew_direction,
    vector s_norm,
    vector sigma_exp_loc,
    vector rate_exp_loc,
    vector xi,
    vector omega,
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
        row_vector[2] res = y[i][t] - y[i][t - 1] * Phi_T[i];
        if (family[1] == 1 && family[2] == 1) {
          lp += normal_lpdf(res[1] | 0, s_norm[1])
                + normal_lpdf(res[2] | 0, s_norm[2])
                + gaussian_copula_z_lpdf(to_vector(res ./ s_norm') | rho);
        } else {
          vector[2] u;
          for (j in 1:2) {
            vector[2] m_eval = margin_const_eval(
              res[j], j, family[j], skew_direction[j],
              s_norm, sigma_exp_loc, rate_exp_loc,
              xi, omega, alpha, mean_gam_loc, shape_gam, rate_gam_loc
            );
            lp += m_eval[1];
            u[j] = m_eval[2];
          }
          lp += gaussian_copula_uv_lpdf(u | rho);
        }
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

  real<lower=0> prior_phi_bar_sd;
  real<lower=0> prior_tau_phi_scale;
  real<lower=0> prior_sigma_sd;
  real<lower=0> prior_rho_sd;
  int<lower=0, upper=1> normal_uses_sigma;
  int<lower=0> grainsize;
}

transformed data {
  array[N] int unit_idx = linspaced_int_array(N, 1, N);
  int n_time_eff = n_time - 1;
  int has_norm = (family[1] == 1 || family[2] == 1);
  int has_exp  = (family[1] == 2 || family[2] == 2);
  int has_sn   = (family[1] == 3 || family[2] == 3);
  int has_gam  = (family[1] == 4 || family[2] == 4);
  int has_eta  = (has_exp || has_gam);
  int use_sigma = (has_norm && normal_uses_sigma == 1);
  int use_sigma_eps = (has_norm && normal_uses_sigma == 0);
}

parameters {
  vector[4] phi_bar;
  vector<lower=0>[4] tau_phi;
  matrix[N, 4] z_phi;
  real<lower=-1, upper=1> rho;

  vector<lower=0>[use_sigma ? 2 : 0] sigma;
  vector<lower=0.01>[use_sigma_eps ? 2 : 0] sigma_eps;
  vector[has_eta ? 2 : 0] eta;
  vector<lower=0>[has_sn ? 2 : 0] omega;
  vector<lower=-1, upper=1>[has_sn ? 2 : 0] delta;
  vector<lower=0>[has_gam ? 2 : 0] shape_gam;
}

transformed parameters {
  matrix[N, 4] phi_unit;
  array[N] matrix[2, 2] Phi_T;
  vector[has_sn ? 2 : 0] alpha = sn_alpha_vec(delta);
  vector[has_sn ? 2 : 0] xi = sn_xi_vec(omega, delta);

  for (i in 1:N) {
    for (k in 1:4) phi_unit[i, k] = phi_bar[k] + tau_phi[k] * z_phi[i, k];
    Phi_T[i][1, 1] = phi_unit[i, 1];
    Phi_T[i][2, 1] = phi_unit[i, 2];
    Phi_T[i][1, 2] = phi_unit[i, 3];
    Phi_T[i][2, 2] = phi_unit[i, 4];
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

  phi_bar ~ normal(0, prior_phi_bar_sd);
  tau_phi ~ student_t(3, 0, prior_tau_phi_scale);
  to_vector(z_phi) ~ std_normal();
  rho ~ normal(0, prior_rho_sd);

  sigma ~ normal(0, prior_sigma_sd);
  sigma_eps ~ normal(0, prior_sigma_sd);
  omega ~ normal(0, 1);
  delta ~ normal(0, 0.5);
  shape_gam ~ lognormal(log(1), 0.5);

  if (has_eta) {
    for (j in 1:2) {
      if (family[j] == 2 || family[j] == 4) {
        real m = negative_infinity();
        for (i in 1:N) {
          for (t in 2:n_time) {
            row_vector[2] res = y[i][t] - y[i][t - 1] * Phi_T[i];
            m = fmax(m, -skew_direction[j] * res[j]);
          }
        }
        real lb = fmax(m, 0);
        if (family[j] == 2) {
          sigma_exp_loc[j] = lb + exp(eta[j]) + 1e-9;
          rate_exp_loc[j] = 1.0 / sigma_exp_loc[j];
          target += lognormal_lpdf(sigma_exp_loc[j] | 0, prior_sigma_sd) + eta[j];
        } else {
          mean_gam_loc[j] = lb + exp(eta[j]) + 1e-9;
          rate_gam_loc[j] = shape_gam[j] / mean_gam_loc[j];
          target += lognormal_lpdf(mean_gam_loc[j] | 0, prior_sigma_sd) + eta[j];
        }
      } else {
        eta[j] ~ std_normal();
      }
    }
  }

  if (grainsize > 0) {
    target += reduce_sum(
      multilevel_mixed_partial_sum_lpmf, unit_idx, grainsize,
      n_time, y, Phi_T, family, skew_direction,
      s_norm, sigma_exp_loc, rate_exp_loc,
      xi, omega, alpha, mean_gam_loc, shape_gam, rate_gam_loc, rho
    );
  } else {
    target += multilevel_mixed_partial_sum_lpmf(
      unit_idx | 1, N,
      n_time, y, Phi_T, family, skew_direction,
      s_norm, sigma_exp_loc, rate_exp_loc,
      xi, omega, alpha, mean_gam_loc, shape_gam, rate_gam_loc, rho
    );
  }
}

generated quantities {
  array[N] matrix[2, 2] Phi;
  vector[N] spectral_radius;
  int<lower=0> n_nonstationary = 0;
  matrix[N, n_time_eff] log_lik;
  vector[has_exp ? 2 : 0] sigma_exp = rep_vector(0, has_exp ? 2 : 0);
  vector[has_gam ? 2 : 0] sigma_gam = rep_vector(0, has_gam ? 2 : 0);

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

    for (j in 1:2) {
      if (family[j] == 2 || family[j] == 4) {
        real m = negative_infinity();
        for (i in 1:N) {
          for (t in 2:n_time) {
            row_vector[2] res = y[i][t] - y[i][t - 1] * Phi_T[i];
            m = fmax(m, -skew_direction[j] * res[j]);
          }
        }
        real lb = fmax(m, 0);
        if (family[j] == 2) {
          sigma_exp_loc[j] = lb + exp(eta[j]) + 1e-9;
          rate_exp_loc[j] = 1.0 / sigma_exp_loc[j];
          sigma_exp[j] = sigma_exp_loc[j];
        } else {
          mean_gam_loc[j] = lb + exp(eta[j]) + 1e-9;
          rate_gam_loc[j] = shape_gam[j] / mean_gam_loc[j];
          sigma_gam[j] = mean_gam_loc[j] / sqrt(shape_gam[j]);
        }
      }
    }

    for (i in 1:N) {
      Phi[i] = Phi_T[i]';
      spectral_radius[i] = spectral_radius_2x2(
        Phi[i][1, 1], Phi[i][1, 2], Phi[i][2, 1], Phi[i][2, 2]
      );
      if (spectral_radius[i] >= 1.0) n_nonstationary += 1;

      for (t in 2:n_time) {
        row_vector[2] res = y[i][t] - y[i][t - 1] * Phi_T[i];
        vector[2] u;
        log_lik[i, t - 1] = 0;
        for (j in 1:2) {
          vector[2] m_eval = margin_const_eval(
            res[j], j, family[j], skew_direction[j],
            s_norm, sigma_exp_loc, rate_exp_loc,
            xi, omega, alpha, mean_gam_loc, shape_gam, rate_gam_loc
          );
          log_lik[i, t - 1] += m_eval[1];
          u[j] = m_eval[2];
        }
        if (family[1] == 1 && family[2] == 1) {
          log_lik[i, t - 1] += gaussian_copula_z_lpdf(to_vector(res ./ s_norm') | rho);
        } else {
          log_lik[i, t - 1] += gaussian_copula_uv_lpdf(u | rho);
        }
      }
    }
  }
}
