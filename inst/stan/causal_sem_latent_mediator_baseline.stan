// Latent baseline-mediator model with three ordinal probit indicators.

functions {
#include functions/causal_measurement.stan

  real causal_latent_mediator_baseline_partial_sum_lpmf(
    array[] int slice_idx, int start, int end,
    array[] int group,
    array[,] int u,
    vector y,
    vector m,
    vector q2,
    vector latent,
    matrix mu_q,
    matrix sigma_q,
    vector rho_q,
    array[] matrix L_q,
    vector alpha_m,
    matrix B,
    vector alpha_y,
    matrix D,
    vector d,
    vector sigma_m,
    vector sigma_y,
    vector lambda,
    matrix item_sd,
    vector threshold_1,
    vector threshold_2,
    vector threshold_3
  ) {
    real lp = 0;
    int slice_len = end - start + 1;
    for (k in 1:slice_len) {
      int i = slice_idx[k];
      int g = group[i];
      // These marginal densities retain the original joint normal model.
      real factor_mean = mu_q[g, 1] + rho_q[g] * sigma_q[g, 1]
                           / sigma_q[g, 2] * (q2[i] - mu_q[g, 2]);
      real factor_sd = sigma_q[g, 1] * L_q[g][2, 2];
      real m_mean = alpha_m[g] + B[g, 2] * q2[i] + B[g, 1] * factor_mean;
      real m_sd = hypot(sigma_m[g], B[g, 1] * factor_sd);
      real y_mean;
      real y_sd;
      lp += normal_lpdf(q2[i] | mu_q[g, 2], sigma_q[g, 2])
            + normal_lpdf(m[i] | m_mean, m_sd);
      factor_mean += (factor_sd / m_sd) * (B[g, 1] * factor_sd / m_sd)
                       * (m[i] - m_mean);
      factor_sd *= sigma_m[g] / m_sd;
      y_mean = alpha_y[g] + D[g, 2] * q2[i] + d[g] * m[i]
                 + D[g, 1] * factor_mean;
      y_sd = hypot(sigma_y[g], D[g, 1] * factor_sd);
      lp += normal_lpdf(y[i] | y_mean, y_sd)
            + causal_measurement_lpmf(u[i] | latent[i], lambda,
                item_sd[g], threshold_1, threshold_2, threshold_3);
    }
    return lp;
  }
}

data {
  int<lower=1> N;
  int<lower=3, upper=3> J;
  array[N] int<lower=1, upper=2> group;
  array[3] int<lower=3, upper=5> K;
  array[N, 3] int<lower=1, upper=5> u;
  vector[N] y;
  vector[N] z;
  vector[N] m;
  vector[N] q1;
  vector[N] q2;
  real<lower=0> prior_beta_sd;
  real<lower=0> prior_intercept_sd;
  real<lower=0> prior_scale_sd;
  real prior_loading_mean;
  real<lower=0> prior_loading_sd;
  real<lower=0> prior_threshold_sd;
  real<lower=0> prior_item_log_sd;
  real<lower=0> prior_lkj_shape;
  int<lower=0, upper=1> prior_only;
  int<lower=0> grainsize;
}

transformed data {
  array[N] int unit_idx = linspaced_int_array(N, 1, N);
  for (i in 1:N) {
    for (j in 1:3) {
      if (u[i, j] > K[j]) {
        reject("An item response exceeds its number of categories.");
      }
    }
  }
}

parameters {
  real mu_q1_treated;
  vector[2] mu_q2;
  matrix<lower=0>[2, 2] sigma_q;
  array[2] cholesky_factor_corr[2] L_q;
  vector[2] alpha_m;
  matrix[2, 2] B;
  vector[2] alpha_y;
  matrix[2, 2] D;
  vector[2] d;
  vector<lower=0>[2] sigma_m;
  vector<lower=0>[2] sigma_y;
  vector[2] lambda_free;
  ordered[K[1] - 1] threshold_1;
  ordered[K[2] - 1] threshold_2;
  ordered[K[3] - 1] threshold_3;
  vector<lower=0>[3] item_sd_treated;
  vector[N] latent_raw;
}

transformed parameters {
  matrix[2, 2] mu_q;
  vector[2] rho_q;
  vector[3] lambda;
  matrix[2, 3] item_sd;
  vector[N] latent;
  lambda[1] = 1;
  lambda[2:3] = lambda_free;
  item_sd[1] = rep_row_vector(1, 3);
  item_sd[2] = item_sd_treated';
  mu_q[1, 1] = 0;
  mu_q[2, 1] = mu_q1_treated;
  mu_q[, 2] = mu_q2;
  for (g in 1:2) {
    rho_q[g] = L_q[g][2, 1];
  }
  for (i in 1:N) {
    int g = group[i];
    // This conditional form retains the joint normal baseline distribution.
    real conditional_mean = mu_q[g, 1] + rho_q[g] * sigma_q[g, 1]
                            / sigma_q[g, 2] * (q2[i] - mu_q[g, 2]);
    real conditional_sd = sigma_q[g, 1] * L_q[g][2, 2];
    if (prior_only == 0) {
      // Condition the factor on M, then on Y, before the ordinal update.
      real m_mean = alpha_m[g] + B[g, 2] * q2[i] + B[g, 1] * conditional_mean;
      real m_sd = hypot(sigma_m[g], B[g, 1] * conditional_sd);
      real y_mean;
      real y_sd;
      conditional_mean += (conditional_sd / m_sd) * (B[g, 1] * conditional_sd / m_sd)
                          * (m[i] - m_mean);
      conditional_sd *= sigma_m[g] / m_sd;
      y_mean = alpha_y[g] + D[g, 2] * q2[i] + d[g] * m[i]
               + D[g, 1] * conditional_mean;
      y_sd = hypot(sigma_y[g], D[g, 1] * conditional_sd);
      conditional_mean += (conditional_sd / y_sd) * (D[g, 1] * conditional_sd / y_sd)
                          * (y[i] - y_mean);
      conditional_sd *= sigma_y[g] / y_sd;
    }
    latent[i] = conditional_mean + conditional_sd * latent_raw[i];
  }
}

model {
  mu_q1_treated ~ normal(0, prior_intercept_sd);
  mu_q2 ~ normal(0, prior_intercept_sd);
  to_vector(sigma_q) ~ normal(0, prior_scale_sd);
  for (g in 1:2) {
    L_q[g] ~ lkj_corr_cholesky(prior_lkj_shape);
  }
  alpha_m ~ normal(0, prior_intercept_sd);
  to_vector(B) ~ normal(0, prior_beta_sd);
  alpha_y ~ normal(0, prior_intercept_sd);
  to_vector(D) ~ normal(0, prior_beta_sd);
  d ~ normal(0, prior_beta_sd);
  sigma_m ~ normal(0, prior_scale_sd);
  sigma_y ~ normal(0, prior_scale_sd);
  lambda_free ~ normal(prior_loading_mean, prior_loading_sd);
  threshold_1 ~ normal(0, prior_threshold_sd);
  threshold_2 ~ normal(0, prior_threshold_sd);
  threshold_3 ~ normal(0, prior_threshold_sd);
  item_sd_treated ~ lognormal(0, prior_item_log_sd);
  latent_raw ~ std_normal();
  if (prior_only == 0) {
    if (grainsize > 0) {
      target += reduce_sum(
        causal_latent_mediator_baseline_partial_sum_lpmf, unit_idx, grainsize,
        group, u, y, m, q2, latent, mu_q, sigma_q, rho_q, L_q,
        alpha_m, B, alpha_y, D, d, sigma_m, sigma_y,
        lambda, item_sd, threshold_1, threshold_2, threshold_3
      );
    } else {
      target += causal_latent_mediator_baseline_partial_sum_lpmf(
        unit_idx | 1, N,
        group, u, y, m, q2, latent, mu_q, sigma_q, rho_q, L_q,
        alpha_m, B, alpha_y, D, d, sigma_m, sigma_y,
        lambda, item_sd, threshold_1, threshold_2, threshold_3
      );
    }
  }
}

generated quantities {
  vector[N] latent_rep;
  vector[N] y_rep;
  array[N, 3] int u_rep;
  vector[N] m_rep;
  for (i in 1:N) {
    int g = group[i];
    // Prediction keeps Ypre and draws a new Mpre, mediator, and outcome.
    real conditional_mean = mu_q[g, 1] + rho_q[g] * sigma_q[g, 1]
                            / sigma_q[g, 2] * (q2[i] - mu_q[g, 2]);
    real conditional_sd = sigma_q[g, 1] * L_q[g][2, 2];
    latent_rep[i] = normal_rng(conditional_mean, conditional_sd);
    m_rep[i] = normal_rng(alpha_m[g] + B[g, 1] * latent_rep[i]
                           + B[g, 2] * q2[i], sigma_m[g]);
    y_rep[i] = normal_rng(alpha_y[g] + D[g, 1] * latent_rep[i]
                           + D[g, 2] * q2[i] + d[g] * m_rep[i], sigma_y[g]);
    u_rep[i] = causal_measurement_rng(latent_rep[i], lambda, item_sd[g],
                                      threshold_1, threshold_2, threshold_3);
  }
}
