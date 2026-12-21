// Unified Non-Switching HMM Gaussian-Copula VAR(1) Engine
// Serves homogeneous normal, exponential, skew-normal, and mixed per-variable
// margins with K correlation regimes (homogeneous gamma routes to hmm_GG.stan
// to preserve its shared scalar shape_gam parameter; state-switching VAR/margin
// configurations route to hmm_switching.stan).

functions {
#include functions/gaussian_copula.stan
#include functions/gaussian_copula_uv.stan
#include functions/var_residuals.stan
#include functions/hmm_algorithms.stan
#include functions/margins.stan
}

data {
  int<lower=2> n_time;
  int<lower=2, upper=2> D;
  matrix[n_time, D] Y;
  int<lower=2> K;
  array[D] int<lower=1, upper=4> family;
  vector[D] skew_direction;

  real<lower=0> sigma_mu_prior;
  real<lower=0> sigma_phi_prior;
  real<lower=0> sigma_eps_prior;

  real<lower=0> kappa;
  real<lower=0> alpha_off;
  real<lower=0> z_rho_prior_sd;
  int<lower=0, upper=1> copula_normal_fastpath;
}

transformed data {
  int n_time_eff = n_time - 1;
  int has_norm = (family[1] == 1 || family[2] == 1);
  int has_exp  = (family[1] == 2 || family[2] == 2);
  int has_sn   = (family[1] == 3 || family[2] == 3);
  int has_gam  = (family[1] == 4 || family[2] == 4);
  int has_eta  = (has_exp || has_gam);

  array[K] vector[K] dirichlet_prior;
  for (k in 1:K) {
    for (j in 1:K) {
      dirichlet_prior[k][j] = (k == j) ? kappa : alpha_off;
    }
  }
}

parameters {
  vector[D] mu;
  matrix[D, D] Phi;

  ordered[K] z_rho;
  simplex[K] pi0;
  array[K] simplex[K] A;

  vector<lower=0.01>[has_norm ? D : 0] sigma_eps;
  vector[has_eta ? D : 0] eta;
  vector<lower=0>[has_sn ? D : 0] omega;
  vector<lower=-1, upper=1>[has_sn ? D : 0] delta;
  vector<lower=0>[has_gam ? D : 0] shape_gam;
}

transformed parameters {
  vector[K] rho_state;
  matrix[n_time_eff, D] eps;
  matrix[n_time_eff, K] obs_ll;
  matrix[K, K] log_A;
  vector[K] log_pi0;
  matrix[n_time_eff, K] log_alpha;

  vector[has_exp ? D : 0] sigma_exp = rep_vector(0, has_exp ? D : 0);
  vector[has_gam ? D : 0] sigma_gam = rep_vector(0, has_gam ? D : 0);
  vector[has_gam ? D : 0] mean_gam = rep_vector(0, has_gam ? D : 0);

  for (k in 1:K) rho_state[k] = tanh(z_rho[k]);
  for (j in 1:K) {
    log_pi0[j] = log(pi0[j]);
    for (k in 1:K) log_A[j, k] = log(A[j][k]);
  }

  eps = compute_var_residuals(Y, mu, Phi, n_time_eff, D);

  {
    vector[D] sigma_exp_loc = rep_vector(1, D);
    vector[D] rate_exp_loc = rep_vector(1, D);
    vector[D] mean_gam_loc = rep_vector(1, D);
    vector[D] rate_gam_loc = rep_vector(1, D);
    vector[has_sn ? D : 0] sn_alpha = sn_alpha_vec(delta);
    vector[has_sn ? D : 0] sn_xi = sn_xi_vec(omega, delta);

    for (i in 1:D) {
      if (family[i] == 2 || family[i] == 4) {
        real lb = shifted_support_lb(eps[, i], skew_direction[i], n_time_eff);
        if (family[i] == 2) {
          sigma_exp_loc[i] = lb + exp(eta[i]) + 1e-9;
          rate_exp_loc[i] = 1.0 / sigma_exp_loc[i];
          sigma_exp[i] = sigma_exp_loc[i];
        } else {
          mean_gam_loc[i] = lb + exp(eta[i]) + 1e-9;
          rate_gam_loc[i] = shape_gam[i] / mean_gam_loc[i];
          mean_gam[i] = mean_gam_loc[i];
          sigma_gam[i] = mean_gam_loc[i] / sqrt(shape_gam[i]);
        }
      }
    }

    for (t in 1:n_time_eff) {
      if (copula_normal_fastpath == 1 && family[1] == 1 && family[2] == 1) {
        real marginal_ll = normal_lpdf(eps[t, 1] | 0, sigma_eps[1])
                           + normal_lpdf(eps[t, 2] | 0, sigma_eps[2]);
        vector[2] z_t = to_vector(eps[t, ] ./ sigma_eps');
        for (k in 1:K) {
          obs_ll[t, k] = marginal_ll + gaussian_copula_z_lpdf(z_t | rho_state[k]);
        }
      } else {
        real marginal_ll = 0;
        vector[2] u_vec;
        for (i in 1:D) {
          vector[2] m_eval = margin_const_eval(
            eps[t, i], i, family[i], skew_direction[i],
            sigma_eps, sigma_exp_loc, rate_exp_loc,
            sn_xi, omega, sn_alpha, mean_gam_loc, shape_gam, rate_gam_loc
          );
          marginal_ll += m_eval[1];
          u_vec[i] = m_eval[2];
        }
        for (k in 1:K) {
          obs_ll[t, k] = marginal_ll + gaussian_copula_uv_lpdf(u_vec | rho_state[k]);
        }
      }
    }
  }

  log_alpha = hmm_forward(obs_ll, log_A, log_pi0, n_time_eff, K);
}

model {
  mu ~ normal(0, sigma_mu_prior);
  to_vector(Phi) ~ normal(0, sigma_phi_prior);

  z_rho ~ normal(0, z_rho_prior_sd);
  pi0 ~ dirichlet(rep_vector(1.0, K));
  for (k in 1:K) A[k] ~ dirichlet(dirichlet_prior[k]);

  sigma_eps ~ exponential(1.0 / sigma_eps_prior);
  omega ~ normal(0, 1);
  delta ~ normal(0, 0.5);
  shape_gam ~ lognormal(log(1), 0.5);

  if (has_eta) {
    for (i in 1:D) {
      if (family[i] == 2) {
        target += lognormal_lpdf(sigma_exp[i] | 0, 0.5) + eta[i];
      } else if (family[i] == 4) {
        target += lognormal_lpdf(mean_gam[i] | 0, 0.5) + eta[i];
      } else {
        eta[i] ~ std_normal();
      }
    }
  }

  target += log_sum_exp(to_vector(log_alpha[n_time_eff, ]));
}

generated quantities {
  matrix[n_time_eff, K] gamma;
  array[n_time_eff] int viterbi_state;
  vector[n_time_eff] rho_hmm;
  vector[n_time_eff] log_lik;
  matrix[n_time_eff, D] eps_rep;

  gamma = hmm_state_posteriors(log_alpha, obs_ll, log_A, n_time_eff, K);
  viterbi_state = hmm_viterbi(obs_ll, log_A, log_pi0, n_time_eff, K);
  rho_hmm = hmm_rho_average(gamma, rho_state, n_time_eff, K);
  log_lik = hmm_log_lik(log_alpha, n_time_eff, K);

  {
    vector[D] sigma_exp_loc = rep_vector(1, D);
    vector[D] rate_exp_loc = rep_vector(1, D);
    for (i in 1:D) {
      if (family[i] == 2) {
        sigma_exp_loc[i] = sigma_exp[i];
        rate_exp_loc[i] = 1.0 / sigma_exp[i];
      }
    }

    for (t in 1:n_time_eff) {
      vector[K] gt = to_vector(gamma[t, ]);
      int k_rep = categorical_rng(gt * inv(sum(gt)));
      eps_rep[t, ] = gaussian_copula_const_eps_rep_rng(
        rho_state[k_rep], D, family, skew_direction,
        sigma_eps, sigma_exp_loc, rate_exp_loc
      );
    }
  }
}
