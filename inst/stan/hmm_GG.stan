// HMM Copula VAR(1) Model with Homogeneous Gamma Margins (shared scalar shape_gam)

functions {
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
  vector[D] skew_direction;

  real<lower=0> sigma_mu_prior;
  real<lower=0> sigma_phi_prior;
  real<lower=0> kappa;
  real<lower=0> alpha_off;
  real<lower=0> z_rho_prior_sd;
}

transformed data {
  int n_time_eff = n_time - 1;
  array[2] int gamma_fams = {4, 4};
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
  vector[D] eta;
  real<lower=0> shape_gam;
  ordered[K] z_rho;
  simplex[K] pi0;
  array[K] simplex[K] A;
}

transformed parameters {
  vector[K] rho_state;
  matrix[n_time_eff, D] eps;
  matrix[n_time_eff, K] obs_ll;
  matrix[K, K] log_A;
  vector[K] log_pi0;
  matrix[n_time_eff, K] log_alpha;
  vector[D] mean_gam;

  for (k in 1:K) rho_state[k] = tanh(z_rho[k]);
  for (j in 1:K) {
    log_pi0[j] = log(pi0[j]);
    for (k in 1:K) log_A[j, k] = log(A[j][k]);
  }

  eps = compute_var_residuals(Y, mu, Phi, n_time_eff, D);

  {
    vector[D] rate_gam;
    for (i in 1:D) {
      real lb = shifted_support_lb(eps[, i], skew_direction[i], n_time_eff);
      mean_gam[i] = lb + exp(eta[i]) + 1e-9;
      rate_gam[i] = shape_gam / mean_gam[i];
    }

    for (t in 1:n_time_eff) {
      real marginal_ll = 0;
      vector[2] u_vec;
      for (i in 1:D) {
        vector[2] m_eval = gamma_shared_eval(
          eps[t, i], skew_direction[i], mean_gam[i], shape_gam, rate_gam[i]
        );
        marginal_ll += m_eval[1];
        u_vec[i] = m_eval[2];
      }
      for (k in 1:K) {
        obs_ll[t, k] = marginal_ll + gaussian_copula_uv_lpdf(u_vec | rho_state[k]);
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
  shape_gam ~ lognormal(log(1), 0.5);

  for (i in 1:D) {
    target += lognormal_lpdf(mean_gam[i] | 0, 0.5) + eta[i];
  }

  target += log_sum_exp(to_vector(log_alpha[n_time_eff, ]));
}

generated quantities {
  matrix[n_time_eff, K] gamma;
  array[n_time_eff] int viterbi_state;
  vector[n_time_eff] rho_hmm;
  vector[n_time_eff] log_lik;
  matrix[n_time_eff, D] eps_rep;
  vector[D] sigma_gam = mean_gam * inv_sqrt(shape_gam);

  gamma = hmm_state_posteriors(log_alpha, obs_ll, log_A, n_time_eff, K);
  viterbi_state = hmm_viterbi(obs_ll, log_A, log_pi0, n_time_eff, K);
  rho_hmm = hmm_rho_average(gamma, rho_state, n_time_eff, K);
  log_lik = hmm_log_lik(log_alpha, n_time_eff, K);

  {
    vector[0] empty_vec;
    for (t in 1:n_time_eff) {
      vector[K] gt = to_vector(gamma[t, ]);
      int k_rep = categorical_rng(gt * inv(sum(gt)));
      eps_rep[t, ] = gaussian_copula_const_eps_rep_rng(
        rho_state[k_rep], D, gamma_fams, skew_direction,
        empty_vec, empty_vec, empty_vec
      );
    }
  }
}
