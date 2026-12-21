// Full Markov-Switching Gaussian-Copula VAR(1) Engine
// State-specific copula correlation plus optional regime-switching intercepts,
// masked VAR(1) coefficients, residual scales, and per-state margin families.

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

  array[K, D] int<lower=1, upper=4> family;
  array[K, D] int<lower=-1, upper=1> skew_direction;

  int<lower=0, upper=1> switch_mu;
  int<lower=0, upper=1> switch_phi;
  array[4] int<lower=0, upper=1> phi_switch_mask;
  int<lower=0, upper=1> switch_margins;

  real<lower=0> sigma_mu_prior;
  real<lower=0> sigma_phi_prior;
  real<lower=0> prior_phi_dev_sd;
  real<lower=0> sigma_eps_prior;
  real<lower=0> kappa;
  real<lower=0> alpha_off;
  real<lower=0> z_rho_prior_sd;
}

transformed data {
  int n_time_eff = n_time - 1;
  int Mu_K  = switch_mu ? K : 1;
  int Mrg_K = switch_margins ? K : 1;
  array[K] vector[K] dirichlet_prior;
  for (k in 1:K) {
    for (j in 1:K) {
      dirichlet_prior[k][j] = (k == j) ? kappa : alpha_off;
    }
  }
}

parameters {
  array[Mu_K] vector[D] mu;

  matrix[D, D] Phi_base;
  array[switch_phi ? K : 0] matrix[D, D] Phi_dev;

  ordered[K] z_rho;
  simplex[K] pi0;
  array[K] simplex[K] A;

  array[Mrg_K] vector<lower=0.01>[D] sigma_eps;
  array[Mrg_K] vector[D] eta;
  array[Mrg_K] vector<lower=0>[D] omega;
  array[Mrg_K] vector<lower=-1, upper=1>[D] delta;
  array[Mrg_K] vector<lower=0>[D] shape_gam;
}

transformed parameters {
  vector[K] rho_state;
  matrix[K, K] log_A;
  vector[K] log_pi0;
  matrix[n_time_eff, K] obs_ll;
  matrix[n_time_eff, K] log_alpha;

  array[K] vector[D] mu_eff;
  array[K] matrix[D, D] Phi_eff;
  array[K] matrix[n_time_eff, D] eps_k;

  array[Mrg_K] vector[D] sigma_exp = rep_array(rep_vector(0, D), Mrg_K);
  array[Mrg_K] vector[D] rate_exp  = rep_array(rep_vector(1, D), Mrg_K);
  array[Mrg_K] vector[D] mean_gam  = rep_array(rep_vector(0, D), Mrg_K);
  array[Mrg_K] vector[D] rate_gam  = rep_array(rep_vector(1, D), Mrg_K);
  array[Mrg_K] vector[D] sigma_gam = rep_array(rep_vector(0, D), Mrg_K);
  array[Mrg_K] vector[D] sn_alpha;
  array[Mrg_K] vector[D] sn_xi;

  for (k in 1:K) rho_state[k] = tanh(z_rho[k]);
  for (j in 1:K) {
    log_pi0[j] = log(pi0[j]);
    for (k in 1:K) log_A[j, k] = log(A[j][k]);
  }

  for (k in 1:K) {
    mu_eff[k] = mu[switch_mu ? k : 1];
    matrix[D, D] P = Phi_base;
    if (switch_phi == 1) {
      if (phi_switch_mask[1] == 1) P[1, 1] += Phi_dev[k][1, 1];
      if (phi_switch_mask[2] == 1) P[1, 2] += Phi_dev[k][1, 2];
      if (phi_switch_mask[3] == 1) P[2, 1] += Phi_dev[k][2, 1];
      if (phi_switch_mask[4] == 1) P[2, 2] += Phi_dev[k][2, 2];
    }
    Phi_eff[k] = P;
    eps_k[k] = compute_var_residuals(Y, mu_eff[k], Phi_eff[k], n_time_eff, D);
  }

  for (m in 1:Mrg_K) {
    sn_alpha[m] = sn_alpha_vec(delta[m]);
    sn_xi[m] = sn_xi_vec(omega[m], delta[m]);
    for (d in 1:D) {
      int fam = family[m, d];
      if (fam == 2 || fam == 4) {
        real lb = shifted_support_lb(eps_k[m][, d], skew_direction[m, d], n_time_eff);
        if (fam == 2) {
          sigma_exp[m][d] = lb + exp(eta[m][d]) + 1e-9;
          rate_exp[m][d] = 1.0 / sigma_exp[m][d];
        } else {
          mean_gam[m][d] = lb + exp(eta[m][d]) + 1e-9;
          rate_gam[m][d] = shape_gam[m][d] / mean_gam[m][d];
          sigma_gam[m][d] = mean_gam[m][d] / sqrt(shape_gam[m][d]);
        }
      }
    }
  }

  for (k in 1:K) {
    int mk = switch_margins ? k : 1;
    for (t in 1:n_time_eff) {
      real marginal_ll = 0;
      vector[2] u_vec;
      for (d in 1:D) {
        vector[2] m_eval = margin_const_eval(
          eps_k[k][t, d], d, family[k, d], skew_direction[k, d],
          sigma_eps[mk], sigma_exp[mk], rate_exp[mk],
          sn_xi[mk], omega[mk], sn_alpha[mk],
          mean_gam[mk], shape_gam[mk], rate_gam[mk]
        );
        marginal_ll += m_eval[1];
        u_vec[d] = m_eval[2];
      }
      obs_ll[t, k] = marginal_ll + gaussian_copula_uv_lpdf(u_vec | rho_state[k]);
    }
  }

  log_alpha = hmm_forward(obs_ll, log_A, log_pi0, n_time_eff, K);
}

model {
  for (i in 1:Mu_K) mu[i] ~ normal(0, sigma_mu_prior);
  to_vector(Phi_base) ~ normal(0, sigma_phi_prior);
  for (i in 1:size(Phi_dev)) to_vector(Phi_dev[i]) ~ normal(0, prior_phi_dev_sd);

  z_rho ~ normal(0, z_rho_prior_sd);
  pi0 ~ dirichlet(rep_vector(1.0, K));
  for (k in 1:K) A[k] ~ dirichlet(dirichlet_prior[k]);

  for (m in 1:Mrg_K) {
    sigma_eps[m] ~ exponential(1.0 / sigma_eps_prior);
    omega[m] ~ normal(0, 1);
    delta[m] ~ normal(0, 0.5);
    shape_gam[m] ~ lognormal(log(1), 0.5);
  }

  for (m in 1:Mrg_K) {
    for (d in 1:D) {
      int fam = family[m, d];
      if (fam == 2) {
        target += lognormal_lpdf(sigma_exp[m][d] | 0, 0.5) + eta[m][d];
      } else if (fam == 4) {
        target += lognormal_lpdf(mean_gam[m][d] | 0, 0.5) + eta[m][d];
      } else {
        eta[m][d] ~ std_normal();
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

  for (t in 1:n_time_eff) {
    vector[K] gt = to_vector(gamma[t, ]);
    int k = categorical_rng(gt * inv(sum(gt)));
    int mk = switch_margins ? k : 1;
    vector[D] skew_k;
    for (d in 1:D) skew_k[d] = skew_direction[k, d];
    eps_rep[t, ] = gaussian_copula_const_eps_rep_rng(
      rho_state[k], D, family[k], skew_k,
      sigma_eps[mk], sigma_exp[mk], rate_exp[mk]
    );
  }
}
