// Shared marginal distribution helpers across all copula-VAR engines.
// Family codes: 1 = normal, 2 = exponential, 3 = skew_normal, 4 = gamma.

// Shifted-positive support bound max(0, max_t(-skew_dir * eps_col[t])).
real shifted_support_lb(vector eps_col, real skew_dir, int n) {
  real m = -skew_dir * eps_col[1];
  for (t in 2:n) {
    m = fmax(m, -skew_dir * eps_col[t]);
  }
  return fmax(m, 0);
}

// Skew-normal CP -> DP shape and location transforms (safe on zero-length vectors).
vector sn_alpha_vec(vector delta) {
  return delta ./ sqrt(1 - square(delta));
}

vector sn_xi_vec(vector omega, vector delta) {
  return -omega .* (delta * sqrt(2.0 / pi()));
}

// Constant-scale per-dimension marginal log-density ([1]) and PIT uniform ([2]).
// Inactive-family parameter vectors may have length 0: each vector is indexed
// only inside its matching family branch.
vector margin_const_eval(real res, int d, int fam, real skew_dir,
                         vector s_norm,
                         vector sigma_exp, vector rate_exp,
                         vector xi, vector omega, vector alpha,
                         vector mean_gam, vector shape_gam, vector rate_gam) {
  vector[2] out;
  if (fam == 1) {
    out[1] = normal_lpdf(res | 0, s_norm[d]);
    out[2] = Phi(res / s_norm[d]);
  } else if (fam == 2) {
    real x_shifted = sigma_exp[d] + skew_dir * res;
    out[1] = exponential_lpdf(x_shifted | rate_exp[d]);
    out[2] = exponential_cdf(x_shifted | rate_exp[d]);
    if (skew_dir < 0) out[2] = 1.0 - out[2];
  } else if (fam == 3) {
    out[1] = skew_normal_lpdf(res | xi[d], omega[d], alpha[d]);
    out[2] = skew_normal_cdf(res | xi[d], omega[d], alpha[d]);
  } else {
    real x_shifted = mean_gam[d] + skew_dir * res;
    out[1] = gamma_lpdf(x_shifted | shape_gam[d], rate_gam[d]);
    out[2] = gamma_cdf(x_shifted | shape_gam[d], rate_gam[d]);
    if (skew_dir < 0) out[2] = 1.0 - out[2];
  }
  return out;
}

// Homogeneous shared-scalar-shape Gamma marginal log-density ([1]) and PIT ([2]).
vector gamma_shared_eval(real res, real skew_dir, real mean_gam_d,
                         real shape_gam, real rate_gam_d) {
  vector[2] out;
  real x_shifted = mean_gam_d + skew_dir * res;
  out[1] = gamma_lpdf(x_shifted | shape_gam, rate_gam_d);
  out[2] = gamma_cdf(x_shifted | shape_gam, rate_gam_d);
  if (skew_dir < 0) out[2] = 1.0 - out[2];
  return out;
}

// Replicated bivariate residual row from a constant-scale Gaussian copula draw.
// Normal and exponential dimensions return observed-scale residuals; skew-normal
// and gamma dimensions return copula-level z-scores (guarded by plot_ppc()).
row_vector gaussian_copula_const_eps_rep_rng(real rho_t, int D,
                                             array[] int family,
                                             vector skew_direction,
                                             vector s_norm,
                                             vector sigma_exp,
                                             vector rate_exp) {
  row_vector[D] rep_row;
  real z1 = std_normal_rng();
  real z2 = rho_t * z1 + sqrt(1 - square(rho_t)) * std_normal_rng();
  array[2] real z_rep = {z1, z2};
  for (i in 1:D) {
    if (family[i] == 1) {
      rep_row[i] = z_rep[i] * s_norm[i];
    } else if (family[i] == 2) {
      real u_i = Phi(z_rep[i]);
      real u_eff = skew_direction[i] < 0 ? 1 - u_i : u_i;
      u_eff = fmax(1e-9, fmin(1 - 1e-9, u_eff));
      rep_row[i] = skew_direction[i] * (-log1m(u_eff) / rate_exp[i] - sigma_exp[i]);
    } else {
      rep_row[i] = z_rep[i];
    }
  }
  return rep_row;
}

// Replicated bivariate residual row from a Clayton copula draw at theta.
row_vector clayton_copula_eps_rep_rng(real theta, int D,
                                      array[] int family,
                                      vector skew_direction,
                                      vector s_norm,
                                      vector sigma_exp,
                                      vector rate_exp) {
  row_vector[D] rep_row;
  real u1 = uniform_rng(0, 1);
  real q = uniform_rng(0, 1);
  real u2 = pow(1 + pow(u1, -theta) * (pow(q, -theta / (1 + theta)) - 1), -1 / theta);
  array[2] real u_rep = {u1, u2};
  for (i in 1:D) {
    real ui = fmax(1e-9, fmin(1 - 1e-9, u_rep[i]));
    if (family[i] == 1) {
      rep_row[i] = inv_Phi(ui) * s_norm[i];
    } else if (family[i] == 2) {
      real u_eff = skew_direction[i] < 0 ? 1 - ui : ui;
      rep_row[i] = skew_direction[i] * (-log1m(u_eff) / rate_exp[i] - sigma_exp[i]);
    } else {
      rep_row[i] = inv_Phi(ui);
    }
  }
  return rep_row;
}
