// Soft-barrier helpers for time-varying scales of the shifted exponential /
// gamma margins. The shifted variate x = scale + skew * eps has a hard
// support boundary at 0 that, with a time-varying scale, would couple the
// scale pointwise to the residual. Replacing the affine shift with a softplus
// transform, x = softplus_k(scale + skew * eps), keeps x strictly positive,
// matches the affine shift in the interior (argument >> 0), and rounds the
// boundary smoothly so the residual has unbounded support and the scale can
// vary freely. k controls sharpness (k -> infinity recovers the hard ReLU
// boundary).

// softplus_k(a) = log(1 + exp(k a)) / k  (numerically stable via log1p_exp)
real softplus_k(real a, real k) {
  return log1p_exp(k * a) / k;
}

// Inverse, defined for y > 0: a such that softplus_k(a) = y.
real inv_softplus_k(real y, real k) {
  return log_diff_exp(k * y, 0) / k;
}

// log of the transform Jacobian |d softplus_k(a)/da| = inv_logit(k a)
real log_softplus_k_jac(real a, real k) {
  return log_inv_logit(k * a);
}

// Time-varying-scale marginal log-density ([1]) and PIT uniform ([2]).
// Delegates to margin_const_eval() when tv_sigma == 0; applies multiplicative
// log-scale deviations (normal / skew-normal) or the softplus_k barrier
// transform (exponential / gamma) when tv_sigma == 1.
vector margin_tv_eval(real res, int d, int fam, real skew_dir,
                      int tv_sigma, matrix sigma_dev, int tt, real barrier_k,
                      vector s_norm, vector eta,
                      vector sigma_exp, vector rate_exp,
                      vector xi, vector omega, vector delta, vector alpha,
                      vector mean_gam, vector shape_gam, vector rate_gam) {
  if (tv_sigma == 0) {
    return margin_const_eval(
      res, d, fam, skew_dir, s_norm,
      sigma_exp, rate_exp, xi, omega, alpha,
      mean_gam, shape_gam, rate_gam
    );
  }
  vector[2] out;
  real dev = sigma_dev[tt, d];
  if (fam == 1) {
    real s_t = s_norm[d] * exp(dev);
    out[1] = normal_lpdf(res | 0, s_t);
    out[2] = Phi(res / s_t);
  } else if (fam == 2) {
    real m_t = exp(eta[d] + dev);
    real arg = m_t + skew_dir * res;
    real x_shifted = softplus_k(arg, barrier_k);
    out[1] = exponential_lpdf(x_shifted | 1.0 / m_t)
             + log_softplus_k_jac(arg, barrier_k);
    out[2] = exponential_cdf(x_shifted | 1.0 / m_t);
    if (skew_dir < 0) out[2] = 1.0 - out[2];
  } else if (fam == 3) {
    real omega_t = omega[d] * exp(dev);
    real xi_t = -omega_t * (delta[d] * sqrt(2.0 / pi()));
    out[1] = skew_normal_lpdf(res | xi_t, omega_t, alpha[d]);
    out[2] = skew_normal_cdf(res | xi_t, omega_t, alpha[d]);
  } else {
    real m_t = exp(eta[d] + dev);
    real arg = m_t + skew_dir * res;
    real x_shifted = softplus_k(arg, barrier_k);
    out[1] = gamma_lpdf(x_shifted | shape_gam[d], shape_gam[d] / m_t)
             + log_softplus_k_jac(arg, barrier_k);
    out[2] = gamma_cdf(x_shifted | shape_gam[d], shape_gam[d] / m_t);
    if (skew_dir < 0) out[2] = 1.0 - out[2];
  }
  return out;
}

// Replicated bivariate residual row from a Gaussian copula draw under optional tv_sigma.
row_vector gaussian_copula_tv_eps_rep_rng(real rho_t, int D,
                                          array[] int family,
                                          vector skew_direction,
                                          int tv_sigma, matrix sigma_dev, int tt,
                                          real barrier_k,
                                          vector s_norm, vector eta,
                                          vector sigma_exp, vector rate_exp) {
  if (tv_sigma == 0) {
    return gaussian_copula_const_eps_rep_rng(
      rho_t, D, family, skew_direction, s_norm, sigma_exp, rate_exp
    );
  }
  row_vector[D] rep_row;
  real z1 = std_normal_rng();
  real z2 = rho_t * z1 + sqrt(1 - square(rho_t)) * std_normal_rng();
  array[2] real z_rep = {z1, z2};
  for (i in 1:D) {
    if (family[i] == 1) {
      rep_row[i] = z_rep[i] * (s_norm[i] * exp(sigma_dev[tt, i]));
    } else if (family[i] == 2) {
      real u_i = Phi(z_rep[i]);
      real u_eff = skew_direction[i] < 0 ? 1 - u_i : u_i;
      u_eff = fmax(1e-9, fmin(1 - 1e-9, u_eff));
      real m_t = exp(eta[i] + sigma_dev[tt, i]);
      real x_shifted = fmax(-log1m(u_eff) * m_t, 1e-12);
      real arg = inv_softplus_k(x_shifted, barrier_k);
      rep_row[i] = skew_direction[i] * (arg - m_t);
    } else {
      rep_row[i] = z_rep[i];
    }
  }
  return rep_row;
}
