// Gaussian-Gamma EP for multivariate Student-t probabilities.
// Faithful port of ep_tmvt_dual() (sequential EP, rank-one Sherman-Morrison).
#include "epmvt_utils.h"
#include <chrono>
#include <limits>
#include <vector>

using namespace epmvt;

namespace {

inline double log_Gi(double m, double alpha, double b_mi, double s2_mi, double kappa_i) {
  const double c_i = std::sqrt(1.0 + s2_mi);
  return R::pnt((kappa_i / c_i) * std::sqrt(alpha / b_mi), 2.0 * alpha, -m / c_i, 1, 1);
}

inline double log_Psi(double eta, double tau) {
  return 0.5 * (std::log(2.0 * M_PI) - std::log(tau)) + 0.5 * eta * eta / tau;
}

inline double log_gamma_kernel(double a, double b) {
  return R::lgammafn(a) - a * std::log(b);
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List ep_gg_cpp(const arma::mat& Sigma, const arma::vec& u, double df,
                     double eps_frac, bool use_eigen, int max_sweeps,
                     double damping, double tol, double fd_eps, bool relative, bool trace, double tol_logP) {
  using clock = std::chrono::steady_clock;
  const auto t_start = clock::now();
  const auto secs = [](clock::time_point a, clock::time_point b) { return std::chrono::duration<double>(b - a).count(); };
  const arma::uword m = u.n_elem;
  Dual dual = build_dual_chol(Sigma, u, eps_frac, use_eigen);
  const arma::mat Pt = dual.P.t();  // column i = x_i
  const arma::vec& kappa = dual.kappa;
  const double Omega_diag = dual.Omega_diag;

  const double a0 = df / 2.0, b0 = df / 2.0;

  arma::vec tau(m, arma::fill::zeros), eta(m, arma::fill::zeros);
  arma::vec rho(m, arma::fill::zeros), zeta(m, arma::fill::zeros);
  arma::vec log_Zi(m, arma::fill::zeros);
  double sum_rho = 0.0, sum_zeta = 0.0;

  arma::mat Gamma = arma::eye(m, m) * Omega_diag;
  arma::vec r_vec(m, arma::fill::zeros), mu(m, arma::fill::zeros);
  double log_det_Gam = static_cast<double>(m) * std::log(Omega_diag);

  const double eps_tau_cav = 1e-12, eps_gamma = 1e-10;

  std::vector<double> tr_delta, tr_logprob, tr_time;
  const auto t_loop = clock::now();
  const double time_setup = secs(t_start, t_loop);
  // log P at the current EP state (O(m): every ingredient is maintained incrementally)
  auto current_logprob = [&]() {
    const double a_ = a0 + sum_rho, b_ = b0 + sum_zeta;
    const double zb = -0.5 * static_cast<double>(m) * std::log(Omega_diag) + 0.5 * log_det_Gam + 0.5 * arma::dot(r_vec, mu);
    const double zl = a0 * std::log(b0) - R::lgammafn(a0) + R::lgammafn(a_) - a_ * std::log(b_);
    return zb + zl - arma::sum(log_Zi);
  };

  int sweeps_done = 0;
  double last_delta = 0.0;
  bool converged = false;
  int n_skip = 0, n_cav_floor = 0, n_gamma_floor = 0, n_denom_fix = 0, sk_sweep = 0, last_skipped = 0;
  int n_nonfinite = 0, n_vz_floor = 0, n_vlam_floor = 0, n_gamma_clip = 0;
  bool converged_delta = false, converged_logP = false;
  double lp_prev = std::numeric_limits<double>::quiet_NaN(), last_dlogP = std::numeric_limits<double>::infinity();

  for (int sweep = 1; sweep <= max_sweeps; ++sweep) {
    double max_delta = 0.0; sk_sweep = 0;
    for (arma::uword i = 0; i < m; ++i) {
      const arma::vec x_i = Pt.col(i);
      const arma::vec v_i = Gamma * x_i;
      const double s2_i = arma::dot(x_i, v_i);
      const double m_i = arma::dot(x_i, mu);
      if (!std::isfinite(s2_i) || s2_i <= 0) { ++n_skip; ++sk_sweep; continue; }

      double tau_mi = 1.0 / s2_i - tau[i];
      const double eta_mi = m_i / s2_i - eta[i];
      if (!std::isfinite(tau_mi) || tau_mi <= eps_tau_cav) { tau_mi = eps_tau_cav; ++n_cav_floor; }
      const double m_mi = eta_mi / tau_mi;
      const double s2_mi = 1.0 / tau_mi;

      const double a = a0 + sum_rho, b = b0 + sum_zeta;
      double a_mi = a - rho[i], b_mi = b - zeta[i];
      if (!std::isfinite(a_mi) || a_mi <= eps_gamma) { a_mi = eps_gamma; ++n_gamma_floor; }
      if (!std::isfinite(b_mi) || b_mi <= eps_gamma) { b_mi = eps_gamma; ++n_gamma_floor; }

      // tilted moments of lambda (shape-shift identities)
      const double lg0 = log_Gi(m_mi, a_mi, b_mi, s2_mi, kappa[i]);
      const double lg1 = log_Gi(m_mi, a_mi + 1.0, b_mi, s2_mi, kappa[i]);
      const double lg2 = log_Gi(m_mi, a_mi + 2.0, b_mi, s2_mi, kappa[i]);
      const double E_lam = (a_mi / b_mi) * std::exp(lg1 - lg0);
      const double E_lam2 = (a_mi * (a_mi + 1.0) / (b_mi * b_mi)) * std::exp(lg2 - lg0);
      const double mu_lam = E_lam;
      const double v_lam_raw = E_lam2 - E_lam * E_lam;

      // tilted moments of z_i (central finite differences of log G_i)
      const double h = fd_eps * std::max(std::max(1.0, std::fabs(m_mi)), std::sqrt(s2_mi));
      const double lgp = log_Gi(m_mi + h, a_mi, b_mi, s2_mi, kappa[i]);
      const double lgm = log_Gi(m_mi - h, a_mi, b_mi, s2_mi, kappa[i]);
      const double psi1 = (lgp - lgm) / (2.0 * h);
      const double psi2 = (lgp - 2.0 * lg0 + lgm) / (h * h);
      double v_z = s2_mi + s2_mi * s2_mi * psi2;
      const double mu_z = m_mi + s2_mi * psi1;

      // every quantity that enters the update must be finite BEFORE the EP state is touched
      if (!std::isfinite(lg0) || !std::isfinite(lg1) || !std::isfinite(lg2) || !std::isfinite(lgp) || !std::isfinite(lgm) ||
          !std::isfinite(E_lam) || !std::isfinite(E_lam2) || !std::isfinite(v_lam_raw) || !std::isfinite(v_z) || !std::isfinite(mu_z)) {
        ++n_skip; ++n_nonfinite; ++sk_sweep; continue;
      }
      double v_lam = v_lam_raw;
      if (v_lam < 1e-14) { v_lam = 1e-14; ++n_vlam_floor; }
      if (v_z < 1e-14)   { v_z = 1e-14;   ++n_vz_floor; }

      double tau_new = 1.0 / v_z - tau_mi;
      double eta_new = mu_z / v_z - eta_mi;
      double rho_new = mu_lam * mu_lam / v_lam - a_mi;
      double zeta_new = mu_lam / v_lam - b_mi;
      if (!std::isfinite(tau_new) || !std::isfinite(eta_new) || !std::isfinite(rho_new) || !std::isfinite(zeta_new)) {
        ++n_skip; ++n_nonfinite; ++sk_sweep; continue;
      }

      // Stopping measure on the UNDAMPED proposal (so that a very small damping cannot make it small by itself).
      // Absolute: raw change of the site natural parameters. Relative (scale-free): changes expressed relative to the marginal
      // scale of z_i (|d tau| s2, |d eta| s) and to the global Gamma shape/rate. With damping = 1 it coincides with the actual step.
      const double dlt = relative
          ? std::max(std::max(std::fabs(tau_new - tau[i]) * s2_i, std::fabs(eta_new - eta[i]) * std::sqrt(s2_i)),
                     std::max(std::fabs(rho_new - rho[i]) / a, std::fabs(zeta_new - zeta[i]) / b))
          : std::max(std::max(std::fabs(tau_new - tau[i]), std::fabs(eta_new - eta[i])),
                     std::max(std::fabs(rho_new - rho[i]), std::fabs(zeta_new - zeta[i])));

      tau_new = (1.0 - damping) * tau[i] + damping * tau_new;
      eta_new = (1.0 - damping) * eta[i] + damping * eta_new;
      rho_new = (1.0 - damping) * rho[i] + damping * rho_new;
      zeta_new = (1.0 - damping) * zeta[i] + damping * zeta_new;

      double Delta_tau = tau_new - tau[i];
      const double Delta_eta = eta_new - eta[i];
      double Delta_rho = rho_new - rho[i];
      double Delta_zeta = zeta_new - zeta[i];

      double sum_rho_new = sum_rho + Delta_rho;
      double sum_zeta_new = sum_zeta + Delta_zeta;
      if (a0 + sum_rho_new <= eps_gamma) {
        ++n_gamma_clip;
        Delta_rho = (eps_gamma - a0) - sum_rho;
        rho_new = rho[i] + Delta_rho;
        sum_rho_new = sum_rho + Delta_rho;
      }
      if (b0 + sum_zeta_new <= eps_gamma) {
        ++n_gamma_clip;
        Delta_zeta = (eps_gamma - b0) - sum_zeta;
        zeta_new = zeta[i] + Delta_zeta;
        sum_zeta_new = sum_zeta + Delta_zeta;
      }

      double denom = 1.0 + Delta_tau * s2_i;
      if (!std::isfinite(denom) || denom <= 1e-10) {
        Delta_tau = (1e-10 - 1.0) / s2_i;
        tau_new = tau[i] + Delta_tau;
        denom = 1.0 + Delta_tau * s2_i;
        ++n_denom_fix;
      }
      const double c = Delta_tau / denom;
      Gamma -= c * (v_i * v_i.t());
      r_vec += Delta_eta * x_i;
      mu += v_i * (Delta_eta - c * (m_i + Delta_eta * s2_i));
      log_det_Gam -= std::log(denom);

      const double log_barZ_z = log_Psi(eta_mi + eta_new, tau_mi + tau_new) - log_Psi(eta_mi, tau_mi);
      const double log_barZ_lam = log_gamma_kernel(a_mi + rho_new, b_mi + zeta_new) -
                                  log_gamma_kernel(a_mi, b_mi);
      log_Zi[i] = log_barZ_z + log_barZ_lam - lg0;

      sum_rho = sum_rho_new;
      sum_zeta = sum_zeta_new;
      tau[i] = tau_new; eta[i] = eta_new; rho[i] = rho_new; zeta[i] = zeta_new;

      max_delta = std::max(max_delta, dlt);
    }
    sweeps_done = sweep;
    last_delta = max_delta;
    if (trace) {
      tr_delta.push_back(max_delta);
      tr_logprob.push_back(current_logprob());
      tr_time.push_back(secs(t_loop, clock::now()));
    }
    // The site-parameter tolerance is not a bound on the error of the evidence: a run is also required to have a stable log
    // probability (change between sweeps below tol_logP), no skipped update in the sweep, and a finite value.
    const double lp = current_logprob();
    last_dlogP = (std::isfinite(lp) && std::isfinite(lp_prev)) ? std::fabs(lp - lp_prev) : std::numeric_limits<double>::infinity();
    lp_prev = lp;
    converged_delta = max_delta < tol; converged_logP = last_dlogP < tol_logP; last_skipped = sk_sweep;
    if (converged_delta && converged_logP && sk_sweep == 0) { converged = true; break; }   // a skipped site contributes 0 to max_delta
  }

  const double time_loop_total = secs(t_loop, clock::now());
  const double a = a0 + sum_rho, b = b0 + sum_zeta;
  const double log_Zq_beta = -0.5 * static_cast<double>(m) * std::log(Omega_diag) +
                             0.5 * log_det_Gam + 0.5 * arma::dot(r_vec, mu);
  const double log_Zq_lambda = a0 * std::log(b0) - R::lgammafn(a0) + R::lgammafn(a) - a * std::log(b);
  const double log_Z_EP = log_Zq_beta + log_Zq_lambda - arma::sum(log_Zi);
  if (!std::isfinite(log_Z_EP)) converged = false;     // never declare convergence with a non-finite evidence

  Rcpp::List out = Rcpp::List::create(
      Rcpp::Named("log_Z_EP") = log_Z_EP,
      Rcpp::Named("a") = a, Rcpp::Named("b") = b,
      Rcpp::Named("eps_star") = dual.eps_star,
      Rcpp::Named("beta_mean") = mu,
      Rcpp::Named("tau") = tau, Rcpp::Named("eta") = eta,
      Rcpp::Named("rho") = rho, Rcpp::Named("zeta") = zeta,
      Rcpp::Named("sweeps") = sweeps_done,
      Rcpp::Named("converged") = converged,
      Rcpp::Named("last_delta") = last_delta,
      Rcpp::Named("n_skipped") = n_skip,
      Rcpp::Named("n_cavity_floor") = n_cav_floor,
      Rcpp::Named("n_gamma_floor") = n_gamma_floor,
      Rcpp::Named("n_denom_fix") = n_denom_fix);
  out["converged_delta"] = converged_delta; out["n_skipped_last_sweep"] = last_skipped;
  out["converged_logP"] = converged_logP; out["last_dlogP"] = last_dlogP;
  out["n_nonfinite"] = n_nonfinite; out["n_vz_floor"] = n_vz_floor; out["n_vlam_floor"] = n_vlam_floor; out["n_gamma_clip"] = n_gamma_clip;
  out["time_setup"] = time_setup;
  out["time_loop"] = time_loop_total;
  out["time_total"] = secs(t_start, clock::now());
  out["trace_delta"] = tr_delta;
  out["trace_log_prob"] = tr_logprob;
  out["trace_time"] = tr_time;
  return out;
}
