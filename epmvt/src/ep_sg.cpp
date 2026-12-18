// Structured Gaussian EP for multivariate Student-t probabilities.
// Port of ep_tmvt_dual_structured_wsite_stable(); the w-site quadrature method
// ("auto", "direct", "logw") covers both original R implementations.
#include "epmvt_utils.h"
#include <chrono>
#include <vector>

using namespace epmvt;

namespace {

constexpr double kInf = std::numeric_limits<double>::infinity();

inline double log_Psi(double eta, double tau) {
  if (!std::isfinite(tau) || tau <= 0 || !std::isfinite(eta)) return -kInf;
  return 0.5 * (std::log(2.0 * M_PI) - std::log(tau)) + 0.5 * eta * eta / tau;
}

inline double normal_ratio(double x) {
  const double lr = R::dnorm(x, 0.0, 1.0, 1) - R::pnorm(x, 0.0, 1.0, 1, 1);
  if (!std::isfinite(lr)) {
    if (x < 0) return std::fabs(x) + 1.0 / std::max(std::fabs(x), 1.0);
    return 0.0;
  }
  return std::exp(lr);
}

struct Probit { double logZ, mean, var; bool floored = false; };

bool probit_tilt_moments(double mc, double vc, Probit& o) {
  if (!std::isfinite(mc) || !std::isfinite(vc) || vc <= 0) return false;
  const double cval = std::sqrt(1.0 + vc);
  const double alpha = mc / cval;
  o.logZ = R::pnorm(alpha, 0.0, 1.0, 1, 1);
  const double R_ = normal_ratio(alpha);
  const double d1 = R_ / cval;
  const double d2 = -R_ * (alpha + R_) / (cval * cval);
  o.mean = mc + vc * d1;
  o.var = vc + vc * vc * d2;
  if (!std::isfinite(o.var)) return false;
  if (o.var <= 1e-14) { o.var = 1e-14; o.floored = true; }
  return true;
}

// Damped rank-one update with backtracking on the damping factor.
// The site constant is recomputed at the *damped* parameters (zeroth-moment
// consistency), instead of interpolating the undamped log Z_i as in v0.1.
struct Upd { double tau, eta, logZ, max_delta, damping_used; };

// The caller has already computed v_dir = V * direction, var_dir = direction' V direction and mean_dir = direction' mean for the cavity:
// they are passed in, so that the O(m^2) product V * direction is computed once per site (it was computed twice before 0.4.1).
bool rank_one_update(const arma::vec& direction, const arma::vec& v_dir, double var_dir, double mean_dir,
                     double old_tau, double old_eta,
                     double raw_tau, double raw_eta, double tau_cav, double eta_cav,
                     double tilted_logZ,
                     arma::mat& V, arma::vec& mean, arma::vec& r, double& log_det_V,
                     double damping, double min_denom, bool relative, bool loop_update, Upd& up) {
  if (!std::isfinite(var_dir) || var_dir <= 0) return false;

  double local_damp = damping;
  while (local_damp > 1e-8) {
    const double new_tau = (1.0 - local_damp) * old_tau + local_damp * raw_tau;
    const double new_eta = (1.0 - local_damp) * old_eta + local_damp * raw_eta;
    const double new_logZ = log_Psi(eta_cav + new_eta, tau_cav + new_tau) -
                            log_Psi(eta_cav, tau_cav) - tilted_logZ;
    const double Dtau = new_tau - old_tau, Deta = new_eta - old_eta;
    const double denom = 1.0 + Dtau * var_dir;
    if (std::isfinite(denom) && denom > min_denom && std::isfinite(new_logZ)) {
      const double c = Dtau / denom;
      if (loop_update) {                                           // V -= c v v': a loop over the columns (about 2.6x faster than the matrix-matrix product at m = 512)
        const arma::uword n = V.n_cols;
        for (arma::uword j = 0; j < n; ++j) V.col(j) -= (c * v_dir[j]) * v_dir;
      } else {
        V -= c * (v_dir * v_dir.t());
      }
      mean += v_dir * (Deta - c * (mean_dir + Deta * var_dir));
      r += Deta * direction;
      log_det_V -= std::log(denom);
      up.tau = new_tau; up.eta = new_eta; up.logZ = new_logZ;
      // stopping measure on the UNDAMPED proposal (a very small damping cannot make it small by itself);
      // with damping = 1 it coincides with the actual step
      const double Dtau_raw = raw_tau - old_tau, Deta_raw = raw_eta - old_eta;
      up.max_delta = relative
          ? std::max(std::fabs(Dtau_raw) * var_dir, std::fabs(Deta_raw) * std::sqrt(var_dir))
          : std::max(std::fabs(Dtau_raw), std::fabs(Deta_raw));
      up.damping_used = local_damp;
      return true;
    }
    local_damp /= 2.0;
  }
  return false;
}

}  // namespace

// [[Rcpp::export]]
Rcpp::List ep_sg_cpp(const arma::mat& Sigma, const arma::vec& u, double df,
                     int w_method, double eps_frac, bool use_eigen,
                     int max_sweeps, double damping, double tol,
                     double min_cavity_precision, double min_denom,
                     bool update_w_site_first, bool relative, bool trace, double tol_logP, bool rank_one_loop) {
  using clock = std::chrono::steady_clock;
  const auto t_start = clock::now();
  const auto secs = [](clock::time_point a, clock::time_point b) { return std::chrono::duration<double>(b - a).count(); };
  const arma::uword m = u.n_elem;
  const arma::uword p = m + 1;
  Dual dual = build_dual_chol(Sigma, u, eps_frac, use_eigen);
  const double Omega_diag = dual.Omega_diag;
  const double logdet_Omega = static_cast<double>(m) * std::log(Omega_diag);

  // a_i = (P[i,], kappa_i): column i of A
  arma::mat A(p, m);
  A.rows(0, m - 1) = dual.P.t();
  A.row(m) = dual.kappa.t();

  // w-prior site initialised by matching moments of the exact sqrt-Gamma prior
  const double a0 = df / 2.0, b0 = df / 2.0;
  double Ew = std::exp(R::lgammafn(a0 + 0.5) - R::lgammafn(a0) - 0.5 * std::log(b0));
  const double Ew2 = a0 / b0;
  double Vw = Ew2 - Ew * Ew;
  if (!std::isfinite(Vw) || Vw <= 0) Vw = std::max(Ew2 * 1e-10, 1e-12);
  double tau_w = 1.0 / Vw, eta_w = Ew / Vw;
  double log_Zw = log_Psi(eta_w, tau_w);

  arma::vec tau(m, arma::fill::zeros), eta(m, arma::fill::zeros), log_Zi(m, arma::fill::zeros);

  arma::vec Qd(p);
  Qd.head(m).fill(1.0 / Omega_diag);
  Qd[m] = tau_w;
  arma::vec r(p, arma::fill::zeros);
  r[m] = eta_w;
  arma::mat V = arma::diagmat(1.0 / Qd);
  arma::vec mean = V * r;
  double log_det_V = arma::sum(arma::log(V.diag()));
  arma::vec e_w(p, arma::fill::zeros);
  e_w[m] = 1.0;

  std::vector<double> tr_delta, tr_logprob, tr_time;
  const auto t_loop = clock::now();
  const double time_setup = secs(t_start, t_loop);
  auto current_logprob = [&]() {
    const double lzq = 0.5 * std::log(2.0 * M_PI) - 0.5 * logdet_Omega + 0.5 * log_det_V + 0.5 * arma::dot(r, mean);
    return lzq - arma::sum(log_Zi) - log_Zw;
  };

  bool converged = false;
  int sweeps_done = 0;
  double min_damping_used = 1.0, last_delta = 0.0;
  int n_skip_i = 0, n_sk_cav = 0, n_sk_mom = 0, n_sk_upd = 0;                 // likelihood sites (all sweeps)
  int n_skip_w = 0, n_skw_cav = 0, n_skw_quad = 0, n_skw_upd = 0, n_w_inactive = 0;  // w-site (n_w_inactive: legitimate, kappa = 0)
  int n_quad_disagree = 0, n_quad_fallback = 0, n_backtrack = 0, sk_sweep = 0, last_skipped = 0;
  int n_w_var_floor = 0, n_probit_var_floor = 0;
  bool converged_delta = false, converged_logP = false;
  double lp_prev = std::numeric_limits<double>::quiet_NaN(), last_dlogP = std::numeric_limits<double>::infinity();
  // with every threshold equal to zero the likelihood does not involve w: its cavity is flat and the update is skipped by design
  const bool w_inactive = arma::accu(arma::abs(dual.kappa)) == 0.0;

  auto update_w = [&](double& max_delta) {
    const double var_w_q = V(m, m), mean_w_q = mean[m];
    if (!std::isfinite(var_w_q) || var_w_q <= 0) { ++n_skip_w; ++n_skw_cav; ++sk_sweep; return; }
    const double tau_cav = 1.0 / var_w_q - tau_w;
    const double eta_cav = mean_w_q / var_w_q - eta_w;
    if (!std::isfinite(tau_cav) || tau_cav <= min_cavity_precision) {
      if (w_inactive) ++n_w_inactive; else { ++n_skip_w; ++n_skw_cav; ++sk_sweep; }
      return; }
    const double vc = 1.0 / tau_cav, mc = eta_cav / tau_cav;
    WTilt tm;
    const bool okw = w_tilt_moments(mc, vc, df, w_method, tm);
    if (tm.disagree) ++n_quad_disagree;                              // the two independent integrals disagree: update rejected
    if (tm.fallback) ++n_quad_fallback;
    if (!okw) { ++n_skip_w; ++n_skw_quad; ++sk_sweep; return; }
    if (tm.var_floored) ++n_w_var_floor;
    const double raw_tau = 1.0 / tm.var - tau_cav;
    const double raw_eta = tm.mean / tm.var - eta_cav;
    if (!std::isfinite(raw_tau) || !std::isfinite(raw_eta)) { ++n_skip_w; ++n_skw_upd; ++sk_sweep; return; }
    Upd up;
    const arma::vec v_w = V.col(m);                                  // = V * e_w
    if (!rank_one_update(e_w, v_w, var_w_q, mean_w_q, tau_w, eta_w, raw_tau, raw_eta, tau_cav, eta_cav, tm.logZ,
                         V, mean, r, log_det_V, damping, min_denom, relative, rank_one_loop, up)) { ++n_skip_w; ++n_skw_upd; ++sk_sweep; return; }
    if (up.damping_used < damping) ++n_backtrack;
    tau_w = up.tau; eta_w = up.eta; log_Zw = up.logZ;
    max_delta = std::max(max_delta, up.max_delta);
    min_damping_used = std::min(min_damping_used, up.damping_used);
  };

  for (int sweep = 1; sweep <= max_sweeps; ++sweep) {
    double max_delta = 0.0; sk_sweep = 0;
    if (update_w_site_first) update_w(max_delta);

    for (arma::uword i = 0; i < m; ++i) {
      const arma::vec a_i = A.col(i);
      const arma::vec v_i = V * a_i;
      const double vz = arma::dot(a_i, v_i);
      const double mz = arma::dot(a_i, mean);
      if (!std::isfinite(vz) || vz <= 0) { ++n_skip_i; ++n_sk_cav; ++sk_sweep; continue; }

      const double tau_cav = 1.0 / vz - tau[i];
      const double eta_cav = mz / vz - eta[i];
      if (!std::isfinite(tau_cav) || tau_cav <= min_cavity_precision) { ++n_skip_i; ++n_sk_cav; ++sk_sweep; continue; }
      const double vc = 1.0 / tau_cav, mc = eta_cav / tau_cav;

      Probit tm;
      if (!probit_tilt_moments(mc, vc, tm)) { ++n_skip_i; ++n_sk_mom; ++sk_sweep; continue; }
      if (tm.floored) ++n_probit_var_floor;
      const double raw_tau = 1.0 / tm.var - tau_cav;
      const double raw_eta = tm.mean / tm.var - eta_cav;
      if (!std::isfinite(raw_tau) || !std::isfinite(raw_eta)) { ++n_skip_i; ++n_sk_mom; ++sk_sweep; continue; }
      Upd up;
      if (!rank_one_update(a_i, v_i, vz, mz, tau[i], eta[i], raw_tau, raw_eta, tau_cav, eta_cav, tm.logZ,
                           V, mean, r, log_det_V, damping, min_denom, relative, rank_one_loop, up)) { ++n_skip_i; ++n_sk_upd; ++sk_sweep; continue; }
      if (up.damping_used < damping) ++n_backtrack;
      tau[i] = up.tau; eta[i] = up.eta; log_Zi[i] = up.logZ;
      max_delta = std::max(max_delta, up.max_delta);
      min_damping_used = std::min(min_damping_used, up.damping_used);
    }

    if (!update_w_site_first) update_w(max_delta);

    V = 0.5 * (V + V.t());
    sweeps_done = sweep;
    last_delta = max_delta;
    if (trace) {
      tr_delta.push_back(max_delta);
      tr_logprob.push_back(current_logprob());
      tr_time.push_back(secs(t_loop, clock::now()));
    }
    // converged only if the site tolerance is met, the log probability is stable (change between sweeps below tol_logP) AND no update
    // was skipped in the sweep (a skipped site contributes 0 to max_delta)
    const double lp = current_logprob();
    last_dlogP = (std::isfinite(lp) && std::isfinite(lp_prev)) ? std::fabs(lp - lp_prev) : std::numeric_limits<double>::infinity();
    lp_prev = lp;
    converged_delta = max_delta < tol; converged_logP = last_dlogP < tol_logP; last_skipped = sk_sweep;
    if (converged_delta && converged_logP && sk_sweep == 0) { converged = true; break; }
  }

  const double time_loop_total = secs(t_loop, clock::now());
  const double log_Zq = 0.5 * std::log(2.0 * M_PI) - 0.5 * logdet_Omega + 0.5 * log_det_V +
                        0.5 * arma::dot(r, mean);
  const double log_Z_EP = log_Zq - arma::sum(log_Zi) - log_Zw;
  if (!std::isfinite(log_Z_EP)) converged = false;     // never declare convergence with a non-finite evidence

  Rcpp::List out = Rcpp::List::create(
      Rcpp::Named("log_Z_EP") = log_Z_EP,
      Rcpp::Named("beta_mean") = arma::vec(mean.head(m)),
      Rcpp::Named("w_mean") = mean[m], Rcpp::Named("w_var") = V(m, m),
      Rcpp::Named("tau") = tau, Rcpp::Named("eta") = eta,
      Rcpp::Named("tau_w") = tau_w, Rcpp::Named("eta_w") = eta_w,
      Rcpp::Named("log_Zi") = log_Zi, Rcpp::Named("log_Zw") = log_Zw,
      Rcpp::Named("log_Zq") = log_Zq, Rcpp::Named("eps_star") = dual.eps_star,
      Rcpp::Named("sweeps") = sweeps_done, Rcpp::Named("converged") = converged,
      Rcpp::Named("last_delta") = last_delta,
      Rcpp::Named("min_damping_used") = min_damping_used,
      Rcpp::Named("n_skipped") = n_skip_i, Rcpp::Named("n_skipped_w") = n_skip_w);
  out["converged_delta"] = converged_delta; out["n_skipped_last_sweep"] = last_skipped;
  out["converged_logP"] = converged_logP; out["last_dlogP"] = last_dlogP;
  out["n_w_var_floor"] = n_w_var_floor; out["n_probit_var_floor"] = n_probit_var_floor;
  out["n_skipped_cavity"] = n_sk_cav; out["n_skipped_moments"] = n_sk_mom; out["n_skipped_update"] = n_sk_upd;
  out["n_skipped_w_cavity"] = n_skw_cav; out["n_skipped_w_quad"] = n_skw_quad; out["n_skipped_w_update"] = n_skw_upd;
  out["n_w_inactive"] = n_w_inactive; out["n_quad_disagree"] = n_quad_disagree; out["n_quad_fallback"] = n_quad_fallback; out["n_backtrack"] = n_backtrack;
  out["time_setup"] = time_setup;
  out["time_loop"] = time_loop_total;
  out["time_total"] = secs(t_start, clock::now());
  out["trace_delta"] = tr_delta;
  out["trace_log_prob"] = tr_logprob;
  out["trace_time"] = tr_time;
  return out;
}

// Internal, for testing the w-site quadrature: epmvt:::w_tilt_cpp(mc, vc, df, method)
// method: 0 = auto, 1 = direct, 2 = logw. Returns c(ok, logZ, mean, var, disagree, fallback, var_floored).
// [[Rcpp::export]]
Rcpp::NumericVector w_tilt_cpp(double mc, double vc, double df, int method) {
  WTilt t;
  const bool ok = w_tilt_moments(mc, vc, df, method, t);
  return Rcpp::NumericVector::create(ok ? 1.0 : 0.0, t.logZ, t.mean, t.var, t.disagree ? 1.0 : 0.0, t.fallback ? 1.0 : 0.0, t.var_floored ? 1.0 : 0.0);
}
