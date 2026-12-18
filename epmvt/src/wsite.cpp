// Moments of the tilted w-prior site: h(w) ∝ N(w; mc, vc) p_w(w), w > 0, with p_w ∝ w^{nu-1} exp(-nu w^2 / 2).
// Completing the square, h(w) ∝ w^{nu-1} exp{-(w - mu*)^2 / (2 sigma*^2)},  sigma*^2 = vc/(1+nu vc),  mu* = mc/(1+nu vc).
//
// (for nu < 1 only the integral in log w exists; its verification uses a wider window)
// Two integrals are available, both on a finite WINDOW chosen as a level set of the log-integrand (so that it follows the
// local width of the peak, which can be orders of magnitude smaller than sigma*), both in standardised coordinates, and both
// computing CENTRED moments (so that the variance is never obtained by subtracting two nearly equal raw moments):
//   * integral in w     (nu >= 1): kernel w^{nu-1} exp{...}; log-concave; mode in closed form.
//   * integral in log w (any nu > 0): kernel exp{nu r - (e^r - mu*)^2/(2 sigma*^2)}, unimodal with a unique mode in closed form;
//                                     moments of y = expm1(r - r0) = w/w0 - 1.
// The default ("auto") computes both and rejects the update if they disagree: a disagreement is never resolved by trusting one.
// NOTE: deliberately does not include Armadillo (R_ext/Applic.h pulls in R's BLAS headers).
#include <R.h>
#include <Rmath.h>
#include <R_ext/Applic.h>
#include <cfloat>
#include <cmath>
#include <functional>
#include <limits>
#include <vector>
#include <algorithm>
#include "wsite.h"

namespace epmvt {
namespace {

const double kInf = std::numeric_limits<double>::infinity();
const double kLevel = 50.0;     // the window is {log-integrand >= max - kLevel}; mass outside < e^-50 (times a length / kLevel)

struct Quad { double value = 0, abserr = 0; bool ok = false; };
Quad quad_fin(integr_fn f, void* ex, double a, double b) {
  Quad q; if (!(b > a)) { q.ok = true; return q; }
  int limit = 200; int neval = 0, ier = 0, last = 0, lenw = 4 * limit;
  double epsabs = 1e-14, epsrel = 1e-10;
  std::vector<int> iwork(limit); std::vector<double> work(lenw);
  Rdqags(f, ex, &a, &b, &epsabs, &epsrel, &q.value, &q.abserr, &neval, &ier, &limit, &lenw, &last, iwork.data(), work.data());
  q.ok = (ier != 6) && std::isfinite(q.value) && std::isfinite(q.abserr);
  return q;
}

// outer end of the level set {ell >= -kLevel} (ell has its maximum 0 at t0, unimodal), searching from t0 in direction dir;
// `bound` is a hard limit of the support on the left (0 for w; -1e300 for log w); the search stops there if still above the level.
double find_level(const std::function<double(double)>& ell, double t0, int dir, double s, double bound, double level = kLevel) {
  double inner = t0, step = s, outer = t0 + dir * step;
  for (;;) {
    if (dir < 0 && outer < bound) outer = bound;
    const double v = ell(outer);
    if (v <= -level) break;
    inner = outer;
    if (dir < 0 && outer <= bound) return bound;
    step *= 2.0; outer = t0 + dir * step;
    if (step > 1e12) return outer;
  }
  for (int it = 0; it < 200; ++it) {
    const double mid = 0.5 * (inner + outer);
    if (ell(mid) > -level) inner = mid; else outer = mid;
    if (std::fabs(outer - inner) <= 1e-14 * std::max(1.0, std::fabs(mid))) break;
  }
  return outer;     // slightly beyond the level: conservative
}

struct Cav { double nu, mu, s2, sig, logC; };
Cav make_cav(double mc, double vc, double nu) {
  Cav c; c.nu = nu; c.s2 = vc / (1.0 + nu * vc); c.sig = std::sqrt(c.s2); c.mu = mc / (1.0 + nu * vc);
  c.logC = std::log(2.0) + (nu / 2.0) * std::log(nu / 2.0) - lgammafn(nu / 2.0) - 0.5 * std::log(2.0 * M_PI * vc) -
           nu * mc * mc / (2.0 * (1.0 + nu * vc));
  return c;
}

struct Res { bool ok = false; double logI0 = 0, mean = 0, var = 0, M = 0; };

// ----------------------------------------------------------------------------- integral in w (nu >= 1)
struct CtxW { double p0, mu, s2, w0, s, M0; int k; };
void kernW_fn(double* x, int n, void* ex) {
  const CtxW& c = *static_cast<CtxW*>(ex);
  for (int i = 0; i < n; ++i) {
    const double w = c.w0 + c.s * x[i]; double g = 0.0;
    if (w > 0.0 || (w == 0.0 && c.p0 == 0.0)) {
      const double z = (w - c.mu), ell = (c.p0 == 0.0 ? 0.0 : c.p0 * std::log(w)) - z * z / (2.0 * c.s2);
      g = std::exp(ell - c.M0);
    }
    if (!std::isfinite(g)) g = 0.0;
    x[i] = (c.k == 0) ? g : (c.k == 1 ? x[i] * g : x[i] * x[i] * g);
  }
}
Res integral_w(const Cav& cv) {
  Res r; const double p0 = cv.nu - 1.0;
  double w0;
  if (p0 > 0) w0 = 0.5 * (cv.mu + std::sqrt(cv.mu * cv.mu + 4.0 * p0 * cv.s2));
  else        w0 = cv.mu > 0 ? cv.mu : 0.0;                          // p0 = 0: Gaussian; boundary mode at 0 if mu <= 0
  auto ell0 = [&](double w) { if (w < 0) return -kInf; if (w == 0) return p0 == 0 ? -cv.mu * cv.mu / (2 * cv.s2) : -kInf;
                              return p0 * std::log(w) - (w - cv.mu) * (w - cv.mu) / (2 * cv.s2); };
  const double M0 = ell0(w0);
  double s;
  if (w0 > 0) s = 1.0 / std::sqrt(p0 / (w0 * w0) + 1.0 / cv.s2);
  else        s = cv.mu < 0 ? std::min(cv.sig, cv.s2 / std::fabs(cv.mu)) : cv.sig;
  if (!(s > 0) || !std::isfinite(s) || !std::isfinite(M0)) return r;
  auto ellS = [&](double w) { return ell0(w) - M0; };
  const double b = find_level(ellS, w0, +1, s, 0.0);
  const double a = (w0 > 0) ? find_level(ellS, w0, -1, s, 0.0) : 0.0;
  const double xa = (a - w0) / s, xb = (b - w0) / s;
  CtxW c{p0, cv.mu, cv.s2, w0, s, M0, 0};
  double Z[3], E[3];
  for (int k = 0; k < 3; ++k) {
    c.k = k; Quad q1, q2;
    if (w0 > 0) { q1 = quad_fin(kernW_fn, &c, xa, 0.0); q2 = quad_fin(kernW_fn, &c, 0.0, xb); }
    else        { q1.ok = true; q2 = quad_fin(kernW_fn, &c, 0.0, xb); }
    if (!q1.ok || !q2.ok) return r;
    Z[k] = q1.value + q2.value; E[k] = q1.abserr + q2.abserr;
  }
  if (!(Z[0] > 0)) return r;
  for (int k = 0; k < 3; ++k) if (!(E[k] <= 1e-8 * Z[0])) return r;      // error estimates relative to the normalising integral
  const double m1 = Z[1] / Z[0], m2 = Z[2] / Z[0];
  r.logI0 = M0 + std::log(s) + std::log(Z[0]); r.M = M0;
  r.mean = w0 + s * m1; r.var = s * s * (m2 - m1 * m1);
  r.ok = std::isfinite(r.logI0) && std::isfinite(r.mean) && std::isfinite(r.var) && r.mean > 0 && r.var > 0;
  return r;
}

// ----------------------------------------------------------------------------- integral in log w (any nu > 0)
struct CtxR { double nu, mu, s2, r0, sr, Mr; int k; };
void kernR_fn(double* x, int n, void* ex) {
  const CtxR& c = *static_cast<CtxR*>(ex);
  for (int i = 0; i < n; ++i) {
    const double r = c.r0 + c.sr * x[i], w = std::exp(r), z = w - c.mu;
    double g = std::exp(c.nu * r - z * z / (2.0 * c.s2) - c.Mr);
    if (!std::isfinite(g)) g = 0.0;
    const double y = std::expm1(c.sr * x[i]);                        // w / w0 - 1
    x[i] = (c.k == 0) ? g : (c.k == 1 ? y * g : y * y * g);
  }
}
Res integral_r(const Cav& cv, double level = kLevel) {
  Res r; const double D = std::sqrt(cv.mu * cv.mu + 4.0 * cv.nu * cv.s2);
  const double w0 = 0.5 * (cv.mu + D);                              // unique stationary point of the log-integrand in r
  if (!(w0 > 0) || !std::isfinite(w0)) return r;
  const double r0 = std::log(w0);
  auto ellr = [&](double rr) { const double w = std::exp(rr), z = w - cv.mu; return cv.nu * rr - z * z / (2.0 * cv.s2); };
  const double Mr = ellr(r0);
  const double sr = cv.sig / std::sqrt(w0 * D);                      // local sd in r: -d2/dr2 at the mode is w0 D / sigma*^2
  if (!(sr > 0) || !std::isfinite(sr) || !std::isfinite(Mr)) return r;
  auto ellS = [&](double rr) { return ellr(rr) - Mr; };
  const double rb = find_level(ellS, r0, +1, sr, -1e300, level), ra = find_level(ellS, r0, -1, sr, -1e300, level);
  const double xa = (ra - r0) / sr, xb = (rb - r0) / sr;
  CtxR c{cv.nu, cv.mu, cv.s2, r0, sr, Mr, 0};
  double Z[3], E[3];
  for (int k = 0; k < 3; ++k) {
    c.k = k;
    Quad q1 = quad_fin(kernR_fn, &c, xa, 0.0), q2 = quad_fin(kernR_fn, &c, 0.0, xb);
    if (!q1.ok || !q2.ok) return r;
    Z[k] = q1.value + q2.value; E[k] = q1.abserr + q2.abserr;
  }
  if (!(Z[0] > 0)) return r;
  for (int k = 0; k < 3; ++k) if (!(E[k] <= 1e-8 * Z[0])) return r;
  const double y1 = Z[1] / Z[0], y2 = Z[2] / Z[0];
  r.logI0 = Mr + std::log(sr) + std::log(Z[0]); r.M = Mr;
  r.mean = w0 * (1.0 + y1); r.var = w0 * w0 * (y2 - y1 * y1);
  r.ok = std::isfinite(r.logI0) && std::isfinite(r.mean) && std::isfinite(r.var) && r.mean > 0 && r.var > 0;
  return r;
}

bool agree(const Res& a, const Res& b) {
  const double tol_logZ = 1e-8 + 1e-14 * std::max(std::fabs(a.M), std::fabs(b.M));
  if (std::fabs(a.logI0 - b.logI0) > tol_logZ) return false;
  const double sd = std::sqrt(std::max(a.var, b.var));
  if (std::fabs(a.mean - b.mean) > 1e-6 * sd) return false;
  if (std::fabs(a.var - b.var) > 1e-5 * std::max(a.var, b.var)) return false;
  return true;
}

void finish(const Cav& cv, const Res& r, WTilt& out) {
  out.logZ = cv.logC + r.logI0; out.mean = r.mean; out.var = r.var;
  if (out.var <= 1e-14) { out.var = 1e-14; out.var_floored = true; }
}

}  // namespace

bool w_tilt_moments(double mc, double vc, double df, int method, WTilt& out) {
  out = WTilt();
  if (!std::isfinite(mc) || !std::isfinite(vc) || vc <= 0 || !std::isfinite(df) || df <= 0) return false;
  const Cav cv = make_cav(mc, vc, df);
  if (!std::isfinite(cv.logC) || !std::isfinite(cv.mu) || !(cv.sig > 0)) return false;
  const bool w_ok = df >= 1.0;                                       // the integral in w needs a log-concave kernel
  if (method == 2) { Res r = integral_r(cv); if (!r.ok) return false; finish(cv, r, out); return true; }
  if (method == 1) { Res r = w_ok ? integral_w(cv) : integral_r(cv); if (!r.ok) return false; finish(cv, r, out); return true; }
  // auto: primary and independent verification
  Res pri = w_ok ? integral_w(cv) : integral_r(cv);
  Res ver = w_ok ? integral_r(cv) : integral_r(cv, 1.4 * kLevel);   // nu < 1: the same kernel on a wider window
  if (pri.ok && ver.ok) { if (!agree(pri, ver)) { out.disagree = true; return false; } finish(cv, pri, out); return true; }
  if (pri.ok)           { finish(cv, pri, out); return true; }       // not cross-checked
  if (ver.ok && w_ok)   { finish(cv, ver, out); out.fallback = true; return true; }
  return false;
}

}  // namespace epmvt
