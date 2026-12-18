#ifndef EPMVT_WSITE_H
#define EPMVT_WSITE_H
namespace epmvt {
struct WTilt {
  double logZ = 0, mean = 0, var = 0;
  bool disagree = false;     // the two independent integrals (in w and in log w) disagree: the update is rejected
  bool fallback = false;     // the primary integral failed and the other one was used (not cross-checked)
  bool var_floored = false;  // the variance was below 1e-14 and was floored
};
// method: 0 = "auto" (primary integral, cross-checked with an independent one), 1 = "direct" (integral in w when nu >= 1,
// in log w otherwise), 2 = "logw" (integral in log w only). Returns false when the quadrature fails or the cross-check
// disagrees (the caller then skips the update and counts it); `disagree` is set in the latter case too.
bool w_tilt_moments(double mc, double vc, double df, int method, WTilt& out);
}
#endif
