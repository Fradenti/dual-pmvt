# epmvt 0.4.3

* **The default site tolerance is `tol = 1e-3` for both methods** (it was `1e-4` for `"structured"` and `1e-3` for `"gg"`), so that the two EP approaches share all their defaults.
  The Gaussian-Gamma EP is unchanged. For the structured EP, where the convergence rule also requires the log probability to be stable (`tol_logP = 1e-6`),
  the log probability changes by at most about `3e-7` in the cases checked (types A, B and C, `m` from 64 to 512, constant and random thresholds; most changes are below `1e-7`), and the number of sweeps is the same or one smaller.
  Results obtained with `tol = 1e-4` are recovered with `tol = 1e-4`.

# epmvt 0.4.2

* **Structured EP: the rank-one update of the posterior covariance, V <- V - c v v', is computed with a loop over the columns** instead of a matrix-matrix product with inner dimension one.
  In the test machine this is about $2.6$ times faster per site at $m=512$ ($0.49$ against $0.19$ ms), $26\%$ at $m=256$ and $18\%$ at $m=128$ (the gain depends on the BLAS in use).
  The new argument `rank_one = c("loop", "gemm")` selects it; `"gemm"` is the previous implementation. The results are the same up to rounding.

# epmvt 0.4.1

* **Structured EP: the product V a_i (posterior covariance times the vector of the likelihood site) is computed once per site**, not twice: it was computed
  in the cavity step and again inside the rank-one update. The results are identical (bit for bit); each sweep does one $O(m^2)$ matrix-vector product less per site.
  (Reported by a collaborator.)

# epmvt 0.4.0

Follow-up of an independent numerical audit. Results of 0.3.2 in ordinary regimes are reproduced (structured EP to 4e-7 nat,
Gaussian-Gamma EP to 5e-3 nat in the few deep-tail cases that had stopped early; see below).

* **w-site quadrature rewritten.** The integration window is now the level set {log-integrand >= max - 50} of the integrand, so it
  follows the local width of the peak (which can be orders of magnitude smaller than sigma_*), and the moments are centred and
  scaled, so the variance is no longer obtained by subtracting two nearly equal raw moments (relative error 1.4% at cavity mean 50 and
  5.1% at 100, with variance 1e-6, in 0.3.2; now 1e-12). Two independent integrals are computed, one in w (nu >= 1) and one in log w,
  with window bounds that adapt to nu and to the cavity (the fixed lower bound -40 of the log-w fallback lost mass for small nu); if
  they disagree the update is rejected and counted (`n_quad_disagree`), never resolved by trusting one of them. Checked against
  60-digit references on 280 cavities and against the analytic normaliser at cavity mean 0 for every nu > 0.
* **Convergence requires a stable evidence.** New argument `tol_logP` (default 1e-6): besides the site tolerance, the log probability
  must change by less than `tol_logP` between sweeps (`converged_logP`, `last_dlogP`). Without it the Gaussian-Gamma EP could stop
  before the evidence had settled (default `tol = 1e-3`), and its value depended on `eps_frac` by up to 0.08 nat (m = 512, rho = .25,
  nu = 20, u = -2); now 3e-12. `tol_logP = Inf` restores the previous rule.
* **The stopping measure uses the undamped proposal**, so that a very small damping cannot make it small by itself
  (`damping = 1e-6` declared convergence after one sweep with the wrong value). With `damping = 1` nothing changes.
* **Finite checks.** Gaussian-Gamma EP checks every moment and site parameter before modifying the state and skips (and counts, in
  `n_nonfinite`) non-finite updates; `converged` is never TRUE with a non-finite log probability. Variance floors and global Gamma
  clippings are counted (`n_vz_floor`, `n_vlam_floor`, `n_gamma_clip`, `n_w_var_floor`, `n_probit_var_floor`) and trigger the
  safeguard warning.
* **Arguments are validated** (`fd_eps`, `max_sweeps`, `tol_logP`, `min_cavity_precision`, `min_denom`, `df`, `damping`, logical flags).
  `fd_eps = 0` used to be accepted and returned `NaN` with `converged = TRUE`.
* **The object records `version` and `settings`**, to be stored with the results.
* Tests: `test-wsite.R` (analytic and high-precision references), `test-safeguards.R`; the parity tests request `tol_logP = Inf`
  to reproduce the stopping rule of the original R code.
* Documentation: removed the claim that the Gaussian-Gamma EP attains "about 1e-4 in log scale"; `converged` is not a certificate of accuracy.

# epmvt 0.3.2

* **w-site quadrature guards.** The direct method now integrates on a window around the mode of the (strongly log-concave)
  integrand, which cannot miss a narrow peak, and cross-checks it against the infinite-range integral. Any integral whose
  estimated error exceeds 1e-6 of its value is rejected. Cases that v0.3.1 integrated wrongly while reporting success
  (e.g. cavity mean 1, sd 1e-3: error up to 33 nat) are now correct or declared failed; disagreements and uses of the
  log-w fallback are counted (`n_quad_disagree`, `n_quad_fallback`).
* **Convergence now requires no skipped update in the last sweep**: a skipped site contributes 0 to the change used by the
  criterion, so the tolerance could be met with sites not updated (e.g. all 20 skipped, log P = 0, "converged"). `converged_delta`
  gives the tolerance criterion alone and `n_skipped_last_sweep` the skipped updates of the last sweep.
* **Skip counters by cause** (structured): `n_skipped_cavity`, `n_skipped_moments`, `n_skipped_update` (likelihood sites);
  `n_skipped_w_cavity`, `n_skipped_w_quad`, `n_skipped_w_update` (w-site); `n_backtrack`.
* The w-site is legitimately inactive when every threshold is zero (kappa = 0: flat cavity). It is counted in `n_w_inactive`
  and neither warns nor blocks convergence.

# epmvt 0.3.1

* The default tolerance now depends on the method: `1e-4` for `"structured"` and `1e-3` for `"gg"`.
  The Gaussian-Gamma finite differences make `1e-4` fluctuate around the noise level on ill-conditioned
  matrices, so the number of sweeps (and sometimes convergence) depended on rounding. The values of
  `log_prob` agree to about 1e-9 either way; at `1e-3` the largest observed difference from a fully converged
  run was 5e-4 nat.

# epmvt 0.3.0

* `pmvt_ep()` now returns the internal run time (`$time`: total, setup, iterations, measured in C++).
* New `trace = TRUE` option: `$trace` holds, sweep by sweep, the largest site change, the EP
  log-probability if stopped at that sweep, and the elapsed time.
* New `epmvt_stats()` returns the run statistics (method, log probability, convergence, number of
  sweeps, last change, times, skipped updates, epsilon*) as a one-row data frame, for stacking over a study.
* `print()` shows the convergence criterion and the run time.

# epmvt 0.2.0

* New `tol_type = "relative"` (default): scale-free convergence criterion. The v0.1
  absolute criterion remains available with `tol_type = "absolute"`.
* Both methods now share the same defaults (`max_sweeps = 100`, `tol = 1e-4` (relative), `damping = 1`,
  `eps_frac = 0.5`).
* Structured EP: the site constants `log Z_i` are recomputed at the damped parameters
  (zeroth-moment consistency) instead of interpolating the undamped value.
  Results with `damping = 1` are unchanged.
* `pmvt_ep()` warns on non-convergence and when numerical safeguards (skipped updates,
  floored cavities) were triggered. Counters are returned in `$diagnostics`.

# epmvt 0.1.0

* First release: faithful C++ port of the research code (Gaussian-Gamma and structured
  Gaussian EP), validated against the original R implementations.
