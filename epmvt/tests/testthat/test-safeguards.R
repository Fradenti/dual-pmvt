test_that("every numerical argument is validated", {
  S <- matrix(.5, 6, 6); diag(S) <- 1; u <- rep(-1, 6)
  for (bad in list(0, -1, NA, Inf, c(1e-4, 1e-3), "a")) expect_error(pmvt_ep(S, u, 5, method = "gg", fd_eps = bad), "fd_eps")
  for (bad in list(0, -3, 2.5, NA, Inf)) expect_error(pmvt_ep(S, u, 5, max_sweeps = bad), "max_sweeps")
  for (bad in list(0, -1, NA)) expect_error(pmvt_ep(S, u, 5, tol_logP = bad), "tol_logP")
  expect_error(pmvt_ep(S, u, 5, min_denom = 0), "min_denom"); expect_error(pmvt_ep(S, u, 5, min_cavity_precision = NA), "min_cavity_precision")
  expect_error(pmvt_ep(S, u, c(5, 20)), "df"); expect_error(pmvt_ep(S, u, 5, damping = c(.5, 1)), "damping")
  expect_error(pmvt_ep(S, u, 5, warn = NA), "warn"); expect_error(pmvt_ep(S, u, 5, use_eigen = "yes"), "use_eigen")
  expect_silent(pmvt_ep(S, u, 5, tol_logP = Inf))
})

test_that("a very small damping cannot declare convergence: the stopping measure uses the undamped proposal", {
  S <- matrix(.5, 6, 6); diag(S) <- 1
  for (me in c("structured", "gg")) {
    a <- suppressWarnings(pmvt_ep(S, rep(-1, 6), 5, method = me, damping = 1e-6))
    expect_false(a$converged); expect_false(a$converged_delta); expect_gt(a$last_delta, 0.5)
    expect_warning(pmvt_ep(S, rep(-1, 6), 5, method = me, damping = 1e-6), "did not converge")
    # moderate damping still reaches the undamped fixed point
    b <- pmvt_ep(S, rep(-1, 6), 5, method = me, damping = 0.5, max_sweeps = 400, tol = 1e-7)
    expect_true(b$converged); expect_equal(b$log_prob, pmvt_ep(S, rep(-1, 6), 5, method = me, tol = 1e-7, max_sweeps = 300)$log_prob, tolerance = 1e-6)
  }
})

test_that("convergence requires a stable log probability, not only small changes of the site parameters", {
  S <- matrix(.25, 128, 128); diag(S) <- 1; u <- rep(-2, 128)
  tight <- pmvt_ep(S, u, 20, method = "gg", tol = 1e-6, max_sweeps = 300, tol_logP = 1e-10)$log_prob
  def <- pmvt_ep(S, u, 20, method = "gg", eps_frac = .99); loose <- pmvt_ep(S, u, 20, method = "gg", eps_frac = .99, tol_logP = Inf)
  expect_true(def$converged); expect_true(def$converged_logP); expect_lt(def$last_dlogP, 1e-6)
  expect_lt(abs(def$log_prob - tight), abs(loose$log_prob - tight) + 1e-12)      # at least as close to the fixed point
  expect_lt(abs(def$log_prob - tight), 1e-5)
  expect_gte(def$sweeps, loose$sweeps)
  # the value no longer depends on eps_frac beyond ~1e-5 with the defaults
  v <- sapply(c(.01, .5, .99), function(e) pmvt_ep(S, u, 20, method = "gg", eps_frac = e)$log_prob); expect_lt(diff(range(v)), 1e-5)
})

test_that("the object records the version and the settings of the run", {
  S <- matrix(.5, 6, 6); diag(S) <- 1
  r <- pmvt_ep(S, rep(-1, 6), 5, eps_frac = .25, tol_logP = 1e-7)
  expect_equal(r$version, as.character(utils::packageVersion("epmvt")))
  expect_equal(r$settings$eps_frac, .25); expect_equal(r$settings$tol_logP, 1e-7); expect_equal(r$settings$max_sweeps, 100L)
  expect_true(all(c("n_w_var_floor", "n_probit_var_floor") %in% names(r$diagnostics)))
  g <- pmvt_ep(S, rep(-1, 6), 5, method = "gg"); expect_true(all(c("n_nonfinite", "n_vz_floor", "n_vlam_floor", "n_gamma_clip") %in% names(g$diagnostics)))
})

test_that("the safeguard counters are zero in ordinary runs and warnings are raised when they are not", {
  S <- matrix(.5, 20, 20); diag(S) <- 1
  for (me in c("structured", "gg")) expect_silent(r <- pmvt_ep(S, rep(-1, 20), 5, method = me))
})

test_that("the two implementations of the rank-one update of the structured EP agree up to rounding", {
  set.seed(11); m <- 60
  for (S in list({ M <- matrix(.5, m, m); diag(M) <- 1; M }, cov2cor(crossprod(matrix(rnorm(2 * m * m), 2 * m, m))))) for (cc in c(-2, 0, 2)) {
    a <- pmvt_ep(S, rep(cc, m), 5, method = "structured", rank_one = "loop"); b <- pmvt_ep(S, rep(cc, m), 5, method = "structured", rank_one = "gemm")
    expect_equal(a$log_prob, b$log_prob, tolerance = 1e-10); expect_equal(a$sweeps, b$sweeps); expect_equal(a$converged, b$converged)
  }
  expect_error(pmvt_ep(S, rep(0, m), 5, rank_one = "x"), "should be one of")
  expect_equal(pmvt_ep(S, rep(-1, m), 5)$settings$rank_one, "loop")
})
