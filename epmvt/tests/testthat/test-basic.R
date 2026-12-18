test_that("close to mvtnorm for small problems", {
  skip_if_not_installed("mvtnorm")
  S <- outer(1:8, 1:8, function(i, j) 0.4^abs(i - j))
  for (method in c("structured", "gg")) {
    set.seed(1)
    ref <- log(as.numeric(mvtnorm::pmvt(upper = rep(0.5, 8), df = 5, sigma = S,
                  algorithm = mvtnorm::GenzBretz(maxpts = 1e5, abseps = 1e-8, releps = 1e-6))))
    expect_equal(pmvt_ep(S, rep(0.5, 8), 5, method = method)$log_prob, ref, tolerance = 0.02)
  }
})

test_that("input validation", {
  S <- diag(3)
  expect_error(pmvt_ep(S, 1:2, 5), "length")
  expect_error(pmvt_ep(S, rep(0, 3), -1), "df")
  expect_error(pmvt_ep(S, rep(0, 3), 5, damping = 2), "damping")
  expect_error(pmvt_ep(matrix(c(1, 2, 2, 1), 2), c(0, 0), 5), "positive definite")
  expect_error(pmvt_ep(matrix(c(1, .1, .2, 1), 2), c(0, 0), 5), "symmetric")
})

test_that("output structure and monotonicity in u", {
  S <- matrix(.3, 10, 10); diag(S) <- 1
  a <- pmvt_ep(S, rep(0, 10), 5); b <- pmvt_ep(S, rep(1, 10), 5)
  expect_s3_class(a, "epmvt"); expect_true(a$converged)
  expect_lt(a$log_prob, b$log_prob)
  expect_output(print(a), "EP approximation")
})

test_that("relative and absolute criteria agree on the value; defaults converge", {
  S <- matrix(.5, 30, 30); diag(S) <- 1
  for (method in c("structured", "gg")) {
    r1 <- pmvt_ep(S, rep(-1, 30), 5, method = method)
    r2 <- pmvt_ep(S, rep(-1, 30), 5, method = method, tol = 1e-6, max_sweeps = 300, warn = FALSE)
    expect_true(r1$converged)
    expect_equal(r1$log_prob, r2$log_prob, tolerance = 1e-3)
  }
})

test_that("warnings are raised on non-convergence", {
  S <- matrix(.5, 30, 30); diag(S) <- 1
  expect_warning(pmvt_ep(S, rep(-2, 30), 5, max_sweeps = 1), "did not converge")
  expect_silent(pmvt_ep(S, rep(-2, 30), 5))
})

test_that("damping does not change the fixed point", {
  S <- matrix(.5, 30, 30); diag(S) <- 1
  a <- pmvt_ep(S, rep(-2, 30), 5, tol = 1e-9, max_sweeps = 300)
  b <- pmvt_ep(S, rep(-2, 30), 5, damping = .5, tol = 1e-9, max_sweeps = 300)
  expect_equal(a$log_prob, b$log_prob, tolerance = 1e-6)
})

test_that("run statistics and trace are returned", {
  S <- matrix(.5, 30, 30); diag(S) <- 1
  for (method in c("structured", "gg")) {
    r <- pmvt_ep(S, rep(-1, 30), 5, method = method, trace = TRUE)
    expect_true(all(c("total", "setup", "iterations") %in% names(r$time)))
    expect_true(r$time[["total"]] >= r$time[["iterations"]] && r$time[["iterations"]] > 0)
    expect_equal(nrow(r$trace), r$sweeps)
    expect_equal(r$trace$sweep, seq_len(r$sweeps))
    expect_equal(tail(r$trace$log_prob, 1), r$log_prob, tolerance = 1e-10)  # path ends at the answer
    expect_equal(tail(r$trace$delta, 1), r$last_delta)
    expect_true(all(diff(r$trace$elapsed) >= 0))
    expect_null(pmvt_ep(S, rep(-1, 30), 5, method = method)$trace)
    st <- epmvt_stats(r)
    expect_equal(nrow(st), 1); expect_equal(st$sweeps, r$sweeps)
  }
  expect_equal(nrow(epmvt_stats(list(pmvt_ep(S, rep(0, 30), 5), pmvt_ep(S, rep(0, 30), 5, method = "gg")))), 2)
})

test_that("skipped updates prevent convergence from being declared", {
  S <- matrix(.5, 20, 20); diag(S) <- 1
  r <- suppressWarnings(pmvt_ep(S, rep(-1, 20), 5, min_cavity_precision = 1e6))
  expect_false(r$converged); expect_true(r$converged_delta); expect_gt(r$n_skipped_last_sweep, 0)
  expect_warning(expect_warning(pmvt_ep(S, rep(-1, 20), 5, min_cavity_precision = 1e6), "skipped in the last sweep"), "safeguards")
  ok <- pmvt_ep(S, rep(-1, 20), 5)
  expect_true(ok$converged); expect_equal(ok$n_skipped_last_sweep, 0)
  g <- suppressWarnings(pmvt_ep(S, rep(-1, 20), 5, method = "gg")); expect_true(g$converged)
})

test_that("at u = 0 the w-site is inactive by design: counted apart, no warning, convergence not blocked", {
  S <- matrix(.5, 20, 20); diag(S) <- 1
  expect_silent(r <- pmvt_ep(S, rep(0, 20), 5))
  expect_true(r$converged); expect_gt(r$diagnostics$n_w_inactive, 0); expect_equal(r$diagnostics$n_skipped_w, 0)
  # and the value coincides with the Gaussian-Gamma EP (both reduce to the Gaussian orthant EP) and does not depend on df
  g <- pmvt_ep(S, rep(0, 20), 5, method = "gg"); expect_equal(r$log_prob, g$log_prob, tolerance = 1e-3)
  expect_equal(pmvt_ep(S, rep(0, 20), 20)$log_prob, r$log_prob, tolerance = 1e-8)
  # one non-zero threshold is enough to activate w
  u <- rep(0, 20); u[1] <- 1; expect_equal(pmvt_ep(S, u, 5)$diagnostics$n_w_inactive, 0)
})
