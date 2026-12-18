# Numerical parity with the original pure-R implementations (kept in inst/reference).
# Legacy settings are requested explicitly: absolute tolerance on the site parameters and tol_logP = Inf (no condition on the stability
# of the log probability), which reproduces the stopping rule of the original R code; the current defaults differ.
ref_dir <- system.file("reference", package = "epmvt")
skip_if(ref_dir == "", "reference implementations not installed")

load_ref <- function(f) { e <- new.env(); sys.source(file.path(ref_dir, f), e); e }
r_gg  <- load_ref("ref_gg.R")
r_log <- load_ref("ref_sg_logw.R")
r_stb <- load_ref("ref_sg_stable.R")

cases <- list(
  list(S = outer(1:8, 1:8, function(i, j) 0.4^abs(i - j)), m = 8),
  list(S = { S <- matrix(0.5, 40, 40); diag(S) <- 1; S }, m = 40),
  list(S = { set.seed(1); A <- matrix(rnorm(2 * 30^2), 60, 30); stats::cov2cor(crossprod(A)) }, m = 30)
)

test_that("Gaussian-Gamma EP matches the R implementation", {
  for (cs in cases) for (df in c(5, 20)) for (u0 in c(-2, 0, 2)) {
    u <- rep(u0, cs$m)
    a <- r_gg$ep_tmvt_dual(cs$S, u, df, eps_frac = .5, max_sweeps = 50, damping = 1, tol = 1e-3)
    b <- pmvt_ep(cs$S, u, df, method = "gg", tol = 1e-3, tol_type = "absolute", tol_logP = Inf, max_sweeps = 50, warn = FALSE)
    expect_equal(b$log_prob, a$log_Z_EP, tolerance = 1e-7)
  }
})

test_that("structured EP ('auto') matches the stable R implementation", {
  for (cs in cases) for (df in c(5, 20)) for (u0 in c(-2, 0, 2)) {
    u <- rep(u0, cs$m)
    a <- r_stb$ep_tmvt_dual_structured_wsite_stable(cs$S, u, df, eps_frac = .5, max_sweeps = 100,
                                                    damping = 1, tol = 1e-2)
    b <- pmvt_ep(cs$S, u, df, method = "structured", tol = 1e-2, tol_type = "absolute", tol_logP = Inf, warn = FALSE)
    expect_equal(b$log_prob, a$log_Z_EP, tolerance = 1e-7)
    expect_equal(b$sweeps, a$sweeps)
    expect_equal(b$converged, a$converged)
  }
})

test_that("structured EP ('logw', damping 0.7) matches the non-stable R implementation", {
  for (cs in cases[1:2]) for (df in c(5, 20)) for (u0 in c(-2, 2)) {
    u <- rep(u0, cs$m)
    # v0.2 recomputes the site constants at the damped parameters, the R code interpolated
    # them; the two coincide at the fixed point, so compare at a tight tolerance
    a <- r_log$ep_tmvt_dual_structured_wsite(cs$S, u, df, eps_frac = .1, max_sweeps = 200,
                                             damping = .7, tol = 1e-9)
    b <- pmvt_ep(cs$S, u, df, method = "structured", w_site_method = "logw", eps_frac = .1,
                 max_sweeps = 200, damping = .7, tol = 1e-9, tol_type = "absolute", tol_logP = Inf, warn = FALSE)
    expect_equal(b$log_prob, a$log_Z_EP, tolerance = 1e-6)
  }
})

test_that("non-constant u and the use_eigen = FALSE branch agree with R", {
  S <- cases[[1]]$S; u <- seq(-1, 1, length.out = 8)
  a <- r_gg$ep_tmvt_dual(S, u, 7, eps_frac = .5, use_eigen = FALSE, max_sweeps = 50, damping = 1, tol = 1e-3)
  b <- pmvt_ep(S, u, 7, method = "gg", use_eigen = FALSE, tol = 1e-3, tol_type = "absolute", tol_logP = Inf, max_sweeps = 50, warn = FALSE)
  expect_equal(b$log_prob, a$log_Z_EP, tolerance = 1e-7)
})
