# High-precision references (mpmath, 60 digits, integration in log w) for the tilted w-site density
# h(w) ∝ N(w; mc, vc) p_w(w): columns mc, vc, df, logZ, mean, var.
wref <- matrix(c(
  c(100, 1e-06, 5, -24978.7551512406, 99.9995000425, 9.99994999625e-07),
  c(50, 1e-06, 5, -6231.62148949231, 49.99975008125, 9.99994998425e-07),
  c(10, 0.001, 1, -50.1763410528612, 9.99000999000999, 0.000999000999000999),
  c(1, 1e-06, 1, -0.725791352644977, 0.999999000001, 9.99999000001e-07),
  c(1, 1e-06, 5, 0.199187139781164, 0.999999000013, 9.99991000061e-07),
  c(1, 1e-06, 20, 0.917151630746426, 0.999999000057997, 9.99961001425953e-07),
  c(-5, 1e-06, 5, -12500065.2586812, 9.99999759998925e-07, 1.99999855999405e-13),
  c(-1, 0.001, 20, -585.572781282127, 0.0195894024251855, 1.88019545991775e-05),
  c(0, 10, 0.5, -2.11581146890018, 0.617080884112491, 0.45254451579628),
  c(10, 0.1, 100, -383.243522626138, 1.50773245704829, 0.0064996170979265),
  c(-1, 0.1, 0.1, -5.17558034724694, 0.00913347217803731, 0.000774528024549944),
  c(1, 10, 0.01, -2.12795694581246, 0.0484580125385807, 0.132613650601339),
  c(-5, 0.001, 100, -12938.5428361612, 0.0199119050880724, 3.94745361648692e-06),
  c(0, 0.001, 0.01, 2.47737442896179, 0.00039360916049987, 9.84497182977058e-06),
  c(100, 0.001, 20, -97941.1864159006, 98.0394056859257, 0.00098039025687321),
  c(-1, 1000.0, 1, -4.37461322730743, 0.797123009094042, 0.362799580691447)
), ncol = 6, byrow = TRUE)
# (the same table, and the 280-cavity grid it comes from, were produced by hp_wsite.py in the audit follow-up)

check_case <- function(row, method) {
  d <- epmvt:::w_tilt_cpp(row[1], row[2], row[3], method)
  expect_equal(d[1], 1, info = paste(row[1:3], collapse = " "))
  expect_lt(abs(d[2] - row[4]), 1e-7 + 1e-13 * abs(row[4]))          # log Z
  expect_lt(abs(d[3] - row[5]) / sqrt(row[6]), 1e-6)                 # mean, in standard deviations
  expect_lt(abs(d[4] / row[6] - 1), 1e-5)                            # variance, relative
}

test_that("w-site moments match the analytic identity at mc = 0, vc = 1, for every nu > 0 and every method", {
  for (nu in c(0.01, 0.1, 0.5, 1, 5, 20)) for (method in 0:2) {
    d <- epmvt:::w_tilt_cpp(0, 1, nu, method)
    ew <- gamma((nu + 1) / 2) / gamma(nu / 2) * sqrt(2 / (nu + 1)); ew2 <- nu / (nu + 1)
    expect_equal(d[1], 1)
    expect_equal(d[2], nu / 2 * log(nu / (nu + 1)) - 0.5 * log(2 * pi), tolerance = 1e-12)
    expect_equal(d[3], ew, tolerance = 1e-9); expect_equal(d[4], ew2 - ew^2, tolerance = 1e-8)
  }
})

test_that("w-site moments match high-precision references, also on very narrow cavities (no cancellation in the variance)", {
  for (i in seq_len(nrow(wref))) for (method in 0:2) {
    if (method == 1 && wref[i, 3] < 1) next                         # 'direct' falls back to log w when nu < 1: same code path as method 2
    check_case(wref[i, ], method)
  }
  # mc = 50 and 100 with vc = 1e-6: the raw-moment version lost 1.4% and 5.1% of the variance
  for (mc in c(50, 100)) expect_lt(abs(epmvt:::w_tilt_cpp(mc, 1e-6, 5, 0)[4] / 1e-6 / (1 / (1 + 5e-6)) - 1), 1e-4)
})

test_that("a cavity the quadrature cannot resolve is declared failed, never silently wrong (needle at the boundary)", {
  ref <- -1250000076.77161       # mc = -50, vc = 1e-6, df = 5
  for (method in 0:2) { d <- epmvt:::w_tilt_cpp(-50, 1e-6, 5, method); expect_true(d[1] == 0 || abs(d[2] - ref) < 1e-3) }
})

test_that("a variance below 1e-14 is floored and flagged", {
  d <- epmvt:::w_tilt_cpp(-5, 1e-6, 0.01, 0)
  expect_equal(d[1], 1); expect_equal(d[7], 1); expect_equal(d[4], 1e-14)
  expect_equal(epmvt:::w_tilt_cpp(0.5, 0.1, 5, 0)[7], 0)
})

test_that("on ordinary states the two independent integrals agree (no disagreement, no fallback)", {
  for (cs in list(c(0.5, 0.1, 5), c(1, 0.01, 20), c(0.2, 1, 100), c(2, 10, 5))) {
    d <- epmvt:::w_tilt_cpp(cs[1], cs[2], cs[3], 0); expect_equal(d[1], 1); expect_equal(d[5], 0); expect_equal(d[6], 0)
  }
})
