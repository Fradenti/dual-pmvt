# epmvt

Expectation Propagation for multivariate Student-*t* lower-orthant probabilities
via a dual hierarchical probit representation. Core routines in C++ (RcppArmadillo).

```r
library(epmvt)
m <- 64; Sigma <- matrix(0.5, m, m); diag(Sigma) <- 1
pmvt_ep(Sigma, u = rep(0.5, m), df = 5)                 # structured Gaussian EP
pmvt_ep(Sigma, u = rep(0.5, m), df = 5, method = "gg")  # Gaussian-Gamma EP
```

Version 0.1.0 is a faithful port of the pure-R research code: `tests/testthat/test-parity.R`
checks agreement with the original implementations (kept in `inst/reference/`).
Returned objects carry `converged`, `sweeps` and the number of skipped site updates.
