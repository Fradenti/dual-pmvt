# Settings of the validation study: small dimensions, for which the Student-t probability can be computed to (essentially)
# machine precision, so that both EP implementations can be checked independently of MET (or of any other Monte Carlo method).

# matrices
m_grid  <- c(2, 4)                       # dimensions
df_grid <- c(5, 20)                      # degrees of freedom
rho_A   <- c(0.25, 0.50, 0.75)           # type A: constant correlation
n_B     <- 1                             # type B: number of random matrices per dimension (cov2cor of A'A, A is 2m x m)
n_C     <- 1                             # type C: number of random matrices per dimension (Wishart with m + 3 degrees of freedom)
seeds_B <- seq_len(n_B)                  # one seed per matrix (the matrices differ across dimensions because the dimension changes the draw)
seeds_C <- 1123 + 1000 * (seq_len(n_C) - 1)

# thresholds
c_grid     <- seq(-2, 2, length.out = 11)   # constant thresholds: u = c * (1, ..., 1)
sigma_grid <- c(0.01, 0.5, 1)               # random thresholds: u_i = sigma * z_i, z_i ~ N(0, 1)
n_u        <- 1                             # random vectors z per dimension (the same for every method and every matrix of the same m)
seed_thr   <- 2024                          # seed of the random vectors

# EP methods: deterministic, one run per setting is enough (the default settings of the package are used, eps_frac = 0.5)

# Reference value: tensor-product Gauss-Legendre quadrature (see exact.R)
gl_n       <- 40       # nodes for each Gaussian variable
gl_nw      <- 64       # nodes for the scale variable
gl_trunc   <- 9        # truncation of the Gaussian variables at +-9 (mass neglected: 1e-19)
gl_n_check <- 56       # finer rule used by 04_check_reference.R to certify the accuracy
gl_nw_check <- 96

# Site tolerance of the EP methods (relative change of the site parameters in a sweep). The same value is used for both methods: Gaussian-Gamma EP and structured Gaussian EP.
# The tolerance on the change of the log probability between sweeps is the default of the package (tol_logP = 1e-6) for both.
ep_tol <- 1e-3
