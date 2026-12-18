# Settings of the second study: random thresholds around the origin, on the matrices of scenarios A, B and C

# matrices (same as in the first study: same seeds, so the matrices are identical)
m_grid  <- c(64, 256, 512)               # dimensions
df_grid <- c(5, 20)                      # degrees of freedom
rho_A   <- c(0.25, 0.50, 0.75)           # scenario A: constant correlation
seeds_B <- c(1, 2, 3)                    # scenario B: one seed per dimension in m_grid
seeds_C <- c(1123, 2123, 3123)           # scenario C: one seed per dimension in m_grid

# thresholds
sigma_grid <- c(0.01, 0.5, 1)   # the three grid points sigma1, sigma2, sigma3: thresholds u_i = sigma * z_i, z_i ~ N(0, 1)
n_u        <- 1                 # random threshold vectors per sigma (the same for every method and every matrix of the same m)
n_rep_u    <- 30                # runs of MET, TLR, SOV on each vector (different Monte Carlo seeds)
n_rep_u_EP <- 30                # runs of the EP methods on each vector (deterministic: only the timing changes, 5 is enough)
seed_thr   <- 2024              # seed of the threshold vectors

# n_u = 1,  n_rep_u = 30: 30 runs on the same random vector (default)
# n_u = 30, n_rep_u = 1 : one run on each of 30 random vectors
# If you change n_u, run 20_make_thresholds.R again and delete Results/.

# Monte Carlo sizes of the competitors
B_MET <- 10000      # MET
N_TLR <- 500        # TLR
N_SOV <- 500        # SOV

# Site tolerance of the EP methods (relative change of the site parameters in a sweep). The same value is used for both methods: Gaussian-Gamma EP and structured Gaussian EP.
# The tolerance on the change of the log probability between sweeps is the default of the package (tol_logP = 1e-6) for both.
ep_tol <- 1e-3
