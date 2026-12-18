# Settings of the third study: everything is evaluated at the origin, u = 0

# matrices (same as in the first study: same seeds, so the matrices are identical)
m_grid  <- c(64, 256, 512)               # dimensions
df_grid <- c(5, 20)                      # degrees of freedom (at u = 0 the probability does not depend on them)
rho_A   <- c(0.25, 0.50, 0.75)           # scenario A: constant correlation
seeds_B <- c(1, 2, 3)                    # scenario B: one seed per dimension in m_grid
seeds_C <- c(1123, 2123, 3123)           # scenario C: one seed per dimension in m_grid

eps_grid <- c(0.01, 0.25, 0.50, 0.75, 0.99)   # eps_frac of the EP methods (dualepis uses eps = 1 / eps_frac)

n_rep    <- 30      # replicates of MET, TLR, SOV
n_rep_EP <- 30      # replicates of the EP methods (deterministic: only the timing changes, 5 is enough)

# Monte Carlo sizes of the competitors
B_MET <- 10000      # MET
N_TLR <- 500        # TLR
N_SOV <- 500        # SOV

# Site tolerance of the EP methods (relative change of the site parameters in a sweep). The same value is used for both methods: Gaussian-Gamma EP and structured Gaussian EP.
# The tolerance on the change of the log probability between sweeps is the default of the package (tol_logP = 1e-6) for both.
ep_tol <- 1e-3
