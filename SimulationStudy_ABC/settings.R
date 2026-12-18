# Settings of the study: the three original scenarios of the paper

m_grid  <- c(64, 256, 512)               # dimensions
df_grid <- c(5, 20)                      # degrees of freedom
c_grid  <- seq(-2, 2, length.out = 11)   # thresholds: u = c * (1, ..., 1)
rho_A   <- c(0.25, 0.50, 0.75)           # scenario A: constant correlation
seeds_B <- c(1, 2, 3)                    # scenario B: one seed per dimension in m_grid
seeds_C <- c(1123, 2123, 3123)           # scenario C: one seed per dimension in m_grid

n_rep    <- 30      # replicates of MET, TLR, SOV
n_rep_EP <- 30      # replicates of the EP methods (deterministic: only the timing changes, 5 is enough)

B_MET <- 10000      # Monte Carlo sample size of MET
N_TLR <- 500        # sample size of TLR
N_SOV <- 500        # sample size of SOV

# Site tolerance of the EP methods (relative change of the site parameters in a sweep). The same value is used for both methods: Gaussian-Gamma EP and structured Gaussian EP.
# The tolerance on the change of the log probability between sweeps is the default of the package (tol_logP = 1e-6) for both.
ep_tol <- 1e-3
