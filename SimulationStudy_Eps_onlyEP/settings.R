# Settings of the fourth study: the two EP methods for the Student-t, varying the thresholds and eps_frac

# matrices (same as in the first study: same seeds, so the matrices are identical)
m_grid  <- c(64, 256, 512)               # dimensions
df_grid <- c(5, 20)                      # degrees of freedom
rho_A   <- c(0.25, 0.50, 0.75)           # scenario A: constant correlation
seeds_B <- c(1, 2, 3)                    # scenario B: one seed per dimension in m_grid
seeds_C <- c(1123, 2123, 3123)           # scenario C: one seed per dimension in m_grid

# thresholds and eps_frac
c_grid   <- seq(-2, 2, length.out = 11)       # thresholds: u = c * (1, ..., 1), as in the first study
eps_grid <- c(0.01, 0.25, 0.50, 0.75, 0.99)   # eps_frac, the fraction of the smallest eigenvalue used as epsilon*

# replicates of the EP methods: as in the other studies. They are deterministic, so replicates only give the timing (5 would be enough)
n_rep_EP <- 30

# folder of the first study (scenarios A, B, C): its MET results are the benchmark of 10_collect.R and 11_plots.R (used only there)
abc_dir <- "../SimulationStudy_ABC"

# Site tolerance of the EP methods (relative change of the site parameters in a sweep). The same value is used for both methods: Gaussian-Gamma EP and structured Gaussian EP.
# The tolerance on the change of the log probability between sweeps is the default of the package (tol_logP = 1e-6) for both.
ep_tol <- 1e-3
