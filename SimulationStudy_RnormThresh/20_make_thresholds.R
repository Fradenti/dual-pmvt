# Creates the random threshold vectors of the second study once and saves them in Thresholds/.
# For each dimension m: n_u standard normal vectors z. The threshold vector of grid point sigma is u = sigma * z, so
# u_i ~ N(0, sigma^2) independently over the coordinates and the three grid points differ only by the scale.
# Every method reads the same vectors.
source("settings.R")
dir.create("Thresholds", showWarnings = FALSE)

set.seed(seed_thr)
z <- lapply(m_grid, function(m) matrix(rnorm(m * n_u), m, n_u))
names(z) <- m_grid
saveRDS(z, "Thresholds/thresholds.RDS")
cat("saved", n_u, "threshold vectors for m =", paste(m_grid, collapse = ", "), "\n")
