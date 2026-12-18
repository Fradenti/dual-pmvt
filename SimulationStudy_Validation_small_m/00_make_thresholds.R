# Creates the random threshold vectors once and saves them in Thresholds/. For each dimension m: n_u standard normal vectors z; the threshold
# vector of grid point sigma is u = sigma * z, so that the three grid points differ only by the scale. Every method reads the same vectors.
source("settings.R")
dir.create("Thresholds", showWarnings = FALSE)
set.seed(seed_thr)
z <- lapply(m_grid, function(m) matrix(rnorm(m * n_u), m, n_u)); names(z) <- m_grid
saveRDS(z, "Thresholds/thresholds.RDS")
cat("saved", n_u, "random vectors for m =", paste(m_grid, collapse = ", "), "\n")
