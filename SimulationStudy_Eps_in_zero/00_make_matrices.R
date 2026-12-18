# Creates all the matrices of the study once and saves them in Matrices/.
# Every method then reads these files, so all methods see exactly the same matrices.
source("settings.R")
dir.create("Matrices", showWarnings = FALSE)

sym <- function(S) (S + t(S)) / 2

make_A <- function(m, rho)  { S <- matrix(rho, m, m); diag(S) <- 1; S }                       # constant correlation
make_B <- function(m, seed) { set.seed(seed); A <- matrix(rnorm(2 * m^2), 2 * m, m); sym(cov2cor(crossprod(A))) }
make_C <- function(m, seed) { set.seed(seed); sym(cov2cor(rWishart(1, m + 3, diag(m))[, , 1])) }  # Wishart

manifest <- NULL
save_matrix <- function(id, scenario, rho, seed, S) {
  saveRDS(S, file.path("Matrices", paste0(id, ".RDS")))
  ev <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  manifest <<- rbind(manifest, data.frame(id = id, scenario = scenario, m = nrow(S), rho = rho, seed = seed,
                                          lambda_min = min(ev), cond = max(ev) / min(ev)))
}

for (m in m_grid) for (rho in rho_A)
  save_matrix(sprintf("A_rho%.2f_m%d", rho, m), "A", rho, NA, make_A(m, rho))
for (i in seq_along(m_grid)) {
  save_matrix(sprintf("B_m%d", m_grid[i]), "B", NA, seeds_B[i], make_B(m_grid[i], seeds_B[i]))
  save_matrix(sprintf("C_m%d", m_grid[i]), "C", NA, seeds_C[i], make_C(m_grid[i], seeds_C[i]))
}
write.csv(manifest, "Matrices/manifest.csv", row.names = FALSE)
print(manifest)
