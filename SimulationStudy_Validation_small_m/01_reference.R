# Reference values: log P(T <= u) for every matrix, degree of freedom and threshold of the study, by quadrature (exact.R).
# One file per matrix and df in Reference/ (existing files are skipped); the whole table is saved in Reference/reference.RDS.
# Roughly 0.3 s per probability in dimension 4 (a few minutes in total), a few milliseconds in dimension 2.
source("settings.R"); source("exact.R")
check_design("Reference", ignore = "ep_tol")
manifest <- read.csv("Matrices/manifest.csv")
for (i in seq_len(nrow(manifest))) for (df in df_grid) {
  file <- file.path("Reference", sprintf("%s_df%d.RDS", manifest$id[i], df))
  if (file.exists(file)) { cat("exists, skipped:", file, "\n"); next }
  Sigma <- readRDS(file.path("Matrices", paste0(manifest$id[i], ".RDS"))); m <- nrow(Sigma)
  cat(format(Sys.time(), "%H:%M:%S"), manifest$id[i], "df =", df, "\n")
  res <- lapply(thresholds_for(m), function(th) {
    t0 <- proc.time()[["elapsed"]]; p <- t_cdf_gl(th$u, Sigma, df)
    data.frame(matrix = manifest$id[i], scenario = manifest$scenario[i], m = m, rho = manifest$rho[i], df = df, thr_type = th$thr_type,
               thr_id = th$thr_id, thr_value = th$thr_value, vector_id = th$vector_id, thr_key = th$thr_key,
               p_exact = p, logP_exact = log(p), time = proc.time()[["elapsed"]] - t0) })
  saveRDS(do.call(rbind, res), file)
}
files <- list.files("Reference", pattern = "_df[0-9]+\\.RDS$", full.names = TRUE)
ref <- do.call(rbind, lapply(files, readRDS)); ref <- ref[order(ref$matrix, ref$df, ref$thr_key), ]
saveRDS(ref, "Reference/reference.RDS")
cat("saved", nrow(ref), "reference values; smallest probability:", format(min(ref$p_exact), digits = 3), "\n")
