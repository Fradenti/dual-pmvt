# Re-runs, with damping 0.8 and 0.5, the EP runs that did not converge (Output/tables/excluded_runs.csv) and compares them with the reference value.
# The default settings of the package are used in the other scripts; this script only documents what happens with a damped EP update.
source("functions.R")
ex <- read.csv("Output/tables/excluded_runs.csv")
if (!nrow(ex)) { cat("no run to re-run\n"); quit(save = "no") }
res <- NULL
for (i in seq_len(nrow(ex))) { r <- ex[i, ]; Sigma <- readRDS(file.path("Matrices", paste0(r$matrix, ".RDS")))
  th <- thresholds_for(r$m); u <- th[[which(vapply(th, function(t) t$thr_type == r$thr_type && abs(t$thr_value - r$thr_value) < 1e-12 && identical(as.integer(t$vector_id), as.integer(r$vector_id)), NA))]]$u
  for (dp in c(0.8, 0.5)) { f <- suppressWarnings(epmvt::pmvt_ep(Sigma, u, r$df, method = if (r$method == "EP1") "gg" else "structured", damping = dp))
    res <- rbind(res, data.frame(method = r$method, matrix = r$matrix, df = r$df, thr_type = r$thr_type, thr_value = r$thr_value, damping = dp, logP = f$log_prob, logP_exact = r$logP_exact,
                                 error = f$log_prob - r$logP_exact, converged = f$converged, sweeps = f$sweeps)) } }
write.csv(res, "Output/tables/rerun_failures.csv", row.names = FALSE); print(res, digits = 4, row.names = FALSE)
