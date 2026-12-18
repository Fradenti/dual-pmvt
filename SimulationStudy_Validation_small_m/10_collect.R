# Collects the results of EP1 and EP2, merges them with the reference values (Reference/reference.RDS) and computes the errors of every run:
#   delta   = log p_hat - log p_0                       (signed difference of the log probabilities; negative = underestimation)
#   abs_err = |delta|                                    (absolute error in log probability)
#   dlog    = delta / |log p_0|                          (relative error on the log scale)
#   dp      = (p_hat - p_0) / p_0 = exp(delta) - 1       (relative error on the probability scale)
# Writes Output/collected.RDS and the tables Output/tables/accuracy_by_setting.csv (by type, rho, m, df, kind of threshold and method)
# and accuracy_overall.csv (by type, m, kind of threshold and method).
source("settings.R"); source("exact.R")
check_design("Reference", ignore = "ep_tol"); check_design("Results")
dir.create("Output/tables", recursive = TRUE, showWarnings = FALSE)
rbind_fill <- function(l) { l <- Filter(Negate(is.null), l); cols <- unique(unlist(lapply(l, names))); do.call(rbind, lapply(l, function(d) { d[setdiff(cols, names(d))] <- NA; d[cols] })) }
by_group <- function(x, keys, f) { out <- do.call(rbind, lapply(split(x, x[keys], drop = TRUE), function(g) data.frame(g[1, keys, drop = FALSE], f(g)))); rownames(out) <- NULL; out }

ref <- readRDS("Reference/reference.RDS")
files <- list.files("Results", pattern = "^EP[12]_[ABC]\\.RDS$", full.names = TRUE)
if (!length(files)) stop("no EP results found in Results/: run 02_EP1.R and 03_EP2.R first")
ep <- rbind_fill(lapply(files, readRDS))
d <- merge(ep, ref[, c("matrix", "df", "thr_key", "p_exact", "logP_exact")], by = c("matrix", "df", "thr_key"))
if (nrow(d) != nrow(ep)) warning(nrow(ep) - nrow(d), " EP runs have no reference value")
d$delta <- d$logP - d$logP_exact; d$abs_err <- abs(d$delta); d$dlog <- d$delta / abs(d$logP_exact); d$dp <- expm1(d$delta)
d$ok <- is.finite(d$logP) & d$converged %in% TRUE        # usable runs: converged and finite; the others are counted and listed, and excluded from the summaries and figures
saveRDS(d, "Output/collected.RDS")
ex <- d[!d$ok, c("method", "matrix", "m", "df", "thr_type", "thr_value", "vector_id", "logP", "logP_exact", "converged", "sweeps", "note")]
write.csv(ex, "Output/tables/excluded_runs.csv", row.names = FALSE)
if (nrow(ex)) { cat("Runs that did not converge or are not finite (excluded from the summaries and figures, see Output/tables/excluded_runs.csv):", nrow(ex), "\n"); print(ex[, 1:8], row.names = FALSE) }

f <- function(g) { n_all <- nrow(g); g <- g[g$ok, ]; data.frame(runs = n_all, excluded = n_all - nrow(g),
                            median_abs_err = median(g$abs_err, na.rm = TRUE), max_abs_err = max(g$abs_err, na.rm = TRUE),
                            median_delta = median(g$delta, na.rm = TRUE), median_dp = median(g$dp, na.rm = TRUE), max_abs_dp = max(abs(g$dp), na.rm = TRUE),
                            median_dlog = median(g$dlog, na.rm = TRUE), max_abs_dlog = max(abs(g$dlog), na.rm = TRUE)) }
d$rho_key <- ifelse(is.na(d$rho), -1, d$rho)
t1 <- by_group(d, c("scenario", "rho_key", "m", "df", "thr_type", "method"), f); names(t1)[names(t1) == "rho_key"] <- "rho"; t1$rho[t1$rho == -1] <- NA
write.csv(t1, "Output/tables/accuracy_by_setting.csv", row.names = FALSE)
t2 <- by_group(d, c("scenario", "m", "thr_type", "method"), f)
write.csv(t2, "Output/tables/accuracy_overall.csv", row.names = FALSE)
cat("EP runs:", nrow(d), "| excluded (not converged or not finite):", sum(!d$ok), "\n")
print(t2[, c("scenario", "m", "thr_type", "method", "runs", "excluded", "median_abs_err", "max_abs_err", "max_abs_dp")], digits = 3, row.names = FALSE)
