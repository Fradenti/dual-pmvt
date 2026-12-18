# Fourth study: errors of EP1 and EP2 against MET, for every threshold and every eps_frac, and all the quantities.
# The MET results are those of the first study (abc_dir in settings.R): same matrices, degrees of freedom and thresholds.
# Sign convention: negative errors = underestimation of the probability.
# On the log probabilities:
#   diff_abs     = logP - logP_MET            error with sign (nat)
#   abs_err      = |diff_abs|                 absolute error (nat)
#   rel_err      = diff_abs / |logP_MET|      relative error with sign
#   abs_rel_err  = |rel_err|                  absolute relative error
# On the probabilities:
#   prob_rel_err = exp(diff_abs) - 1          relative error (P - P_MET) / P_MET
# and   time_ratio = time / time_MET
# EP is deterministic: the replicates of each EP run are averaged and compared with every MET replicate.
source("settings.R")
dir.create("Output/tables", recursive = TRUE, showWarnings = FALSE)

# ---- EP results of this study
files <- file.path("Results", paste0(rep(c("EP1", "EP2"), each = 3), "_", c("A", "B", "C"), ".RDS")); files <- files[file.exists(files)]
if (length(files) == 0) stop("no results found in Results/")
raw <- do.call(rbind, lapply(files, readRDS))
cat("EP results found (rows):\n"); print(table(raw$method, raw$scenario))

# ---- MET results of the first study
metfiles <- file.path(abc_dir, "Results", paste0("MET_", c("A", "B", "C"), ".RDS"))
if (!any(file.exists(metfiles))) stop("MET results of the first study not found: check abc_dir in settings.R (now '", abc_dir, "')")
met <- do.call(rbind, lapply(metfiles[file.exists(metfiles)], readRDS))
met$ukey <- sprintf("%.6f", met$u); met <- met[, c("matrix", "df", "ukey", "replicate", "logP", "time")]
names(met)[5:6] <- c("logP_MET", "time_MET")
raw$ukey <- sprintf("%.6f", raw$u)
raw$rho_ <- ifelse(is.na(raw$rho), "-", sprintf("%.2f", raw$rho)); raw$eps_ <- sprintf("%.2f", raw$eps_frac)

# ---- errors: average the (deterministic) EP replicates, compare with every MET replicate
key <- interaction(raw$method, raw$matrix, raw$df, raw$ukey, raw$eps_, drop = TRUE)
ep <- raw
ep$logP <- ave(ep$logP, key); ep$time <- ave(ep$time, key); ep$sweeps <- ave(ep$sweeps, key, FUN = max)
ep$converged <- ave(as.numeric(ep$converged), key, FUN = min) == 1
ep <- ep[ep$replicate == 1, names(ep) != "replicate"]
d <- merge(ep, met, by = c("matrix", "df", "ukey")); rownames(d) <- NULL
if (nrow(d) == 0) stop("no EP run could be paired with a MET run: do the thresholds and degrees of freedom of the two studies match?")
d$diff_abs     <- d$logP - d$logP_MET
d$rel_err      <- d$diff_abs / abs(d$logP_MET)
d$abs_err      <- abs(d$diff_abs)
d$abs_rel_err  <- abs(d$rel_err)
d$prob_rel_err <- expm1(d$diff_abs)
d$time_ratio   <- d$time / d$time_MET
saveRDS(d, "Output/collected.RDS")

# ---- tables (CSV in Output/tables/)
by_group <- function(x, keys, f) {
  out <- do.call(rbind, lapply(split(x, x[keys], drop = TRUE), function(g) data.frame(g[1, keys, drop = FALSE], f(g))))
  rownames(out) <- NULL; out
}
save_table <- function(t, name, show = TRUE) {
  write.csv(t, file.path("Output/tables", paste0(name, ".csv")), row.names = FALSE)
  if (show) { cat("\n", name, "\n"); print(t, digits = 3, row.names = FALSE) } else cat("saved", name, "\n")
}
rename <- function(t, from, to) { names(t)[names(t) == from] <- to; t }
accuracy <- function(g) {
  ok <- is.finite(g$diff_abs); e <- g$diff_abs[ok]
  data.frame(runs = nrow(g), finite = sum(ok),
             median_error = if (any(ok)) median(e) else NA, median_abs_error = if (any(ok)) median(abs(e)) else NA,
             p90_abs_error = if (any(ok)) unname(quantile(abs(e), 0.9)) else NA, max_abs_error = if (any(ok)) max(abs(e)) else NA,
             median_rel_error = if (any(ok)) median(g$rel_err[ok]) else NA, median_abs_rel_error = if (any(ok)) median(abs(g$rel_err[ok])) else NA,
             median_abs_prob_rel_err = if (any(ok)) median(abs(g$prob_rel_err[ok])) else NA)
}
save_table(rename(by_group(d, c("scenario", "m", "method", "eps_"), accuracy), "eps_", "eps_frac"), "accuracy")
save_table(rename(rename(by_group(d, c("scenario", "rho_", "m", "df", "method", "eps_"), accuracy), "eps_", "eps_frac"), "rho_", "rho"), "accuracy_by_setting", show = FALSE)
save_table(rename(by_group(d, c("scenario", "m", "method", "eps_", "ukey"), accuracy), "eps_", "eps_frac"), "accuracy_by_threshold", show = FALSE)

times <- by_group(raw, c("scenario", "m", "method", "eps_"), function(g) data.frame(median_time = median(g$time, na.rm = TRUE)))
ratio <- by_group(d, c("scenario", "m", "method", "eps_"), function(g) data.frame(median_time_ratio = median(g$time_ratio, na.rm = TRUE)))
save_table(rename(merge(times, ratio, all.x = TRUE), "eps_", "eps_frac"), "times")           # EP time, and ratio to the MET time of the first study

first <- raw[raw$replicate == 1, ]
save_table(rename(by_group(first, c("scenario", "m", "method", "eps_"), function(g) data.frame(
  runs = nrow(g), not_converged = sum(!g$converged, na.rm = TRUE), median_sweeps = median(g$sweeps, na.rm = TRUE),
  max_sweeps = max(g$sweeps, na.rm = TRUE), failed = sum(is.na(g$logP)), runs_with_note = sum(!is.na(g$note)))), "eps_", "eps_frac"), "ep_convergence")

# ---- Does the EP log probability depend on eps_frac? (The exact value does not.) Range over eps_frac at each matrix, df and threshold.
fin <- ep[is.finite(ep$logP), ]
rg <- by_group(fin, c("scenario", "m", "method", "matrix", "df", "ukey"), function(g) data.frame(range_over_eps = max(g$logP) - min(g$logP)))
save_table(by_group(rg, c("scenario", "m", "method"), function(g) data.frame(max_range_over_eps = max(g$range_over_eps), median_range_over_eps = median(g$range_over_eps))), "eps_dependence")
save_table(by_group(rg, c("scenario", "m", "method", "ukey"), function(g) data.frame(max_range_over_eps = max(g$range_over_eps))), "eps_dependence_by_threshold", show = FALSE)

if (file.exists("Matrices/manifest.csv")) save_table(read.csv("Matrices/manifest.csv"), "matrices")
cat("\nSaved Output/collected.RDS and the tables in Output/tables/\n")
