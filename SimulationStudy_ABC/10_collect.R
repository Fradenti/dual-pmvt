# Reads the saved results, compares every method with MET and computes all the quantities.
# Sign convention: negative errors = underestimation of the probability.
# On the log probabilities:
#   diff_abs     = logP - logP_MET            error with sign (nat)
#   abs_err      = |diff_abs|                 absolute error (nat)
#   rel_err      = diff_abs / |logP_MET|      relative error with sign
#   abs_rel_err  = |rel_err|                  absolute relative error
# On the probabilities:
#   prob_rel_err = exp(diff_abs) - 1          relative error (P - P_MET) / P_MET
# and   time_ratio = time / time_MET
dir.create("Output/tables", recursive = TRUE, showWarnings = FALSE)

files <- list.files("Results", pattern = "^(MET|TLR|SOV|EP1|EP2)_[ABC]\\.RDS$", full.names = TRUE)
if (length(files) == 0) stop("no results found in Results/")
raw <- do.call(rbind, lapply(files, readRDS))
cat("Results found (rows):\n"); print(table(raw$method, raw$scenario))
if (!"MET" %in% raw$method) stop("MET results are needed: all errors are computed against MET")
raw$rho_ <- ifelse(is.na(raw$rho), "-", sprintf("%.2f", raw$rho))   # label used for grouping (split() drops groups with a missing key)

# ---- every method against MET, replicate by replicate
met <- raw[raw$method == "MET", c("matrix", "df", "u", "replicate", "logP", "time")]
names(met)[5:6] <- c("logP_MET", "time_MET")

compare <- function(x) {
  if (max(x$replicate) == max(met$replicate)) {        # same number of replicates: pair them
    merge(x, met, by = c("matrix", "df", "u", "replicate"))
  } else {   # fewer replicates (e.g. deterministic EP): average them and compare with every MET replicate
    key <- interaction(x$matrix, x$df, x$u)
    x$logP <- ave(x$logP, key);  x$time <- ave(x$time, key);  x$sweeps <- ave(x$sweeps, key, FUN = max)
    x$converged <- ave(as.numeric(x$converged), key, FUN = min) == 1
    merge(x[x$replicate == 1, names(x) != "replicate"], met, by = c("matrix", "df", "u"))
  }
}
others <- raw[raw$method != "MET", ]
d <- do.call(rbind, lapply(split(others, others$method), compare))
rownames(d) <- NULL
d$diff_abs     <- d$logP - d$logP_MET
d$rel_err      <- d$diff_abs / abs(d$logP_MET)
d$abs_err      <- abs(d$diff_abs)
d$abs_rel_err  <- abs(d$rel_err)
d$prob_rel_err <- expm1(d$diff_abs)
d$time_ratio   <- d$time / d$time_MET
saveRDS(d, "Output/collected.RDS")

# ---- summary tables (CSV in Output/tables/)
by_group <- function(x, keys, f) {
  out <- do.call(rbind, lapply(split(x, x[keys], drop = TRUE), function(g) data.frame(g[1, keys, drop = FALSE], f(g))))
  rownames(out) <- NULL; out
}
save_table <- function(t, name, show = TRUE) {
  write.csv(t, file.path("Output/tables", paste0(name, ".csv")), row.names = FALSE)
  if (show) { cat("\n", name, "\n"); print(t, digits = 3, row.names = FALSE) } else cat("saved", name, "\n")
}

accuracy <- function(g) {            # errors against MET (finite estimates only)
  ok <- is.finite(g$diff_abs); e <- g$diff_abs[ok]
  data.frame(runs = nrow(g), finite = sum(ok),
             median_error = if (any(ok)) median(e) else NA, median_abs_error = if (any(ok)) median(abs(e)) else NA,
             p90_abs_error = if (any(ok)) unname(quantile(abs(e), 0.9)) else NA, max_abs_error = if (any(ok)) max(abs(e)) else NA,
             median_rel_error = if (any(ok)) median(g$rel_err[ok]) else NA, median_abs_rel_error = if (any(ok)) median(abs(g$rel_err[ok])) else NA,
             median_abs_prob_rel_err = if (any(ok)) median(abs(g$prob_rel_err[ok])) else NA)
}
save_table(by_group(d, c("scenario", "m", "method"), accuracy), "accuracy")                       # by scenario, dimension and method
acc_set <- by_group(d, c("scenario", "rho_", "m", "df", "method"), accuracy)                      # also by rho and df
names(acc_set)[names(acc_set) == "rho_"] <- "rho"
save_table(acc_set, "accuracy_by_setting", show = FALSE)
save_table(by_group(d, c("scenario", "m", "method", "u"), function(g) data.frame(
  median_error = median(g$diff_abs[is.finite(g$diff_abs)]), median_abs_error = median(abs(g$diff_abs[is.finite(g$diff_abs)])))),
  "accuracy_by_threshold", show = FALSE)

# ---- the log probabilities themselves (all methods, MET included): mean, sd and range over the replicates.
# The sd is the Monte Carlo noise of MET, TLR and SOV (EP is deterministic: sd = 0).
logprob <- by_group(raw, c("scenario", "rho_", "m", "df", "method", "u"), function(g) {
  ok <- is.finite(g$logP)
  data.frame(runs = nrow(g), non_finite = sum(!ok), mean_logP = if (any(ok)) mean(g$logP[ok]) else NA,
             sd_logP = if (sum(ok) > 1) sd(g$logP[ok]) else NA,
             min_logP = if (any(ok)) min(g$logP[ok]) else NA, max_logP = if (any(ok)) max(g$logP[ok]) else NA)
})
names(logprob)[names(logprob) == "rho_"] <- "rho"
save_table(logprob, "logprob_by_threshold", show = FALSE)
mc <- logprob[logprob$method %in% c("MET", "TLR", "SOV"), ]            # Monte Carlo methods (EP is deterministic)
save_table(by_group(mc, c("scenario", "m", "method"), function(g) data.frame(
  median_sd_logP = if (all(is.na(g$sd_logP))) NA else median(g$sd_logP, na.rm = TRUE),
  max_sd_logP = if (all(is.na(g$sd_logP))) NA else max(g$sd_logP, na.rm = TRUE))), "logprob_noise")

times <- by_group(raw, c("scenario", "m", "method"), function(g) data.frame(median_time = median(g$time, na.rm = TRUE)))
ratio <- by_group(d, c("scenario", "m", "method"), function(g) data.frame(median_time_ratio = median(g$time_ratio, na.rm = TRUE)))
save_table(merge(times, ratio, all.x = TRUE), "times")                                          # seconds, and ratio to MET

ep <- raw[raw$method %in% c("EP1", "EP2") & raw$replicate == 1, ]                                  # EP is deterministic
save_table(by_group(ep, c("scenario", "m", "method"), function(g) data.frame(
  runs = nrow(g), not_converged = sum(!g$converged, na.rm = TRUE), median_sweeps = median(g$sweeps, na.rm = TRUE),
  max_sweeps = max(g$sweeps, na.rm = TRUE), runs_with_note = sum(!is.na(g$note)))), "ep_convergence")

save_table(by_group(raw, c("scenario", "m", "method"), function(g) data.frame(
  runs = nrow(g), non_finite = sum(!is.na(g$logP) & !is.finite(g$logP)), failed = sum(is.na(g$logP)),
  runs_with_note = sum(!is.na(g$note)))), "failures")

if (file.exists("Matrices/manifest.csv")) save_table(read.csv("Matrices/manifest.csv"), "matrices")   # conditioning of the matrices
cat("\nSaved Output/collected.RDS and the tables in Output/tables/\n")
