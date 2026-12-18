# Third study (u = 0): compares every method with MET and computes all the quantities.
# Sign convention: negative errors = underestimation of the probability.
# On the log probabilities:
#   diff_abs     = logP - logP_MET            error with sign (nat)
#   abs_err      = |diff_abs|                 absolute error (nat)
#   rel_err      = diff_abs / |logP_MET|      relative error with sign
#   abs_rel_err  = |rel_err|                  absolute relative error
# On the probabilities:
#   prob_rel_err = exp(diff_abs) - 1          relative error (P - P_MET) / P_MET
# and   time_ratio = time / time_MET
# MET is run for every df; the Gaussian EP (EPG) does not depend on df and is compared with MET for every df.
dir.create("Output/tables", recursive = TRUE, showWarnings = FALSE)

files <- list.files("Results", pattern = "^(MET|TLR|SOV|EP1|EP2|EPG)_[ABC]\\.RDS$", full.names = TRUE)
if (length(files) == 0) stop("no results found in Results/")
raw <- do.call(rbind, lapply(files, readRDS))
cat("Results found (rows):\n"); print(table(raw$method, raw$scenario))
if (!"MET" %in% raw$method) stop("MET results are needed: all errors are computed against MET")
# labels used for grouping (split() drops groups with a missing key)
raw$rho_ <- ifelse(is.na(raw$rho), "-", sprintf("%.2f", raw$rho))
raw$eps_ <- ifelse(is.na(raw$eps_frac), "-", sprintf("%.2f", raw$eps_frac))
raw$df_  <- ifelse(is.na(raw$df), "-", as.character(raw$df))

# ---- every method against MET
met <- raw[raw$method == "MET", c("matrix", "df", "replicate", "logP", "time")]
names(met)[4:5] <- c("logP_MET", "time_MET")

compare <- function(x) {
  if (x$method[1] %in% c("TLR", "SOV")) {            # Monte Carlo methods: pair the replicates
    return(merge(x, met, by = c("matrix", "df", "replicate")))
  }
  # deterministic methods (EP1, EP2, EPG): average the replicates and compare with every MET replicate
  key <- interaction(x$matrix, x$df_, x$eps_)
  x$logP <- ave(x$logP, key);  x$time <- ave(x$time, key);  x$sweeps <- ave(x$sweeps, key, FUN = max)
  x$converged <- ave(as.numeric(x$converged), key, FUN = min) == 1
  x <- x[x$replicate == 1, names(x) != "replicate"]
  if (all(is.na(x$df))) { x$df <- NULL; merge(x, met, by = "matrix") }    # EPG: one value for all df
  else merge(x, met, by = c("matrix", "df"))
}
others <- raw[raw$method != "MET", ]
d <- do.call(rbind, lapply(split(others, others$method), compare))
d$df_ <- as.character(d$df); rownames(d) <- NULL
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
save_table(rename(rename(by_group(d, c("scenario", "rho_", "m", "df_", "method", "eps_"), accuracy), "eps_", "eps_frac"), "rho_", "rho"),
           "accuracy_by_setting", show = FALSE)

times <- by_group(raw, c("scenario", "m", "method", "eps_"), function(g) data.frame(median_time = median(g$time, na.rm = TRUE)))
ratio <- by_group(d, c("scenario", "m", "method", "eps_"), function(g) data.frame(median_time_ratio = median(g$time_ratio, na.rm = TRUE)))
save_table(rename(merge(times, ratio, all.x = TRUE), "eps_", "eps_frac"), "times")

ep <- raw[raw$method %in% c("EP1", "EP2") & raw$replicate == 1, ]                       # EP1 and EP2 are deterministic
save_table(rename(by_group(ep, c("scenario", "m", "method", "eps_"), function(g) data.frame(
  runs = nrow(g), not_converged = sum(!g$converged, na.rm = TRUE), median_sweeps = median(g$sweeps, na.rm = TRUE),
  max_sweeps = max(g$sweeps, na.rm = TRUE), runs_with_note = sum(!is.na(g$note)))), "eps_", "eps_frac"), "ep_convergence")

save_table(by_group(raw, c("scenario", "m", "method"), function(g) data.frame(
  runs = nrow(g), non_finite = sum(!is.na(g$logP) & !is.finite(g$logP)), failed = sum(is.na(g$logP)),
  runs_with_note = sum(!is.na(g$note)))), "failures")

# ---- Does the log probability depend on df? At u = 0 it must not. Range over df of the mean log probability
# ---- (EP: should be ~0; MET, TLR, SOV: Monte Carlo noise, shown by the mean sd over the replicates).
fin <- raw[raw$method != "EPG" & is.finite(raw$logP), ]
per_df <- by_group(fin, c("scenario", "m", "matrix", "method", "eps_", "df_"), function(g) data.frame(mean_logP = mean(g$logP), sd_logP = if (nrow(g) > 1) sd(g$logP) else NA))
per_mat <- by_group(per_df, c("scenario", "m", "matrix", "method", "eps_"), function(g) data.frame(
  range_over_df = max(g$mean_logP) - min(g$mean_logP), mean_sd_replicates = mean(g$sd_logP)))
save_table(rename(by_group(per_mat, c("scenario", "m", "method", "eps_"), function(g) data.frame(
  max_range_over_df = max(g$range_over_df), median_sd_replicates = if (all(is.na(g$mean_sd_replicates))) NA else median(g$mean_sd_replicates, na.rm = TRUE))), "eps_", "eps_frac"),
  "df_dependence")

# ---- Does the EP log probability depend on eps_frac? (Exact value: no.) Range over eps_frac, EP1, EP2 and EPG.
epall <- raw[raw$method %in% c("EP1", "EP2", "EPG") & is.finite(raw$logP), ]
pe <- by_group(epall, c("scenario", "m", "matrix", "method", "df_", "eps_"), function(g) data.frame(mean_logP = mean(g$logP)))
pe <- by_group(pe, c("scenario", "m", "matrix", "method", "df_"), function(g) data.frame(range_over_eps = max(g$mean_logP) - min(g$mean_logP)))
save_table(by_group(pe, c("scenario", "m", "method"), function(g) data.frame(max_range_over_eps = max(g$range_over_eps))), "eps_dependence")

# ---- EP1 and EP2 against the Gaussian EP of dualepis (same eps_frac): they solve the same Gaussian problem at u = 0.
if ("EPG" %in% raw$method) {
  g <- by_group(raw[raw$method == "EPG" & is.finite(raw$logP), ], c("matrix", "eps_"), function(x) data.frame(logP_EPG = mean(x$logP)))
  e <- by_group(raw[raw$method %in% c("EP1", "EP2") & is.finite(raw$logP), ], c("scenario", "m", "matrix", "method", "df_", "eps_"), function(x) data.frame(logP = mean(x$logP)))
  e <- merge(e, g, by = c("matrix", "eps_")); e$abs_diff <- abs(e$logP - e$logP_EPG)
  save_table(rename(by_group(e, c("scenario", "m", "method", "eps_"), function(x) data.frame(
    max_abs_diff_vs_EPG = max(x$abs_diff), median_abs_diff_vs_EPG = median(x$abs_diff))), "eps_", "eps_frac"), "ep_vs_gaussian_ep")
}

if (file.exists("Matrices/manifest.csv")) save_table(read.csv("Matrices/manifest.csv"), "matrices")
cat("\nSaved Output/collected.RDS and the tables in Output/tables/\n")
