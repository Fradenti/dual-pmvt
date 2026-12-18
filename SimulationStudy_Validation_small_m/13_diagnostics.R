# Diagnostics of the EP runs (EP1 and EP2): convergence, safeguard counters, warnings, and the versions and settings that produced the
# results. Reads Results/<method>_<scenario>_diag.RDS (written by the EP scripts) and Results/<method>_<scenario>.RDS.
# Writes Output/tables/ep_diagnostics.csv (one row per scenario, m, method [and sigma / eps_frac]), ep_settings.csv (versions and settings
# found in the results, eps_frac excluded: a single row per method, and the values of eps_frac found) and ep_warnings.csv (every distinct warning or error message with its count).
dir.create("Output/tables", recursive = TRUE, showWarnings = FALSE)
rbind_fill <- function(l) {
  l <- Filter(Negate(is.null), l); if (!length(l)) return(NULL)
  cols <- unique(unlist(lapply(l, names))); do.call(rbind, lapply(l, function(d) { d[setdiff(cols, names(d))] <- NA; d[cols] }))
}
by_group <- function(x, keys, f) {
  out <- do.call(rbind, lapply(split(x, x[keys], drop = TRUE), function(g) data.frame(g[1, keys, drop = FALSE], f(g))))
  rownames(out) <- NULL; out
}
dfiles <- list.files("Results", pattern = "^EP[12]_[ABC]_diag\\.RDS$", full.names = TRUE)
if (!length(dfiles)) stop("no EP diagnostics found in Results/: run the EP scripts first")
dg   <- rbind_fill(lapply(dfiles, readRDS))
core <- rbind_fill(lapply(list.files("Results", pattern = "^EP[12]_[ABC]\\.RDS$", full.names = TRUE), readRDS))
keys <- c("scenario", "m", "method", intersect(c("thr_type", "eps_frac"), names(core)))

counters <- intersect(c("n_skipped", "n_skipped_last_sweep", "n_skipped_w", "n_quad_disagree", "n_quad_fallback", "n_backtrack", "n_w_var_floor",
                        "n_probit_var_floor", "n_nonfinite", "n_vz_floor", "n_vlam_floor", "n_gamma_clip", "n_cavity_floor", "n_gamma_floor", "n_denom_fix"), names(dg))
t_core <- by_group(core, keys, function(g) data.frame(runs = nrow(g), failed = sum(is.na(g$logP)), not_converged = sum(!g$converged, na.rm = TRUE),
                                                       runs_with_warning = sum(!is.na(g$note)), median_sweeps = median(g$sweeps, na.rm = TRUE), max_sweeps = max(g$sweeps, na.rm = TRUE)))
t_diag <- by_group(dg, keys, function(g) {
  o <- data.frame(not_converged_logP = sum(!g$converged_logP, na.rm = TRUE), max_last_delta = max(g$last_delta, na.rm = TRUE), max_last_dlogP = max(g$last_dlogP, na.rm = TRUE))
  for (cn in counters) o[[paste0("runs_with_", cn)]] <- if (cn %in% names(g)) sum(g[[cn]] > 0, na.rm = TRUE) else NA
  o })
tab <- merge(t_core, t_diag, by = keys, all.x = TRUE)
write.csv(tab, "Output/tables/ep_diagnostics.csv", row.names = FALSE)
cat("EP diagnostics (", nrow(dg), "runs with diagnostics,", nrow(core), "runs)\n"); print(tab, digits = 3, row.names = FALSE)

# eps_frac is a factor of the design in some studies (it varies on purpose), not a setting that must be constant: it is taken out of the
# settings before checking that all the results come from one version and one set of settings
dg$settings_core <- sub("eps_frac=[^;]*;", "", dg$settings)
dg$eps_frac_run  <- if ("eps_frac" %in% names(dg)) dg$eps_frac else as.numeric(sub(".*eps_frac=([^;]*);.*", "\\1", dg$settings))
st <- by_group(dg, c("method", "epmvt_version", "settings_core", "r_version"), function(g) data.frame(
  runs = nrow(g), eps_frac_values = paste(sort(unique(g$eps_frac_run)), collapse = ","), first = min(g$timestamp), last = max(g$timestamp)))
names(st)[names(st) == "settings_core"] <- "settings"
write.csv(st, "Output/tables/ep_settings.csv", row.names = FALSE)
cat("\nVersions and settings found in the results (eps_frac not included in the settings):\n"); print(st[, c("method", "epmvt_version", "r_version", "eps_frac_values", "runs")], row.names = FALSE)
if (nrow(st) > length(unique(st$method))) warning("results produced with more than one version of the package, of R, or more than one set of settings (other than eps_frac) are mixed: see Output/tables/ep_settings.csv")

w <- core[!is.na(core$note), c("method", "note")]
wt <- if (nrow(w)) as.data.frame(table(method = w$method, note = w$note), stringsAsFactors = FALSE) else data.frame(method = character(), note = character(), Freq = integer())
wt <- wt[wt$Freq > 0, ]; names(wt)[3] <- "runs"
write.csv(wt, "Output/tables/ep_warnings.csv", row.names = FALSE)
cat("\nDistinct warnings / errors of the EP runs:", nrow(wt), "\n"); if (nrow(wt)) print(wt, row.names = FALSE)
