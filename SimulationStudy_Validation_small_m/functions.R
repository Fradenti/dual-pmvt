# The two EP methods and the function that runs one of them on one type of matrix (A, B or C), for all the thresholds of the study.
source("settings.R")
source("exact.R")                                            # for thresholds_for()
RhpcBLASctl::blas_set_num_threads(2L)
RhpcBLASctl::omp_set_num_threads(2L)
# ---- Diagnostics of the EP runs: the full set of diagnostics, the version of the package and the settings of the run are saved in
# ---- Results/<method>_diag/ (same keys as the results); the warnings of every run are in the column `note`.
ep_diag <- function(fit) {
  data.frame(epmvt_version = fit$version,
             settings = paste(names(fit$settings), vapply(fit$settings, function(s) paste(format(s), collapse = ","), ""), sep = "=", collapse = ";"),
             eps_star = fit$eps_star, last_delta = fit$last_delta, last_dlogP = fit$last_dlogP,
             converged_delta = fit$converged_delta, converged_logP = fit$converged_logP,
             n_skipped = fit$n_skipped, n_skipped_last_sweep = fit$n_skipped_last_sweep,
             time_total = fit$time[["total"]], time_setup = fit$time[["setup"]], time_iterations = fit$time[["iterations"]],
             as.data.frame(fit$diagnostics), r_version = R.version.string, timestamp = format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
             stringsAsFactors = FALSE)
}
rbind_fill <- function(l) {                                  # rbind of data frames with different columns (missing = NA)
  l <- Filter(Negate(is.null), l); if (!length(l)) return(NULL)
  cols <- unique(unlist(lapply(l, names)))
  do.call(rbind, lapply(l, function(d) { d[setdiff(cols, names(d))] <- NA; d[cols] }))
}

run_EP1 <- function(u, Sigma, df) {          # Gaussian-Gamma EP
  fit <- epmvt::pmvt_ep(Sigma, u, df, method = "gg", tol = ep_tol)
  structure(c(logP = fit$log_prob, converged = fit$converged, sweeps = fit$sweeps), fit = fit)
}
run_EP2 <- function(u, Sigma, df) {          # structured Gaussian EP
  fit <- epmvt::pmvt_ep(Sigma, u, df, method = "structured", tol = ep_tol)
  structure(c(logP = fit$log_prob, converged = fit$converged, sweeps = fit$sweeps), fit = fit)
}
method_name <- c("EP1", "EP2")
method_fun  <- function(k) switch(k, run_EP1, run_EP2)

# ---- Runs one method once. The elapsed time is that of the whole call of the method (factorizations, initialization, iterations or sampling, convergence checks); the diagnostics of an EP run are built after the timer stops.
# ---- Runs one method once. A failure or a warning never stops the study: all of them are written in `note`.
run_one <- function(fun, u, Sigma, df, ...) {
  warns <- character(0); t0 <- proc.time()[["elapsed"]]
  out <- tryCatch(
    withCallingHandlers({
      res <- fun(u, Sigma, df, ...); time <- proc.time()[["elapsed"]] - t0
      list(core = data.frame(logP = res[["logP"]], time = time, converged = as.logical(unname(res["converged"])), sweeps = unname(res["sweeps"])),
           diag = if (!is.null(attr(res, "fit"))) ep_diag(attr(res, "fit")) else NULL, error = NULL)
    }, warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") }),
    error = function(e) list(core = data.frame(logP = NA_real_, time = proc.time()[["elapsed"]] - t0, converged = NA, sweeps = NA_real_),
                             diag = NULL, error = conditionMessage(e)))
  tab <- table(warns)
  msgs <- c(out$error, if (length(tab)) paste0(names(tab), ifelse(tab > 1, paste0(" (x", tab, ")"), "")))
  out$core$note <- if (length(msgs)) paste(msgs, collapse = " | ") else NA_character_
  out
}

# ---- Runs method k (1 = EP1, 2 = EP2) on every matrix of a type (scenario "A", "B" or "C"), every degree of freedom and every threshold
# (constant and random). One file per matrix and df is saved in Results/<method>/ (existing files are skipped, so an interrupted run can be
# launched again; a result without its diagnostics is recomputed); at the end the whole type is saved in Results/<method>_<scenario>.RDS
# (and Results/<method>_<scenario>_diag.RDS).
run_scenario <- function(scenario, k) {
  check_design("Results")
  name <- method_name[k]; fun <- method_fun(k)
  manifest <- read.csv("Matrices/manifest.csv"); mats <- manifest[manifest$scenario == scenario, ]
  dir <- file.path("Results", name); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ddir <- file.path("Results", paste0(name, "_diag")); dir.create(ddir, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_len(nrow(mats))) for (df in df_grid) {
    file <- file.path(dir, sprintf("%s_df%d.RDS", mats$id[i], df)); dfile <- file.path(ddir, basename(file))
    if (file.exists(file) && file.exists(dfile)) { cat("exists, skipped:", file, "\n"); next }
    Sigma <- readRDS(file.path("Matrices", paste0(mats$id[i], ".RDS"))); m <- nrow(Sigma)
    cat(format(Sys.time(), "%H:%M:%S"), name, mats$id[i], "df =", df, "\n")
    res <- list(); dg <- list()
    for (th in thresholds_for(m)) {
      key <- data.frame(method = name, scenario = scenario, matrix = mats$id[i], m = m, rho = mats$rho[i], df = df, thr_type = th$thr_type,
                        thr_id = th$thr_id, thr_value = th$thr_value, vector_id = th$vector_id, thr_key = th$thr_key, replicate = 1)
      o <- run_one(fun, th$u, Sigma, df)
      res[[length(res) + 1]] <- data.frame(key, o$core)
      if (!is.null(o$diag)) dg[[length(dg) + 1]] <- data.frame(key, o$diag)
    }
    saveRDS(rbind_fill(res), file); saveRDS(rbind_fill(dg), dfile)
  }
  files <- list.files(dir, pattern = paste0("^", scenario, "[0-9_]"), full.names = TRUE)
  all <- rbind_fill(lapply(files, readRDS))
  saveRDS(all[order(all$matrix, all$df, all$thr_key), ], file.path("Results", paste0(name, "_", scenario, ".RDS")))
  dfiles <- list.files(ddir, pattern = paste0("^", scenario, "[0-9_]"), full.names = TRUE)
  if (length(dfiles)) saveRDS(rbind_fill(lapply(dfiles, readRDS)), file.path("Results", paste0(name, "_", scenario, "_diag.RDS")))
}
