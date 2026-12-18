# The five methods and the function that runs one of them on one scenario.
source("settings.R")
RhpcBLASctl::blas_set_num_threads(2L)
RhpcBLASctl::omp_set_num_threads(2L)

# ---- Diagnostics of the EP runs. For the EP methods the full set of diagnostics, the version of the package and the settings of the run
# ---- are saved in Results/<method>_diag/ (same keys as the results); the warnings of EVERY run, not only the last, are in the column `note`.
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

# ---- Methods: each takes the threshold vector u, the matrix Sigma and the degrees of freedom df,
# ---- and returns the log probability (the EP methods also return convergence information).

run_MET <- function(u, Sigma, df) {          # 1. minimax exponential tilting (benchmark)
  m <- nrow(Sigma)
  p <- TruncatedNormal::pmvt(mu = rep(0, m), sigma = Sigma, df = df, lb = rep(-Inf, m), ub = u,
                             type = "mc", B = B_MET)
  c(logP = log(as.numeric(p)))
}

run_TLR <- function(u, Sigma, df) {          # 2. tile-low-rank
  m <- nrow(Sigma)
  p <- tlrmvnmvt::pmvt(lower = rep(-Inf, m), upper = u, sigma = Sigma, df = df,
                       algorithm = tlrmvnmvt::TLRQMC(N = N_TLR, m = round(sqrt(m))))
  c(logP = log(as.numeric(p)))
}

run_SOV <- function(u, Sigma, df) {          # 3. separation of variables (Genz)
  m <- nrow(Sigma)
  p <- tlrmvnmvt::pmvt(lower = rep(-Inf, m), upper = u, sigma = Sigma, df = df,
                       algorithm = tlrmvnmvt::GenzBretz(N = N_SOV))
  c(logP = log(as.numeric(p)))
}

run_EP1 <- function(u, Sigma, df) {          # 4. Gaussian-Gamma EP
  fit <- epmvt::pmvt_ep(Sigma, u, df, method = "gg", tol = ep_tol)
  structure(c(logP = fit$log_prob, converged = fit$converged, sweeps = fit$sweeps), fit = fit)
}

run_EP2 <- function(u, Sigma, df) {          # 5. structured Gaussian EP
  fit <- epmvt::pmvt_ep(Sigma, u, df, method = "structured", tol = ep_tol)
  structure(c(logP = fit$log_prob, converged = fit$converged, sweeps = fit$sweeps), fit = fit)
}

method_name <- c("MET", "TLR", "SOV", "EP1", "EP2")
method_fun  <- function(k) switch(k, run_MET, run_TLR, run_SOV, run_EP1, run_EP2)

# ---- Runs one method once. The elapsed time is that of the whole call of the method (factorizations, initialization, iterations or sampling, convergence checks); the diagnostics of an EP run are built after the timer stops.
# ---- Runs one method once. A failure or a warning never stops the study: all of them are written in `note`
# ---- (messages, with their multiplicity). The elapsed time is kept also when the run fails.
# ---- Returns list(core = the usual one-row data frame, diag = the diagnostics of an EP run or NULL).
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

method_reps2 <- c(n_rep_u, n_rep_u, n_rep_u, n_rep_u_EP, n_rep_u_EP)

# ---- Runs method k (1-5) on every matrix of a scenario, degrees of freedom, sigma and threshold vector.
# One file per matrix and df is saved in Results/<method>/; files that already exist are skipped, so an interrupted run can simply be
# launched again. For the EP methods the diagnostics are saved in Results/<method>_diag/ and a result without its diagnostics is
# recomputed (so results produced by an older version of the package are never mixed with new ones). At the end the whole scenario is
# also saved in Results/<method>_<scenario>.RDS (and Results/<method>_<scenario>_diag.RDS).
run_scenario2 <- function(scenario, k) {
  name <- method_name[k]; fun <- method_fun(k); is_ep <- name %in% c("EP1", "EP2")
  manifest <- read.csv("Matrices/manifest.csv")
  mats <- manifest[manifest$scenario == scenario, ]
  z <- readRDS("Thresholds/thresholds.RDS")
  dir <- file.path("Results", name); dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  ddir <- file.path("Results", paste0(name, "_diag")); if (is_ep) dir.create(ddir, recursive = TRUE, showWarnings = FALSE)

  for (i in seq_len(nrow(mats))) for (df in df_grid) {
    file <- file.path(dir, sprintf("%s_df%d.RDS", mats$id[i], df)); dfile <- file.path(ddir, basename(file))
    if (file.exists(file) && (!is_ep || file.exists(dfile))) { cat("exists, skipped:", file, "\n"); next }
    Sigma <- readRDS(file.path("Matrices", paste0(mats$id[i], ".RDS")))
    m <- nrow(Sigma); zm <- z[[as.character(m)]]
    if (ncol(zm) < n_u) stop("Thresholds/ has ", ncol(zm), " vectors but n_u = ", n_u, ": run 20_make_thresholds.R again")
    cat(format(Sys.time(), "%H:%M:%S"), name, mats$id[i], "df =", df, "\n")

    res <- list(); dg <- list()
    for (s in seq_along(sigma_grid)) for (v in seq_len(n_u)) for (r in seq_len(method_reps2[k])) {
      set.seed(m * df * r)
      key <- data.frame(method = name, scenario = scenario, matrix = mats$id[i], m = m, rho = mats$rho[i], df = df, sigma_id = s, sigma = sigma_grid[s], vector_id = v, replicate = r)
      o <- run_one(fun, sigma_grid[s] * zm[, v], Sigma, df)
      res[[length(res) + 1]] <- data.frame(key, o$core)
      if (!is.null(o$diag)) dg[[length(dg) + 1]] <- data.frame(key, o$diag)
    }
    saveRDS(rbind_fill(res), file)
    if (is_ep && length(dg)) saveRDS(rbind_fill(dg), dfile)
  }

  files <- list.files(dir, pattern = paste0("^", scenario, "_"), full.names = TRUE)
  all <- rbind_fill(lapply(files, readRDS))
  saveRDS(all[order(all$matrix, all$df, all$sigma_id, all$vector_id, all$replicate), ], file.path("Results", paste0(name, "_", scenario, ".RDS")))
  if (is_ep) {
    dfiles <- list.files(ddir, pattern = paste0("^", scenario, "_"), full.names = TRUE)
    if (length(dfiles)) saveRDS(rbind_fill(lapply(dfiles, readRDS)), file.path("Results", paste0(name, "_", scenario, "_diag.RDS")))
  }
}
