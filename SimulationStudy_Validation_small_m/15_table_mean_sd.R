# Compact table of the validation study: mean and standard deviation of the error of EP1 and EP2 with respect to the reference value, for each scenario
# (type of matrix, with rho for type A, and dimension m), for constant and for random thresholds. Each cell pools the thresholds and the degrees of freedom
# (and, for types B and C, the five matrices) of the scenario; the EP methods are deterministic, so the standard deviation measures how the error varies
# over those settings, not a sampling variability. Writes Output/tables/validation_mean_sd.tex and .csv. Run after 10_collect.R.
measure <- "dp"        # "dp": relative error on the probability scale, in percent; "delta": log p_hat - log p_0; "dlog": (log p_hat - log p_0)/|log p_0|, in percent
by_df   <- FALSE       # TRUE: one row for each degree of freedom as well
digits  <- 2
d <- readRDS("Output/collected.RDS"); n_excl <- table(d$method[!d$ok]); d <- d[d$ok, ]
d$y <- switch(measure, dp = 100 * d$dp, dlog = 100 * d$dlog, delta = d$delta)
d$rho_key <- ifelse(is.na(d$rho), -1, d$rho)
keys <- c("scenario", "rho_key", "m", if (by_df) "df")
cell <- aggregate(d$y, c(d[keys], d[c("thr_type", "method")]), function(v) c(mean = mean(v), sd = sd(v), n = length(v)))
cell <- do.call(data.frame, cell); names(cell) <- sub("^x\\.", "", names(cell))
write.csv(cell, "Output/tables/validation_mean_sd.csv", row.names = FALSE)
fmt <- function(v) vapply(v, function(x) if (is.na(x)) "--" else sprintf(paste0("$%.", digits, "f$"), x), "")
rows <- unique(cell[keys]); rows <- rows[do.call(order, rows[keys]), ]
lines <- NULL; prev <- NULL
for (i in seq_len(nrow(rows))) {
  r <- rows[i, ]; type <- if (r$scenario == "A") sprintf("A, $\\rho=%.2f$", r$rho_key) else as.character(r$scenario)
  vals <- unlist(lapply(c("constant", "random"), function(th) unlist(lapply(c("EP1", "EP2"), function(me) {
    s <- cell[cell$scenario == r$scenario & cell$rho_key == r$rho_key & cell$m == r$m & (!by_df || cell$df == r$df) & cell$thr_type == th & cell$method == me, ]
    if (nrow(s)) c(s$mean, s$sd) else c(NA, NA) }))))
  newtype <- is.null(prev) || prev != type; if (newtype && i > 1) lines <- c(lines, "\\addlinespace"); prev <- type
  lines <- c(lines, paste0(if (newtype) type else "", " & $", r$m, "$ & ", if (by_df) paste0("$", r$df, "$ & ") else "", paste(fmt(vals), collapse = " & "), " \\\\"))
}
ncol_fix <- if (by_df) 3 else 2
what <- switch(measure, dp = "relative error on the probability scale, $100\\,(\\hat p-p_0)/p_0$,", dlog = "relative error on the log scale, $100\\,(\\log\\hat p-\\log p_0)/|\\log p_0|$,", delta = "difference of the log probabilities, $\\log\\hat p-\\log p_0$,")
cap <- sprintf(paste0("Validation in small dimension: mean and standard deviation of the %s of the two EP approximations with respect to the reference value, by type of matrix and dimension, ",
                      "for constant and random thresholds. Negative values correspond to underestimation. Each cell pools the thresholds, the degrees of freedom%s of the scenario."), what,
               " and, for types~B and~C, the five matrices")
if (length(n_excl)) cap <- paste0(cap, " Runs that did not converge (", paste(n_excl, "of", names(n_excl), collapse = ", "), ") are excluded.")
tex <- c("\\begin{table}[ht]", "\\centering\\small", sprintf("\\begin{tabular}{%s}", paste0(strrep("l", 1), strrep("r", ncol_fix - 1 + 8))), "\\toprule",
         paste0(strrep(" & ", ncol_fix - 1), " & \\multicolumn{4}{c}{Constant thresholds} & \\multicolumn{4}{c}{Random thresholds} \\\\"),
         sprintf("\\cmidrule(lr){%d-%d}\\cmidrule(lr){%d-%d}", ncol_fix + 1, ncol_fix + 4, ncol_fix + 5, ncol_fix + 8),
         paste0(strrep(" & ", ncol_fix - 1), " & \\multicolumn{2}{c}{Gaussian-Gamma EP} & \\multicolumn{2}{c}{Structured EP} & \\multicolumn{2}{c}{Gaussian-Gamma EP} & \\multicolumn{2}{c}{Structured EP} \\\\"),
         sprintf("\\cmidrule(lr){%d-%d}\\cmidrule(lr){%d-%d}\\cmidrule(lr){%d-%d}\\cmidrule(lr){%d-%d}", ncol_fix + 1, ncol_fix + 2, ncol_fix + 3, ncol_fix + 4, ncol_fix + 5, ncol_fix + 6, ncol_fix + 7, ncol_fix + 8),
         paste0("Type & $m$ & ", if (by_df) "$\\nu$ & " else "", paste(rep("Mean & SD", 4), collapse = " & "), " \\\\"), "\\midrule", lines, "\\bottomrule", "\\end{tabular}",
         sprintf("\\caption{%s}", cap), "\\label{tab:validation_mean_sd}", "\\end{table}")
writeLines(tex, "Output/tables/validation_mean_sd.tex"); cat(tex, sep = "\n")
