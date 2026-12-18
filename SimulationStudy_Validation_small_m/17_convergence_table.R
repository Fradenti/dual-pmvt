# Summary of the convergence of the EP runs of a study: for each type of matrix and dimension, and for each EP method, the number of runs, the percentage of runs that
# satisfied the convergence criteria (site tolerance and tolerance on the change of the log probability, see ?epmvt::pmvt_ep) and the median and maximum number of sweeps.
# Reads Results/EP1_<type>.RDS and Results/EP2_<type>.RDS, so it works in the folder of any of the studies (run it after the EP scripts).
# Writes Output/tables/convergence_summary.csv and convergence_summary.tex.
dir.create("Output/tables", recursive = TRUE, showWarnings = FALSE)
files <- list.files("Results", pattern = "^EP[12]_[ABC]\\.RDS$", full.names = TRUE)
if (!length(files)) stop("no EP results found in Results/: run this script from the folder of the study, after the EP scripts")
d <- do.call(rbind, lapply(files, function(f) { x <- readRDS(f); x[, c("method", "scenario", "m", "converged", "sweeps", "note")] }))
d$conv <- d$converged %in% TRUE                      # a failed run (no value) counts as not converged
tab <- do.call(rbind, lapply(split(d, d[c("scenario", "m", "method")], drop = TRUE), function(g)
  data.frame(scenario = g$scenario[1], m = g$m[1], method = g$method[1], runs = nrow(g), pct_converged = 100 * mean(g$conv),
             median_sweeps = median(g$sweeps, na.rm = TRUE), max_sweeps = max(g$sweeps, na.rm = TRUE), runs_with_warning = sum(!is.na(g$note)))))
rownames(tab) <- NULL; tab <- tab[order(tab$scenario, tab$m, tab$method), ]
write.csv(tab, "Output/tables/convergence_summary.csv", row.names = FALSE)
cat("EP runs:", nrow(d), "| converged:", sum(d$conv), "(", sprintf("%.2f", 100 * mean(d$conv)), "%) | runs with a warning:", sum(!is.na(d$note)), "\n"); print(tab, digits = 4, row.names = FALSE)
pc <- function(x) ifelse(x == 100, "$100$", sprintf("$%.1f$", x)); sw <- function(x) sprintf("$%s$", format(x, trim = TRUE))
rows <- unique(tab[c("scenario", "m")]); lines <- NULL
for (i in seq_len(nrow(rows))) { r <- rows[i, ]; v <- NULL; runs <- NULL
  for (me in c("EP1", "EP2")) { s <- tab[tab$scenario == r$scenario & tab$m == r$m & tab$method == me, ]; runs <- c(runs, if (nrow(s)) s$runs else NA)
    v <- c(v, if (nrow(s)) c(pc(s$pct_converged), sw(s$median_sweeps), sw(s$max_sweeps)) else rep("--", 3)) }
  first <- i == 1 || rows$scenario[i] != rows$scenario[i - 1]; if (first && i > 1) lines <- c(lines, "\\addlinespace")
  lines <- c(lines, sprintf("%s & $%d$ & $%s$ & %s \\\\", if (first) paste0("Type ", r$scenario) else "", r$m, if (length(unique(runs[!is.na(runs)])) == 1) runs[!is.na(runs)][1] else paste(runs, collapse = "/"), paste(v, collapse = " & "))) }
tex <- c("\\begin{table}[ht]", "\\centering\\small", "\\begin{tabular}{llrrrrrrr}", "\\toprule", " & & & \\multicolumn{3}{c}{Gaussian-Gamma EP} & \\multicolumn{3}{c}{Structured Gaussian EP} \\\\",
         "\\cmidrule(lr){4-6}\\cmidrule(lr){7-9}", " & $m$ & Runs & Conv.\\ (\\%) & Med. & Max. & Conv.\\ (\\%) & Med. & Max. \\\\", "\\midrule", lines, "\\bottomrule", "\\end{tabular}",
         "\\caption{Convergence of the EP algorithms, by type of matrix and dimension: number of runs (the same for the two methods), percentage of runs that satisfied the convergence criteria (Conv.), and median (Med.) and maximum (Max.) number of sweeps.}",
         "\\label{tab:convergence_summary}", "\\end{table}")
writeLines(tex, "Output/tables/convergence_summary.tex")
