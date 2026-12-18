# Study with varying epsilon*: how far are the EP results at each epsilon* from the results at the reference epsilon* (0.5)?
#
# For each EP method and each type of matrix (A, B, C), and each epsilon* different from the reference:
#   1. at every threshold, the discrepancies |log p(epsilon*) - log p(reference)| are computed for every matrix of the type, every
#      degree of freedom and every replicate, and summarized by their maximum (or their median: see `inner`);
#   2. the cell of the table is the maximum of these summaries over the thresholds.
# With inner = "max" a cell is therefore the largest discrepancy found in all the runs of that type and method.
# Writes Output/tables/eps_discrepancy.tex (LaTeX table), eps_discrepancy.csv and eps_discrepancy_by_threshold.csv.
# Run from the folder of the study, after the EP scripts (it reads Results/EP1_*.RDS and Results/EP2_*.RDS).

# ---- options (tweak here)
inner   <- "max"       # summary over matrices, degrees of freedom and replicates at each threshold: "max" or "median"
measure <- "logP"      # "logP": |log p - log p_ref| (difference of the log probabilities); "prob_rel": |p / p_ref - 1| (relative difference of the probabilities)
ref_eps <- 0.5         # reference value of epsilon*
digits  <- 1           # decimals of the mantissa in the table

stopifnot(inner %in% c("max", "median"), measure %in% c("logP", "prob_rel"))
dir.create("Output/tables", recursive = TRUE, showWarnings = FALSE)

files <- file.path("Results", paste0(rep(c("EP1", "EP2"), each = 3), "_", c("A", "B", "C"), ".RDS"))
files <- files[file.exists(files)]
if (length(files) == 0) stop("no EP results found in Results/: run this script from the folder of the study, after the EP scripts")
raw <- do.call(rbind, lapply(files, function(f) readRDS(f)[, c("method", "scenario", "matrix", "df", "u", "eps_frac", "replicate", "logP")]))
raw <- raw[!is.na(raw$logP), ]                                        # failed runs (none expected)
raw$ukey <- sprintf("%.6f", raw$u)

is_ref <- abs(raw$eps_frac - ref_eps) < 1e-9
ref <- raw[is_ref, c("method", "scenario", "matrix", "df", "ukey", "replicate", "logP")]; names(ref)[names(ref) == "logP"] <- "logP_ref"
d <- merge(raw[!is_ref, ], ref, by = c("method", "scenario", "matrix", "df", "ukey", "replicate"))
if (nrow(d) == 0) stop("no run could be paired with a run at the reference epsilon*")
delta  <- d$logP - d$logP_ref
d$disc <- if (measure == "logP") abs(delta) else abs(expm1(delta))
summ   <- if (inner == "max") max else median

# ---- 1. summary over matrices, degrees of freedom and replicates, at each threshold
bt <- aggregate(disc ~ method + scenario + eps_frac + ukey, d, summ)
bt$u <- as.numeric(bt$ukey)
# ---- 2. maximum over the thresholds
cell <- aggregate(disc ~ method + scenario + eps_frac, bt, max)
write.csv(bt[order(bt$method, bt$scenario, bt$eps_frac, bt$u), c("method", "scenario", "eps_frac", "u", "disc")], "Output/tables/eps_discrepancy_by_threshold.csv", row.names = FALSE)
write.csv(cell[order(cell$method, cell$scenario, cell$eps_frac), ], "Output/tables/eps_discrepancy.csv", row.names = FALSE)

# ---- LaTeX table: rows epsilon*, columns type x method
sci <- function(x) vapply(x, function(v) {
  if (is.na(v)) return("--"); if (v == 0) return("$0$")
  s <- sprintf(paste0("%.", digits, "e"), v); sprintf("$%s\\cdot10^{%d}$", sub("e.*", "", s), as.integer(sub(".*e", "", s))) }, "")
eps_vals <- sort(unique(cell$eps_frac)); cols <- expand.grid(scenario = c("A", "B", "C"), method = c("EP1", "EP2"), stringsAsFactors = FALSE)
cols <- cols[cols$method %in% cell$method & cols$scenario %in% cell$scenario, ]
rows <- vapply(eps_vals, function(e) {
  v <- mapply(function(s, me) { x <- cell$disc[cell$method == me & cell$scenario == s & abs(cell$eps_frac - e) < 1e-9]; if (length(x)) x else NA_real_ }, cols$scenario, cols$method)
  sprintf("$\\epsilon^{*}=%s$ & %s \\\\", format(e), paste(sci(v), collapse = " & ")) }, "")
n_by <- table(factor(cols$method, levels = c("EP1", "EP2")))
header1 <- paste0(" & ", paste(sprintf("\\multicolumn{%d}{c}{%s}", n_by[n_by > 0], c(EP1 = "Gaussian-Gamma EP", EP2 = "Structured Gaussian EP")[names(n_by)[n_by > 0]]), collapse = " & "), " \\\\")
cmid <- { end <- cumsum(n_by[n_by > 0]); start <- end - n_by[n_by > 0] + 1; paste(sprintf("\\cmidrule(lr){%d-%d}", start + 1, end + 1), collapse = "") }
header2 <- paste0(" & ", paste(sprintf("Type %s", cols$scenario), collapse = " & "), " \\\\")
what <- if (measure == "logP") "the difference of the log probabilities" else "the relative difference of the probabilities"
cap <- sprintf(paste0("Study with varying $\\epsilon^{*}$: largest absolute discrepancy between the EP results at each value of $\\epsilon^{*}$ and at $\\epsilon^{*}=%s$, measured by %s. ",
  "For each type of matrix and each method, the %s over the matrices of the type, the degrees of freedom and the replicates is computed at each threshold, and the table reports the maximum of these over the thresholds."),
  format(ref_eps), what, if (inner == "max") "maximum" else "median")
tex <- c("\\begin{table}[ht]", "\\centering\\small", sprintf("\\begin{tabular}{l%s}", strrep("r", nrow(cols))), "\\toprule", header1, cmid, header2, "\\midrule", rows, "\\bottomrule", "\\end{tabular}",
         sprintf("\\caption{%s}", cap), "\\label{tab:eps_discrepancy}", "\\end{table}")
writeLines(tex, "Output/tables/eps_discrepancy.tex")
cat(tex, sep = "\n"); cat("\nSaved Output/tables/eps_discrepancy.tex, eps_discrepancy.csv and eps_discrepancy_by_threshold.csv\n")
