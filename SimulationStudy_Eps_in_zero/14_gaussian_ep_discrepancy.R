# Study at the origin: how far are the two EP approximations for the Student-t from the Gaussian EP (package dualepis)?
# At u = 0 the target does not depend on nu and the structured EP reduces to the Gaussian EP, so the discrepancies should be of the order of the stopping tolerance.
#
# Table: rows = dimension m and degrees of freedom nu; columns = type of matrix x method (Gaussian-Gamma EP, structured Gaussian EP).
# Each cell is the summary (maximum, or median: see `inner`) of the absolute discrepancy |log p_EP - log p_Gaussian EP| over the matrices of the type with that dimension,
# the values of epsilon* (the Student-t EP and the Gaussian EP are compared at the same epsilon*) and the replicates. The Gaussian EP does not depend on nu.
# Writes Output/tables/gaussian_ep_discrepancy.tex (LaTeX table), gaussian_ep_discrepancy.csv and gaussian_ep_discrepancy_by_matrix.csv.
# Run from the folder of the study, after the EP scripts (it reads Results/EP1_*.RDS, EP2_*.RDS and EPG_*.RDS).

# ---- options (tweak here)
inner   <- "max"       # "max" or "median": summary over matrices, values of epsilon* and replicates
measure <- "logP"      # "logP": |log p - log p_G| (difference of the log probabilities); "prob_rel": |p / p_G - 1| (relative difference of the probabilities)
eps_use <- NULL        # NULL: all the values of epsilon*; or a vector, e.g. 0.5, to use only some of them
digits  <- 1           # decimals of the mantissa in the table

stopifnot(inner %in% c("max", "median"), measure %in% c("logP", "prob_rel"))
dir.create("Output/tables", recursive = TRUE, showWarnings = FALSE)
read_all <- function(me) { f <- file.path("Results", paste0(me, "_", c("A", "B", "C"), ".RDS")); f <- f[file.exists(f)]
  if (!length(f)) stop("no results of ", me, " found in Results/: run this script from the folder of the study, after the EP scripts")
  do.call(rbind, lapply(f, function(x) readRDS(x)[, c("method", "scenario", "matrix", "m", "df", "eps_frac", "replicate", "logP")])) }
ep  <- rbind(read_all("EP1"), read_all("EP2")); ep <- ep[!is.na(ep$logP), ]
epg <- read_all("EPG");                          epg <- epg[!is.na(epg$logP), ]
if (!is.null(eps_use)) { keep <- function(e) Reduce(`|`, lapply(eps_use, function(v) abs(e - v) < 1e-9)); ep <- ep[keep(ep$eps_frac), ]; epg <- epg[keep(epg$eps_frac), ] }
# the Gaussian EP is deterministic and does not depend on nu: one value per matrix and epsilon* (mean over the replicates)
g <- aggregate(logP ~ matrix + eps_frac, epg, mean); names(g)[3] <- "logP_G"
d <- merge(ep, g, by = c("matrix", "eps_frac"))
if (nrow(d) == 0) stop("no run of the Student-t EP could be paired with a run of the Gaussian EP")
delta  <- d$logP - d$logP_G
d$disc <- if (measure == "logP") abs(delta) else abs(expm1(delta))
summ   <- if (inner == "max") max else median
cell <- aggregate(disc ~ method + scenario + m + df, d, summ)
bym  <- aggregate(disc ~ method + scenario + matrix + m + df, d, summ)
write.csv(cell[order(cell$method, cell$scenario, cell$m, cell$df), ], "Output/tables/gaussian_ep_discrepancy.csv", row.names = FALSE)
write.csv(bym[order(bym$method, bym$scenario, bym$matrix, bym$df), ], "Output/tables/gaussian_ep_discrepancy_by_matrix.csv", row.names = FALSE)

# ---- LaTeX table
sci <- function(x) vapply(x, function(v) {
  if (is.na(v)) return("--"); if (v == 0) return("$0$")
  s <- sprintf(paste0("%.", digits, "e"), v); sprintf("$%s\\cdot10^{%d}$", sub("e.*", "", s), as.integer(sub(".*e", "", s))) }, "")
cols <- expand.grid(scenario = c("A", "B", "C"), method = c("EP1", "EP2"), stringsAsFactors = FALSE)
cols <- cols[cols$method %in% cell$method & cols$scenario %in% cell$scenario, ]
rws <- expand.grid(df = sort(unique(cell$df)), m = sort(unique(cell$m)))[, c("m", "df")]; rws <- rws[order(rws$m, rws$df), ]
lines <- NULL
for (i in seq_len(nrow(rws))) {
  v <- mapply(function(s, me) { x <- cell$disc[cell$method == me & cell$scenario == s & cell$m == rws$m[i] & cell$df == rws$df[i]]; if (length(x)) x else NA_real_ }, cols$scenario, cols$method)
  first <- i == 1 || rws$m[i] != rws$m[i - 1]
  if (first && i > 1) lines <- c(lines, "\\addlinespace")
  lines <- c(lines, sprintf("%s & $%d$ & %s \\\\", if (first) sprintf("$%d$", rws$m[i]) else "", rws$df[i], paste(sci(v), collapse = " & ")))
}
n_by <- table(factor(cols$method, levels = c("EP1", "EP2")))
header1 <- paste0(" & & ", paste(sprintf("\\multicolumn{%d}{c}{%s}", n_by[n_by > 0], c(EP1 = "Gaussian-Gamma EP", EP2 = "Structured Gaussian EP")[names(n_by)[n_by > 0]]), collapse = " & "), " \\\\")
cmid <- { end <- cumsum(n_by[n_by > 0]); start <- end - n_by[n_by > 0] + 1; paste(sprintf("\\cmidrule(lr){%d-%d}", start + 2, end + 2), collapse = "") }
header2 <- paste0("$m$ & $\\nu$ & ", paste(sprintf("Type %s", cols$scenario), collapse = " & "), " \\\\")
what <- if (measure == "logP") "the difference of the log probabilities" else "the relative difference of the probabilities"
eps_txt <- if (is.null(eps_use)) "all the values of $\\epsilon^{*}$" else sprintf("$\\epsilon^{*}=%s$", paste(format(eps_use), collapse = ", "))
cap <- sprintf(paste0("Evaluation at the origin: absolute discrepancy between the EP approximations for the Student-$t$ and the Gaussian EP, measured by %s, at the same $\\epsilon^{*}$, ",
  "by dimension $m$ and degrees of freedom $\\nu$. Each cell is the %s over the matrices of the type, %s and the replicates. The Gaussian EP does not depend on $\\nu$."),
  what, if (inner == "max") "maximum" else "median", eps_txt)
tex <- c("\\begin{table}[ht]", "\\centering\\small", sprintf("\\begin{tabular}{rr%s}", strrep("r", nrow(cols))), "\\toprule", header1, cmid, header2, "\\midrule", lines, "\\bottomrule", "\\end{tabular}",
         sprintf("\\caption{%s}", cap), "\\label{tab:gaussian_ep_discrepancy}", "\\end{table}")
writeLines(tex, "Output/tables/gaussian_ep_discrepancy.tex")
cat(tex, sep = "\n"); cat("\nSaved Output/tables/gaussian_ep_discrepancy.tex, gaussian_ep_discrepancy.csv and gaussian_ep_discrepancy_by_matrix.csv\n")
