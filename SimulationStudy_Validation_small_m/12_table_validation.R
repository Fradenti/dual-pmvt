# LaTeX tables of the validation study: for each kind of threshold (constant, random), the largest (or median, see `inner`) absolute error of the two EP methods
# in the log probability, |log p_hat - log p_0|, with m and the degrees of freedom on the rows and the type of matrix by method on the columns. Each cell
# summarizes the matrices of the type (all the values of rho for type A) and all the thresholds. Written in Output/tables/validation_<constant|random>.tex and .csv.
# Run after 10_collect.R.
inner   <- "max"            # "max" or "median"
measure <- "abs_err"        # "abs_err" = |log p_hat - log p_0|; "abs_dp" = |p_hat - p_0| / p_0
digits  <- 1
d <- readRDS("Output/collected.RDS"); n_excl <- table(d$method[!d$ok]); d <- d[d$ok, ]; d$abs_dp <- abs(d$dp)
summ <- if (inner == "max") max else median
sci <- function(x) vapply(x, function(v) { if (is.na(v)) return("--"); if (v == 0) return("$0$"); s <- sprintf(paste0("%.", digits, "e"), v)
  sprintf("$%s\\cdot10^{%d}$", sub("e.*", "", s), as.integer(sub(".*e", "", s))) }, "")
what <- if (measure == "abs_err") "absolute error in the log probability, $|\\log\\hat p-\\log p_0|$," else "absolute relative error on the probability scale, $|\\hat p-p_0|/p_0$,"
for (thr in c("constant", "random")) {
  x <- d[d$thr_type == thr, ]; cell <- aggregate(x[[measure]], x[c("scenario", "m", "df", "method")], summ); names(cell)[5] <- "value"
  write.csv(cell, sprintf("Output/tables/validation_%s.csv", thr), row.names = FALSE)
  cols <- expand.grid(scenario = c("A", "B", "C"), method = c("EP1", "EP2"), stringsAsFactors = FALSE)
  rws <- expand.grid(df = sort(unique(cell$df)), m = sort(unique(cell$m)))[, c("m", "df")]; rws <- rws[order(rws$m, rws$df), ]; lines <- NULL
  for (i in seq_len(nrow(rws))) {
    v <- mapply(function(s, me) { y <- cell$value[cell$scenario == s & cell$method == me & cell$m == rws$m[i] & cell$df == rws$df[i]]; if (length(y)) y else NA_real_ }, cols$scenario, cols$method)
    first <- i == 1 || rws$m[i] != rws$m[i - 1]; if (first && i > 1) lines <- c(lines, "\\addlinespace")
    lines <- c(lines, sprintf("%s & $%d$ & %s \\\\", if (first) sprintf("$%d$", rws$m[i]) else "", rws$df[i], paste(sci(v), collapse = " & "))) }
  kind <- if (thr == "constant") "constant thresholds $u=c\\,\\mathbf 1_m$ ($c$ on eleven equally spaced points of $[-2,2]$)" else "random thresholds $u=\\sigma z$, $z\\sim\\mathcal N_m(0,I_m)$ ($\\sigma\\in\\{0.01,0.5,1\\}$)"
  cap <- sprintf("Validation in small dimension, %s: the %s %s of the two EP approximations with respect to the reference value, by dimension $m$ and degrees of freedom $\\nu$. Each cell is the %s over the matrices of the type and all the thresholds.",
                 kind, if (inner == "max") "largest" else "median", what, if (inner == "max") "maximum" else "median")
  if (length(n_excl)) cap <- paste0(cap, " Runs that did not converge (", paste(n_excl, "of", names(n_excl), collapse = ", "), ") are excluded.")
  tex <- c("\\begin{table}[ht]", "\\centering\\small", "\\begin{tabular}{rrrrrrrr}", "\\toprule", " & & \\multicolumn{3}{c}{Gaussian-Gamma EP} & \\multicolumn{3}{c}{Structured Gaussian EP} \\\\",
           "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}", "$m$ & $\\nu$ & Type A & Type B & Type C & Type A & Type B & Type C \\\\", "\\midrule", lines, "\\bottomrule", "\\end{tabular}",
           sprintf("\\caption{%s}", cap), sprintf("\\label{tab:validation_%s}", thr), "\\end{table}")
  writeLines(tex, sprintf("Output/tables/validation_%s.tex", thr)); cat(tex, sep = "\n"); cat("\n")
}
