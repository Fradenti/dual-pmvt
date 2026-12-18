# Certification of the reference values (Reference/reference.RDS), by five independent checks:
#  (a) a finer quadrature rule (gl_n_check x gl_nw_check nodes) on a random sample of the cases;
#  (b) closed forms at the origin u = 0 (the Student-t probability does not depend on nu): 1/4 + asin(r)/(2 pi) for m = 2, 1/(m + 1) for
#      the exchangeable correlation 1/2;
#  (c) for type A (constant correlation) an independent formula: nested adaptive integration (R's integrate, relative tolerance 2e-14) of
#      int p_w(w) int phi(z) prod_i Phi((u_i w - sqrt(rho) z) / sqrt(1 - rho)) dz dw;
#  (d) the randomized algorithm of Genz and Bretz in mvtnorm::pmvt, with a very small requested error;
#  (e) 25-digit arithmetic (Python, mpmath): this script writes Reference/check_cases.csv; run 05_check_mpmath.py, then run this script again.
# Writes Output/tables/reference_certification.csv and .tex.
source("settings.R"); source("exact.R")
dir.create("Output/tables", recursive = TRUE, showWarnings = FALSE)
check_design("Reference", ignore = "ep_tol")
ref <- readRDS("Reference/reference.RDS"); manifest <- read.csv("Matrices/manifest.csv")
Sigma_of <- function(id) readRDS(file.path("Matrices", paste0(id, ".RDS")))
u_of <- function(r) { th <- thresholds_for(r$m); th[[which(vapply(th, function(t) t$thr_key == r$thr_key, NA))]]$u }
set.seed(1); rows <- list()
add <- function(check, m, n, absd, reld, note = "") rows[[length(rows) + 1]] <<- data.frame(check = check, m = m, cases = n, max_abs_diff_p = absd, max_rel_diff_p = reld, note = note)

# ---- (a) finer rule
n_check <- 60
for (m in m_grid) {
  idx <- sample(which(ref$m == m), min(n_check, sum(ref$m == m))); cat("(a) m =", m, ":", length(idx), "cases with the finer rule\n")
  d <- vapply(idx, function(i) { r <- ref[i, ]; p2 <- t_cdf_gl(u_of(r), Sigma_of(r$matrix), r$df, n = gl_n_check, n_w = gl_nw_check); c(abs(p2 - r$p_exact), abs(p2 - r$p_exact) / p2) }, c(0, 0))
  add(sprintf("finer rule (%d x %d nodes)", gl_n_check, gl_nw_check), m, length(idx), max(d[1, ]), max(d[2, ]))
}
# ---- (b) closed forms at the origin
o <- ref[ref$thr_type == "constant" & abs(ref$thr_value) < 1e-12, ]
o2 <- o[o$m == 2, ]; ex2 <- vapply(seq_len(nrow(o2)), function(i) 1 / 4 + asin(Sigma_of(o2$matrix[i])[1, 2]) / (2 * pi), 0)
add("closed form at the origin, 1/4 + asin(r)/(2 pi)", 2, nrow(o2), max(abs(o2$p_exact - ex2)), max(abs(o2$p_exact - ex2) / ex2))
for (m in m_grid) { oh <- o[o$m == m & o$scenario == "A" & abs(o$rho - 0.5) < 1e-12, ]
  if (nrow(oh)) add("closed form at the origin, exchangeable rho = 1/2: 1/(m+1)", m, nrow(oh), max(abs(oh$p_exact - 1 / (m + 1))), max(abs(oh$p_exact - 1 / (m + 1)) * (m + 1))) }
# ---- (c) independent formula for type A
t_equi <- function(u, rho, nu) {
  inner <- function(w) integrate(function(z) dnorm(z) * vapply(z, function(zz) prod(pnorm((u * w - sqrt(rho) * zz) / sqrt(1 - rho))), 0), -10, 10, rel.tol = 2e-14, abs.tol = 0, subdivisions = 2000L)$value
  w_hi <- sqrt(qgamma(1e-22, nu / 2, rate = nu / 2, lower.tail = FALSE))
  integrate(function(w) vapply(w, function(ww) 2 * (nu / 2)^(nu / 2) / gamma(nu / 2) * ww^(nu - 1) * exp(-nu * ww^2 / 2) * inner(ww), 0), 0, w_hi, rel.tol = 2e-13, abs.tol = 0, subdivisions = 2000L)$value
}
for (m in m_grid) {
  ra <- ref[ref$scenario == "A" & ref$m == m, ]; idx <- sample(nrow(ra), min(30, nrow(ra))); cat("(c) m =", m, ":", length(idx), "cases of type A\n")
  d <- vapply(idx, function(i) { r <- ra[i, ]; p2 <- t_equi(u_of(r), r$rho, r$df); c(abs(p2 - r$p_exact), abs(p2 - r$p_exact) / p2) }, c(0, 0))
  add("independent integration (type A)", m, length(idx), max(d[1, ]), max(d[2, ]))
}
# ---- (d) mvtnorm::pmvt
if (requireNamespace("mvtnorm", quietly = TRUE)) for (m in m_grid) {
  rg <- ref[ref$scenario %in% c("B", "C") & ref$m == m, ]; idx <- sample(nrow(rg), min(30, nrow(rg))); cat("(d) m =", m, ":", length(idx), "cases of types B and C\n"); dd <- numeric(0); ee <- numeric(0)
  for (i in idx) { r <- rg[i, ]; pm <- mvtnorm::pmvt(lower = rep(-Inf, m), upper = u_of(r), sigma = Sigma_of(r$matrix), df = r$df, algorithm = mvtnorm::GenzBretz(maxpts = 2e6, abseps = 1e-10, releps = 0))
    dd <- c(dd, abs(as.numeric(pm) - r$p_exact)); ee <- c(ee, attr(pm, "error")) }
  add("mvtnorm::pmvt (Genz-Bretz, randomized)", m, length(idx), max(dd), NA, sprintf("largest error estimate of pmvt: %.1e", max(ee)))
}
# ---- (e) 25-digit arithmetic: cases are written here, values are computed by 05_check_mpmath.py
pick <- function(sc, m, k) { r <- ref[ref$scenario %in% sc & ref$m == m & ref$thr_type %in% c("constant", "random"), ]; r[sample(nrow(r), min(k, nrow(r))), ] }
cs <- rbind(pick(c("B", "C"), 2, 4), pick("A", 2, 2), pick("A", 4, 3))
cases <- do.call(rbind, lapply(seq_len(nrow(cs)), function(i) { r <- cs[i, ]; u <- u_of(r); S <- Sigma_of(r$matrix)
  data.frame(matrix = r$matrix, df = r$df, thr_key = r$thr_key, m = r$m, kind = if (r$scenario == "A") "equi" else "general2", par = if (r$scenario == "A") r$rho else S[1, 2],
             u1 = u[1], u2 = u[2], u3 = if (r$m >= 3) u[3] else NA, u4 = if (r$m >= 4) u[4] else NA, p_gl = r$p_exact) }))
write.csv(cases, "Reference/check_cases.csv", row.names = FALSE)
if (file.exists("Reference/check_mpmath.csv")) {
  mp <- read.csv("Reference/check_mpmath.csv", colClasses = c(matrix = "character", thr_key = "character", p_mp = "character")); z <- merge(cases, mp, by = c("matrix", "df", "thr_key"))
  z$p_mp <- as.numeric(z$p_mp)
  for (m in unique(z$m)) { zz <- z[z$m == m, ]; add("25-digit arithmetic (mpmath)", m, nrow(zz), max(abs(zz$p_gl - zz$p_mp)), max(abs(zz$p_gl - zz$p_mp) / zz$p_mp)) }
} else cat("(e) Reference/check_mpmath.csv not found: run 05_check_mpmath.py and then this script again\n")

tab <- do.call(rbind, rows); write.csv(tab, "Output/tables/reference_certification.csv", row.names = FALSE)
cat("\nCertification of the reference values:\n"); print(tab, digits = 3, row.names = FALSE)
sci <- function(x) vapply(x, function(v) if (is.na(v)) "--" else if (v == 0) "$0$" else { s <- sprintf("%.1e", v); sprintf("$%s\\cdot10^{%d}$", sub("e.*", "", s), as.integer(sub(".*e", "", s))) }, "")
tex <- c("\\begin{table}[ht]", "\\centering\\small", "\\begin{tabular}{lrrrr}", "\\toprule", "Check & $m$ & Cases & Max.\\ abs.\\ difference & Max.\\ rel.\\ difference \\\\", "\\midrule",
         sprintf("%s & %d & %d & %s & %s \\\\", tab$check, tab$m, tab$cases, sci(tab$max_abs_diff_p), sci(tab$max_rel_diff_p)), "\\bottomrule", "\\end{tabular}",
         "\\caption{Accuracy of the reference values of the Student-$t$ probabilities ($m=2$ and $m=4$): largest discrepancy, in absolute and relative terms, between the reference computed by Gauss-Legendre quadrature and each independent evaluation.}",
         "\\label{tab:reference_certification}", "\\end{table}")
writeLines(tex, "Output/tables/reference_certification.tex")
