# Scenario A (constant correlation) of the third study (u = 0), evaluated against the EXACT value instead of MET.
# At u = 0 the Student-t orthant probability is the Gaussian one, independent of the degrees of freedom: for Sigma equicorrelated with rho >= 0 it is
# the one-dimensional integral E_Z[Phi(sqrt(rho) Z / sqrt(1 - rho))^m] (exact_gauss_zero below). MET is no longer the benchmark: it is evaluated like
# TLR, SOV, EP1, EP2 and EPG. Needs the results of 01_MET.R ... 06_EPG.R for scenario A.
# Outputs: Output/tables/accuracy_vs_exact*.csv, Output/figures_exact/.
# Two families of figures for each rho (boxplots over the replicates, df in the rows and m in the columns):
#   A_rho<rho>_eps_vs_exact_<type>     : x axis eps_frac, for the EP methods (EP1, EP2, EPG)
#   A_rho<rho>_methods_vs_exact_<type> : x axis the methods, all of them, with the EP methods at eps_frac = 0.5
# <type> = logP_error, logP_abs_error, logP_rel_error, logP_abs_rel_error, prob_rel_error, time (seconds).
source("settings.R")
library(ggplot2)
theme_set(theme_bw())
# ---- Size of the figures (inches): tweak here
fig_width  <- 15
fig_height <- 5

# ---- Labels, written with R's plotmath (the mechanism behind latex2exp::TeX): hat(p) is the estimate, p[0] the benchmark.
# ---- Edit here to change the axis labels, the titles and the symbol of epsilon*.
ylabs <- list(
  diff_abs     = expression("log" ~ hat(p) - "log" ~ p[0]),
  abs_err      = expression(abs("log" ~ hat(p) - "log" ~ p[0])),
  rel_err      = expression(("log" ~ hat(p) - "log" ~ p[0]) / abs("log" ~ p[0])),
  abs_rel_err  = expression(abs("log" ~ hat(p) - "log" ~ p[0]) / abs("log" ~ p[0])),
  prob_rel_err = expression((hat(p) - p[0]) / p[0]),
  time_ratio   = "time / time of MET",
  time         = "time (s)")
epsilon_lab <- expression(epsilon^"*")
# title of a figure: "Type A, rho = 0.50", "Type B", ... (extra: text appended after a comma)
type_title <- function(nm, extra = NULL) {
  base <- if (startsWith(nm, "A_rho")) sprintf('"Type A, " * rho == "%s"', sub("A_rho", "", nm)) else sprintf('"Type %s"', nm)
  parse(text = if (is.null(extra)) base else sprintf('%s * ", %s"', base, extra))
}
dir.create("Output/tables", recursive = TRUE, showWarnings = FALSE)
dir.create("Output/figures_exact", recursive = TRUE, showWarnings = FALSE)
# The two relative errors, (p - p0)/p0 and (log p - log p0)/|log p0|, are written in a folder of their own: Output/figures_relative/<benchmark>/
rel_types <- c("prob_rel_error", "logP_rel_error")
fig_dir <- function(type, base, bench) {
  d <- if (sub("^_", "", type) %in% rel_types) file.path("Output/figures_relative", bench) else base
  dir.create(d, recursive = TRUE, showWarnings = FALSE); d
}

# ---- exact reference
# Exact log P(T <= u), T ~ t_nu(0, Sigma), Sigma = equicorrelated with unit variances and correlation rho >= 0, ANY threshold vector u.
# Given lambda ~ Ga(nu/2, nu/2) and Z ~ N(0, 1) the coordinates are independent:
#   P = E_lambda E_Z [ prod_i Phi((u_i sqrt(lambda) - sqrt(rho) Z) / sqrt(1 - rho)) ]       (two-dimensional integral)
# The representation is exact; its numerical evaluation is not: every integral is computed on a finite window that is the level set
# {log-integrand >= max - 50} (the log-integrands are concave in z), so the neglected mass is below e^-50 (times a length / 50) by concavity,
# and the window follows the local width of the peak. The outer integral in t = log(lambda) is computed on a grid that is extended until its
# ends are 80 log-units below the maximum; the search range of the mode is widened until it contains it (no silent truncation).
.level_window <- function(lg, z0, M, s, L = 50) {       # lg concave with maximum M at z0; returns the ends of {lg >= M - L}
  one <- function(dir) {
    inner <- z0; step <- s; outer <- z0 + dir * step
    while (lg(outer) > M - L) { inner <- outer; step <- step * 2; outer <- z0 + dir * step; if (step > 1e6) break }
    for (it in 1:200) { mid <- (inner + outer) / 2; if (lg(mid) > M - L) inner <- mid else outer <- mid
                        if (abs(outer - inner) < 1e-13 * max(1, abs(mid))) break }
    outer
  }
  c(one(-1), one(+1))
}
# log of the integral of exp(lg) over R, lg concave: mode, level-set window, integral split at the mode
.log_int_concave <- function(lg_vec, lg_scalar, rel.tol) {
  rng <- 40                                            # the mode can be far from 0 (e.g. extreme lambda): widen the range instead of truncating
  repeat { o <- optimize(function(z) -lg_scalar(z), c(-rng, rng), tol = 1e-12); z0 <- o$minimum
           if (abs(z0) < 0.97 * rng) break
           if (rng >= 1e6) stop("the mode of the integrand could not be bracketed")
           rng <- rng * 8 }
  M <- -o$objective
  h <- 1e-3; d2 <- (lg_scalar(z0 + h) - 2 * M + lg_scalar(z0 - h)) / h^2
  s <- 1 / sqrt(max(-d2, 1))                           # -(log f)'' >= 1: the local sd is at most 1
  w <- .level_window(lg_scalar, z0, M, s)
  f <- function(z) exp(lg_vec(z) - M)
  v <- integrate(f, w[1], z0, rel.tol = rel.tol, abs.tol = 0, subdivisions = 1000L)$value +
       integrate(f, z0, w[2], rel.tol = rel.tol, abs.tol = 0, subdivisions = 1000L)$value
  M + log(v)
}

exact_t_equicorr <- function(u, rho, nu, rel.tol = 1e-10) {
  m <- length(u); s1 <- sqrt(1 - rho); sr <- sqrt(rho); const <- diff(range(u)) < 1e-12
  lg_z <- function(z, lam) {                                  # log of the integrand in z (vectorised in z)
    a <- u * sqrt(lam)
    if (const) m * pnorm((a[1] - sr * z) / s1, log.p = TRUE) + dnorm(z, log = TRUE)
    else if (length(z) == 1) sum(pnorm((a - sr * z) / s1, log.p = TRUE)) + dnorm(z, log = TRUE)
    else colSums(pnorm(outer(a, sr * z, "-") / s1, log.p = TRUE)) + dnorm(z, log = TRUE)
  }
  inner_log <- function(lam) {
    if (rho == 0) return(if (const) m * pnorm(u[1] * sqrt(lam), log.p = TRUE) else sum(pnorm(u * sqrt(lam), log.p = TRUE)))
    .log_int_concave(function(z) lg_z(z, lam), function(z) lg_z(z, lam), rel.tol)
  }
  hfun <- function(t) { lam <- exp(t); dgamma(lam, nu / 2, rate = nu / 2, log = TRUE) + t + inner_log(lam) }
  tg <- seq(-25, 12, length.out = 301); hv <- vapply(tg, hfun, 0); step <- tg[2] - tg[1]
  while (hv[1] > max(hv) - 80 && tg[1] > -200) { add <- seq(tg[1] - 40 * step, tg[1] - step, by = step); tg <- c(add, tg); hv <- c(vapply(add, hfun, 0), hv) }
  while (hv[length(hv)] > max(hv) - 80 && tg[length(tg)] < 60) { n <- length(tg); add <- seq(tg[n] + step, tg[n] + 40 * step, by = step); tg <- c(tg, add); hv <- c(hv, vapply(add, hfun, 0)) }
  i <- which.max(hv); o <- optimize(hfun, c(tg[max(1, i - 1)], tg[min(length(tg), i + 1)]), maximum = TRUE)
  hmax <- max(hv, o$objective)
  keep <- which(hv >= hmax - 80)
  lo <- tg[max(1, min(keep) - 1)]; hi <- tg[min(length(tg), max(keep) + 1)]
  hmax + log(integrate(function(t) exp(vapply(t, hfun, 0) - hmax), lo, hi, rel.tol = rel.tol, abs.tol = 0, subdivisions = 1000L)$value)
}

# At u = 0 the Student-t orthant probability is the Gaussian one, independent of nu: a one-dimensional integral,
#   P = E_Z [ Phi(sqrt(rho) Z / sqrt(1 - rho))^m ]
exact_gauss_zero <- function(rho, m, rel.tol = 1e-12) {
  if (rho == 0) return(m * log(0.5))
  s1 <- sqrt(1 - rho); sr <- sqrt(rho)
  lg <- function(z) m * pnorm(sr * z / s1, log.p = TRUE) + dnorm(z, log = TRUE)
  .log_int_concave(lg, lg, rel.tol)
}

# ---- errors against the exact value. Sign convention: negative = underestimation.
add_errors <- function(d) {
  d$diff_abs     <- d$logP - d$logP_exact              # error with sign (nat)
  d$abs_err      <- abs(d$diff_abs)                    # absolute error (nat)
  d$rel_err      <- d$diff_abs / abs(d$logP_exact)     # relative error with sign
  d$abs_rel_err  <- abs(d$rel_err)                     # absolute relative error
  d$prob_rel_err <- expm1(d$diff_abs)                  # relative error on the probability, (P - P_exact) / P_exact
  d
}
by_group <- function(x, keys, f) {
  out <- do.call(rbind, lapply(split(x, x[keys], drop = TRUE), function(g) data.frame(g[1, keys, drop = FALSE], f(g))))
  rownames(out) <- NULL; out
}
accuracy <- function(g) {
  ok <- is.finite(g$diff_abs); e <- g$diff_abs[ok]
  data.frame(runs = nrow(g), finite = sum(ok),
             median_error = if (any(ok)) median(e) else NA, median_abs_error = if (any(ok)) median(abs(e)) else NA,
             p90_abs_error = if (any(ok)) unname(quantile(abs(e), 0.9)) else NA, max_abs_error = if (any(ok)) max(abs(e)) else NA,
             median_rel_error = if (any(ok)) median(g$rel_err[ok]) else NA, median_abs_rel_error = if (any(ok)) median(abs(g$rel_err[ok])) else NA,
             median_abs_prob_rel_err = if (any(ok)) median(abs(g$prob_rel_err[ok])) else NA)
}
save_table <- function(t, name, show = TRUE) {
  write.csv(t, file.path("Output/tables", paste0(name, ".csv")), row.names = FALSE)
  if (show) { cat("\n", name, "\n"); print(t, digits = 3, row.names = FALSE) } else cat("saved", name, "\n")
}
rename <- function(t, from, to) { names(t)[names(t) == from] <- to; t }

labels <- c(MET = "MET", TLR = "TLR", SOV = "SOV", EP1 = "Gaussian-Gamma EP", EP2 = "Structured Gaussian EP", EPG = "Gaussian EP (dualepis)")
colors <- c(MET = "black", TLR = "#009E73", SOV = "#CC79A7", EP1 = "#0072B2", EP2 = "#D55E00", EPG = "#E69F00")
method_order <- c("EP1", "EP2", "EPG", "MET", "SOV", "TLR")      # order of the legend and of the boxes (tweak here)

save_fig <- function(p, file) {
  ggsave(paste0(file, ".pdf"), p, width = fig_width, height = fig_height)
  ggsave(paste0(file, ".png"), p, width = fig_width, height = fig_height, dpi = 150)
}
# y limits of the boxes and whiskers only (the outliers excluded), keeping the reference line in view
box_limits <- function(p, hline, log_y) {
  b <- ggplot_build(p)$data; b <- b[[which(vapply(b, function(x) all(c("ymin", "ymax") %in% names(x)), TRUE))[1]]]
  lo <- min(b$ymin, na.rm = TRUE); hi <- max(b$ymax, na.rm = TRUE)                  # in the units of the scale (log10 on a log scale)
  if (!is.na(hline)) { h <- if (log_y) log10(hline) else hline; lo <- min(lo, h); hi <- max(hi, h) }
  pad <- 0.05 * (hi - lo); if (!(pad > 0)) pad <- if (log_y) 0.1 else 0.05 * max(abs(c(lo, hi)), 1e-3)
  lim <- c(lo - pad, hi + pad); if (log_y) 10^lim else lim
}
make_plot <- function(d, xvar, xlab, y, ylab, title, file, hline = 0, log_y = FALSE) {
  d <- d[is.finite(d[[y]]), ]                      # non-finite estimates cannot be drawn
  if (log_y) d <- d[d[[y]] > 0, ]                  # zeros cannot be drawn on a log scale
  if (nrow(d) == 0) return(invisible(NULL))
  d$m_lab  <- factor(paste0("m == ", d$m),   levels = paste0("m == ", sort(unique(d$m))))        # panel titles: m = 64, nu = 5
  d$nu_lab <- factor(paste0("nu == ", d$df), levels = paste0("nu == ", sort(unique(d$df))))
  ylab <- ylabs[[y]]
  present <- method_order[method_order %in% d$method]
  d$method <- factor(d$method, levels = present)         # the boxes follow the order of the legend
  mk <- function(outliers) {
    p <- ggplot(d, aes(x = .data[[xvar]], y = .data[[y]], color = method)) +
      (if (is.na(hline)) NULL else geom_hline(yintercept = hline, color = "darkred")) + geom_boxplot(outlier.shape = if (outliers) 19 else NA) +
      facet_grid(nu_lab ~ m_lab, labeller = label_parsed) +
      scale_color_manual("", values = colors[present], labels = labels[present], breaks = present) +
      labs(x = xlab, y = ylab, title = title) + theme(legend.position = "bottom", text = element_text(size = 14))
    if (log_y) p <- p + scale_y_log10()
    p
  }
  save_fig(mk(TRUE), file)                               # all the points
  p2 <- mk(FALSE)                                        # parallel figure: boxes and whiskers only, the axis zoomed on them
  save_fig(p2 + coord_cartesian(ylim = box_limits(p2, hline, log_y)), paste0(file, "_nooutliers"))
}
# the six types: variable, axis label, file suffix, reference line, log scale
types <- list(
  list("diff_abs",     "log P - log P0 (nat)",                          "logP_error",         0,  FALSE),
  list("abs_err",      "|log P - log P0| (nat)\nlog scale",                                 "logP_abs_error",     NA, TRUE),
  list("rel_err",      "(log P - log P0) / |log P0|",     "logP_rel_error",     0,  FALSE),
  list("abs_rel_err",  "|log P - log P0| / |log P0|\nlog scale",                                                   "logP_abs_rel_error", NA, TRUE),
  list("prob_rel_err", "(P - P0) / P0", "prob_rel_error",     0,  FALSE),
  list("time",         "time (s)\nlog scale",                                                                   "time",               NA, TRUE))

# ---- results of scenario A
methods <- c("MET", "TLR", "SOV", "EP1", "EP2", "EPG")
files <- file.path("Results", paste0(methods, "_A.RDS")); files <- files[file.exists(files)]
if (length(files) == 0) stop("no results of scenario A found in Results/")
raw <- do.call(rbind, lapply(files, readRDS))

# ---- exact value for every (rho, m): the same for every df and every method
grid <- unique(raw[, c("rho", "m")]); grid$key <- sprintf("%.4f|%d", grid$rho, grid$m)
grid$logP_exact <- mapply(exact_gauss_zero, grid$rho, grid$m)
raw$key <- sprintf("%.4f|%d", raw$rho, raw$m)
d <- add_errors(merge(raw, grid[, c("key", "logP_exact")], by = "key"))
saveRDS(grid[, c("rho", "m", "logP_exact")], "Output/exact_reference_A_v2.RDS")

# EPG does not depend on df: use it in every df panel
epg <- d[is.na(d$df), ]
if (nrow(epg) > 0) d <- rbind(d[!is.na(d$df), ], do.call(rbind, lapply(df_grid, function(v) { x <- epg; x$df <- v; x })))
d$rho_ <- sprintf("%.2f", d$rho); d$eps_ <- ifelse(is.na(d$eps_frac), "-", sprintf("%.2f", d$eps_frac))

# ---- tables
save_table(rename(rename(by_group(d, c("rho_", "m", "method", "eps_"), accuracy), "rho_", "rho"), "eps_", "eps_frac"), "accuracy_vs_exact")
save_table(rename(rename(by_group(d, c("rho_", "m", "df", "method", "eps_"), accuracy), "rho_", "rho"), "eps_", "eps_frac"), "accuracy_vs_exact_by_setting", show = FALSE)

# ---- figures
for (r in sort(unique(d$rho))) {
  x <- d[d$rho == r, ]; nm <- sprintf("A_rho%.2f", r)
  title <- type_title(nm)
  x1 <- x[x$method %in% c("EP1", "EP2", "EPG"), ]                              # family 1: the EP methods against eps_frac
  x1$xf <- factor(x1$eps_frac, levels = sort(unique(x1$eps_frac)))
  x2 <- x[is.na(x$eps_frac) | abs(x$eps_frac - 0.5) < 1e-9, ]                  # family 2: all the methods, EP at eps_frac = 0.5
  x2$xf <- factor(x2$method, levels = method_order)
  for (ty in types) {
    make_plot(x1, "xf", epsilon_lab, ty[[1]], ty[[2]], title, file.path(fig_dir(ty[[3]], "Output/figures_exact", "vs_exact"), paste0(nm, "_eps_vs_exact_", ty[[3]])),     ty[[4]], ty[[5]])
    make_plot(x2, "xf", NULL,       ty[[1]], ty[[2]], title, file.path(fig_dir(ty[[3]], "Output/figures_exact", "vs_exact"), paste0(nm, "_methods_vs_exact_", ty[[3]])), ty[[4]], ty[[5]])
  }
}
cat("(each figure also in a version without outliers: _nooutliers)\nFigures saved in Output/figures_exact/ (the two relative errors in Output/figures_relative/vs_exact/)\n")
