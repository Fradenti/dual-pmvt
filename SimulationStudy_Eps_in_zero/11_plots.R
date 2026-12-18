# Third study (u = 0): figures from Output/collected.RDS (run 10_collect.R first). Errors are method - MET: negative = underestimation.
# For every scenario (scenario A: one for each rho) two families of figures, as boxplots over the replicates, with the degrees of
# freedom in the rows and the dimension in the columns:
#   <scenario>_eps_<type>     : x axis eps_frac, for the EP methods (EP1, EP2, EPG)
#   <scenario>_methods_<type> : x axis the methods, all of them, with the EP methods at eps_frac = 0.5
# and six types:
#   logP_error, logP_abs_error, logP_rel_error, logP_abs_rel_error (on the log probabilities),
#   prob_rel_error (on the probabilities), time (ratio to MET, log scale).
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
dir.create("Output/figures", recursive = TRUE, showWarnings = FALSE)
# The two relative errors, (p - p0)/p0 and (log p - log p0)/|log p0|, are written in a folder of their own: Output/figures_relative/<benchmark>/
rel_types <- c("prob_rel_error", "logP_rel_error")
fig_dir <- function(type, base, bench) {
  d <- if (sub("^_", "", type) %in% rel_types) file.path("Output/figures_relative", bench) else base
  dir.create(d, recursive = TRUE, showWarnings = FALSE); d
}

labels <- c(TLR = "TLR", SOV = "SOV", EP1 = "Gaussian-Gamma EP", EP2 = "Structured Gaussian EP", EPG = "Gaussian EP (dualepis)")
colors <- c(TLR = "#009E73", SOV = "#CC79A7", EP1 = "#0072B2", EP2 = "#D55E00", EPG = "#E69F00")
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
  d <- d[is.finite(d[[y]]), ]                      # non-finite estimates cannot be drawn: see Output/tables/failures.csv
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
  list("diff_abs",     "log P - log P0 (nat)",                        "logP_error",         0,  FALSE),
  list("abs_err",      "|log P - log P0| (nat)\nlog scale",                               "logP_abs_error",     NA, TRUE),
  list("rel_err",      "(log P - log P0) / |log P0|",     "logP_rel_error",     0,  FALSE),
  list("abs_rel_err",  "|log P - log P0| / |log P0|\nlog scale",                                               "logP_abs_rel_error", NA, TRUE),
  list("prob_rel_err", "(P - P0) / P0", "prob_rel_error",     0,  FALSE),
  list("time_ratio",   "time / time of MET\nlog scale",                                                     "time",               1,  TRUE))

d <- readRDS("Output/collected.RDS")
parts <- list()
for (s in sort(unique(d$scenario))) {
  ds <- d[d$scenario == s, ]
  if (s == "A") for (r in sort(unique(ds$rho))) parts[[sprintf("A_rho%.2f", r)]] <- ds[ds$rho == r, ]
  else parts[[s]] <- ds
}

for (nm in names(parts)) {
  x <- parts[[nm]]
  title <- type_title(nm)
  # family 1: the EP methods against eps_frac
  x1 <- x[x$method %in% c("EP1", "EP2", "EPG"), ]
  x1$xf <- factor(x1$eps_frac, levels = sort(unique(x1$eps_frac)))
  # family 2: all the methods, EP methods at eps_frac = 0.5
  x2 <- x[is.na(x$eps_frac) | abs(x$eps_frac - 0.5) < 1e-9, ]
  x2$xf <- factor(x2$method, levels = method_order)
  for (ty in types) {
    make_plot(x1, "xf", epsilon_lab, ty[[1]], ty[[2]], title, file.path(fig_dir(ty[[3]], "Output/figures", "vs_MET"), paste0(nm, "_eps_", ty[[3]])),     ty[[4]], ty[[5]])
    make_plot(x2, "xf", NULL,       ty[[1]], ty[[2]], title, file.path(fig_dir(ty[[3]], "Output/figures", "vs_MET"), paste0(nm, "_methods_", ty[[3]])), ty[[4]], ty[[5]])
  }
}
cat("(each figure also in a version without outliers: _nooutliers)\nFigures saved in Output/figures/ (the two relative errors in Output/figures_relative/vs_MET/)\n")
