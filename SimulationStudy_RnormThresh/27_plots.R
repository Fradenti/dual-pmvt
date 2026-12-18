# Second study: figures from Output/collected.RDS (run 26_collect.R first). Errors are method - MET: negative = underestimation.
# x axis: the three grid points sigma1, sigma2, sigma3; boxplots over the runs (n_rep_u on each of the n_u random threshold vectors).
# For every scenario (scenario A: one for each rho) six figures.
# On the log probabilities:
#   _logP_error         : error with sign, logP - logP_MET (nat)
#   _logP_abs_error     : absolute error |logP - logP_MET| (nat, log scale)
#   _logP_rel_error     : relative error with sign, (logP - logP_MET) / |logP_MET|
#   _logP_abs_rel_error : absolute relative error (log scale)
# On the probabilities:
#   _prob_rel_error     : relative error (P - P_MET) / P_MET = exp(logP - logP_MET) - 1
# Computing time:
#   _time               : ratio to the time of MET (log scale, 1 = same time)
library(ggplot2)
theme_set(theme_bw())
# ---- Size of the figures (inches): tweak here
fig_width  <- 13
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
source("settings.R")
dir.create("Output/figures", recursive = TRUE, showWarnings = FALSE)
# The two relative errors, (p - p0)/p0 and (log p - log p0)/|log p0|, are written in a folder of their own: Output/figures_relative/<benchmark>/
rel_types <- c("prob_rel_error", "logP_rel_error")
fig_dir <- function(type, base, bench) {
  d <- if (sub("^_", "", type) %in% rel_types) file.path("Output/figures_relative", bench) else base
  dir.create(d, recursive = TRUE, showWarnings = FALSE); d
}

labels <- c(TLR = "TLR", SOV = "SOV", EP1 = "Gaussian-Gamma EP", EP2 = "Structured Gaussian EP")
colors <- c(TLR = "#009E73", SOV = "#CC79A7", EP1 = "#0072B2", EP2 = "#D55E00")
method_order <- c("EP1", "EP2", "EPG", "MET", "SOV", "TLR")      # order of the legend and of the boxes (tweak here)
sigma_labels <- paste0("sigma[", seq_along(sigma_grid), "] == ", sigma_grid)     # plotmath: sigma[1] = 0.01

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
make_plot <- function(d, y, ylab, title, file, hline = 0, log_y = FALSE) {
  d <- d[is.finite(d[[y]]), ]                      # non-finite estimates cannot be drawn: see Output/tables/failures.csv
  if (log_y) d <- d[d[[y]] > 0, ]                  # zeros cannot be drawn on a log scale
  if (nrow(d) == 0) return(invisible(NULL))
  d$m_lab  <- factor(paste0("m == ", d$m),   levels = paste0("m == ", sort(unique(d$m))))        # panel titles: m = 64, nu = 5
  d$nu_lab <- factor(paste0("nu == ", d$df), levels = paste0("nu == ", sort(unique(d$df))))
  ylab <- ylabs[[y]]
  d$sigma_f <- factor(d$sigma_id, levels = seq_along(sigma_grid), labels = sigma_labels)
  present <- method_order[method_order %in% d$method]
  d$method <- factor(d$method, levels = present)         # the boxes follow the order of the legend
  mk <- function(outliers) {
    p <- ggplot(d, aes(x = sigma_f, y = .data[[y]], color = method)) +
      (if (is.na(hline)) NULL else geom_hline(yintercept = hline, color = "darkred")) + geom_boxplot(outlier.shape = if (outliers) 19 else NA) +
      facet_grid(nu_lab ~ m_lab, labeller = label_parsed) +
      scale_x_discrete(labels = function(l) parse(text = l)) +
      scale_color_manual("", values = colors[present], labels = labels[present], breaks = present) +
      labs(x = NULL, y = ylab, title = title) + theme(legend.position = "bottom", text = element_text(size = 14))
    if (log_y) p <- p + scale_y_log10()
    p
  }
  save_fig(mk(TRUE), file)                               # all the points
  p2 <- mk(FALSE)                                        # parallel figure: boxes and whiskers only, the axis zoomed on them
  save_fig(p2 + coord_cartesian(ylim = box_limits(p2, hline, log_y)), paste0(file, "_nooutliers"))
}

d <- readRDS("Output/collected.RDS")
parts <- list()
for (s in sort(unique(d$scenario))) {
  ds <- d[d$scenario == s, ]
  if (s == "A") for (r in sort(unique(ds$rho))) parts[[sprintf("A_rho%.2f", r)]] <- ds[ds$rho == r, ]
  else parts[[s]] <- ds
}

for (nm in names(parts)) {
  x <- parts[[nm]]; f <- function(suffix) file.path(fig_dir(suffix, "Output/figures", "vs_MET"), paste0(nm, suffix))
  title <- type_title(nm)
  make_plot(x, "diff_abs",     "log P - log P0 (nat)",                title, f("_logP_error"))
  make_plot(x, "abs_err",      "|log P - log P0| (nat)\nlog scale",                       title, f("_logP_abs_error"), hline = NA, log_y = TRUE)
  make_plot(x, "rel_err",      "(log P - log P0) / |log P0|", title, f("_logP_rel_error"))
  make_plot(x, "abs_rel_err",  "|log P - log P0| / |log P0|\nlog scale",                                       title, f("_logP_abs_rel_error"), hline = NA, log_y = TRUE)
  make_plot(x, "prob_rel_err", "(P - P0) / P0", title, f("_prob_rel_error"))
  make_plot(x[x$time_ratio > 0, ], "time_ratio", "time / time of MET\nlog scale",                           title, f("_time"), hline = 1, log_y = TRUE)
}
cat("(each figure also in a version without outliers: _nooutliers)\nFigures saved in Output/figures/ (the two relative errors in Output/figures_relative/vs_MET/)\n")
