# Two compact figures of the validation study, one for constant thresholds (as the first study) and one for random thresholds (as the second one): boxplots of the
# error of EP1 and EP2 with respect to the reference value, with all the scenarios in the same image. Rows: type of matrix (A for each rho, B, C); columns: dimension m and
# degrees of freedom nu (nested strips); x axis: threshold c (constant) or sigma_1, sigma_2, sigma_3 (random). The boxes pool the matrices of the type (types B and C) and,
# for random thresholds, the random vectors. Written in Output/figures/compact_constant and compact_random (.pdf and .png). Run after 10_collect.R.
library(ggplot2)
theme_set(theme_bw())
# ---- Options (tweak here)
measure <- "dp"            # "dp": (p_hat - p_0)/p_0 ; "dlog": (log p_hat - log p_0)/|log p_0| ; "abslog": |log p_hat - log p_0| (logarithmic axis)
free_y  <- TRUE            # TRUE: each row of panels has its own vertical scale
size    <- c(13, 8.5)      # width and height (inches)
labels <- c(EP1 = "Gaussian-Gamma EP", EP2 = "Structured Gaussian EP"); colors <- c(EP1 = "#0072B2", EP2 = "#D55E00")
ylabs <- list(dp = expression((hat(p) - p[0]) / p[0]), dlog = expression((log ~ hat(p) - log ~ p[0]) / abs(log ~ p[0])), abslog = expression(abs(log ~ hat(p) - log ~ p[0])))
stopifnot(measure %in% names(ylabs))
d <- readRDS("Output/collected.RDS"); if (sum(!d$ok)) message(sum(!d$ok), " run(s) that did not converge are not drawn (Output/tables/excluded_runs.csv)")
d <- d[d$ok, ]; d$abslog <- pmax(d$abs_err, 1e-17); d$y <- d[[measure]]
type_title <- function(type, rho) { n <- max(length(type), length(rho)); type <- rep(type, length.out = n); rho <- rep(as.numeric(rho), length.out = n)
  ifelse(type == "A", sprintf('paste("Type A, ", rho == "%s")', formatC(rho, format = "f", digits = 2)), sprintf('"Type %s"', type)) }
lv <- type_title(c("A", "A", "A", "B", "C"), c(0.25, 0.50, 0.75, NA, NA))
for (thr in c("constant", "random")) {
  x <- d[d$thr_type == thr, ]
  x$type_lab <- factor(type_title(x$scenario, x$rho), levels = lv); x$method <- factor(x$method, levels = names(labels))
  x$m_lab  <- factor(paste0("m == ", x$m),   levels = paste0("m == ", sort(unique(x$m))))
  x$nu_lab <- factor(paste0("nu == ", x$df), levels = paste0("nu == ", sort(unique(x$df))))
  vals <- sort(unique(x$thr_value))
  if (thr == "constant") { x$xf <- factor(round(x$thr_value, 6), levels = round(vals, 6)); xs <- scale_x_discrete(breaks = levels(x$xf)[c(1, 3, 5, 7, 9, 11)]); xl <- labs(x = "c")
  } else { x$xf <- factor(x$thr_value, levels = vals, labels = sprintf("sigma[%d] == %s", seq_along(vals), format(vals))); xs <- scale_x_discrete(labels = function(l) parse(text = l)); xl <- labs(x = NULL) }
  p <- ggplot(x, aes(x = xf, y = y, color = method)) + { if (measure != "abslog") geom_hline(yintercept = 0, color = "darkred", linewidth = 0.4) } + geom_boxplot(outlier.size = 0.5, linewidth = 0.35) +
    { if (measure == "abslog") scale_y_log10() } + facet_grid(type_lab ~ m_lab + nu_lab, labeller = label_parsed, scales = if (free_y) "free_y" else "fixed") + xs + xl + labs(y = ylabs[[measure]]) +
    scale_color_manual("", values = colors, labels = labels, breaks = names(labels)) + theme(legend.position = "bottom", text = element_text(size = 12), axis.text.x = element_text(size = 9))
  f <- file.path("Output/figures", paste0("compact_", thr)); ggsave(paste0(f, ".pdf"), p, width = size[1], height = size[2]); ggsave(paste0(f, ".png"), p, width = size[1], height = size[2], dpi = 150)
}
cat("Saved Output/figures/compact_constant and compact_random (.pdf, .png)\n")
