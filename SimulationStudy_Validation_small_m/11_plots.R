# Figures of the validation study: boxplots of the error of EP1 and EP2 against the reference value (essentially exact), for constant and random
# thresholds. For each kind of threshold and each measure, two figures: type A with rho = rho_main together with types B and C (rows: type x degrees of freedom,
# columns: dimension m), and type A with the other values of rho (rho_supp). Measures: "dlog" = (log p_hat - log p_0)/|log p_0|, "dp" = (p_hat - p_0)/p_0,
# "abslog" = |log p_hat - log p_0| (logarithmic axis). The boxes pool the matrices of the type (and, for random thresholds, the random vectors).
# Written in Output/figures/. Run after 10_collect.R.
library(ggplot2)
theme_set(theme_bw())
# ---- Options (tweak here)
measures    <- c("dlog", "dp", "abslog")
rho_main    <- 0.50
rho_supp    <- c(0.25, 0.75)
size_main   <- c(9, 9)           # width and height (inches) of the main figures
size_supp   <- c(9, 6.5)         # width and height (inches) of the supplement figures
free_y      <- TRUE              # TRUE: each row of panels has its own vertical scale
labels <- c(EP1 = "Gaussian-Gamma EP", EP2 = "Structured Gaussian EP")
colors <- c(EP1 = "#0072B2", EP2 = "#D55E00")
ylabs <- list(dlog = expression((log ~ hat(p) - log ~ p[0]) / abs(log ~ p[0])), dp = expression((hat(p) - p[0]) / p[0]),
              abslog = expression(abs(log ~ hat(p) - log ~ p[0])))
dir.create("Output/figures", recursive = TRUE, showWarnings = FALSE)
d <- readRDS("Output/collected.RDS"); if (sum(!d$ok)) message(sum(!d$ok), " run(s) that did not converge are not drawn (Output/tables/excluded_runs.csv)"); d <- d[d$ok, ]; d$abslog <- pmax(d$abs_err, 1e-17)

type_title <- function(type, rho) { n <- max(length(type), length(rho)); type <- rep(type, length.out = n); rho <- rep(as.numeric(rho), length.out = n)
  ifelse(type == "A", sprintf('paste("Type A, ", rho == "%s")', formatC(rho, format = "f", digits = 2)), sprintf('"Type %s"', type)) }
make_fig <- function(d, spec, thr, measure, file, size) {
  d <- d[d$thr_type == thr, ]; lv <- type_title(spec$type, spec$rho); d$type_lab <- type_title(d$scenario, d$rho); d <- d[d$type_lab %in% lv, ]
  d$type_lab <- factor(d$type_lab, levels = lv); d$nu_lab <- factor(paste0("nu == ", d$df), levels = paste0("nu == ", sort(unique(d$df))))
  d$m_lab <- factor(paste0("m == ", d$m), levels = paste0("m == ", sort(unique(d$m)))); d$y <- d[[measure]]; d$method <- factor(d$method, levels = names(labels))
  vals <- sort(unique(d$thr_value))
  if (thr == "constant") { d$xf <- factor(round(d$thr_value, 6), levels = round(vals, 6)); xl <- labs(x = "c"); xs <- NULL
  } else { d$xf <- factor(d$thr_value, levels = vals, labels = sprintf("sigma[%d] == %s", seq_along(vals), format(vals))); xl <- labs(x = NULL); xs <- scale_x_discrete(labels = function(l) parse(text = l)) }
  p <- ggplot(d, aes(x = xf, y = y, color = method)) + { if (measure != "abslog") geom_hline(yintercept = 0, color = "darkred", linewidth = 0.4) } + geom_boxplot(outlier.size = 0.6) +
    { if (measure == "abslog") scale_y_log10() } + facet_grid(type_lab + nu_lab ~ m_lab, labeller = label_parsed, scales = if (free_y) "free_y" else "fixed") + xs + xl + labs(y = ylabs[[measure]]) +
    scale_color_manual("", values = colors, labels = labels, breaks = names(labels)) + theme(legend.position = "bottom", text = element_text(size = 13))
  ggsave(paste0(file, ".pdf"), p, width = size[1], height = size[2]); ggsave(paste0(file, ".png"), p, width = size[1], height = size[2], dpi = 150)
}
spec_main <- data.frame(type = c("A", "B", "C"), rho = c(rho_main, NA, NA)); spec_supp <- data.frame(type = "A", rho = rho_supp)
for (thr in c("constant", "random")) for (me in measures) {
  make_fig(d, spec_main, thr, me, file.path("Output/figures", sprintf("%s_%s_A_rho%.2f_BC", thr, me, rho_main)), size_main)
  make_fig(d, spec_supp, thr, me, file.path("Output/figures", sprintf("%s_%s_A_rho%s", thr, me, paste(sprintf("%.2f", rho_supp), collapse = "_"))), size_supp)
}
cat("Saved", length(list.files("Output/figures", pattern = "\\.png$")), "figures in Output/figures/\n")
