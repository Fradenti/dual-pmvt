# Compact figures of the relative error, one for each degree of freedom (the two values of nu are NOT pooled), for all the cases of the study (boxplots over the runs).
# Two figures, each on the log scale, (log p_hat - log p_0) / |log p_0|, and on the probability scale, (p_hat - p_0) / p_0, with and without outliers (_nooutliers):
#   <measure>_A_rho0.50_BC    main figure: type A with rho = 0.50 (against the exact value), type B and type C (against MET); rows = type x nu, columns = dimension m, x axis = sigma_1, sigma_2, sigma_3;
#   <measure>_A_rho0.25_0.75  supplement: type A with rho = 0.25 and rho = 0.75 (against the exact value); rows = rho x nu.
# <measure> is dlog or dp. The boxes pool the matrices of the type (one per dimension) and the 30 runs on the random vector. Negative values: underestimation.
# Written in Output/figures_relative/compact/. Run from the folder of the study, AFTER 26_collect.R (Output/collected.RDS) and 28_plots_exact.R (Output/exact_reference_A_v2.RDS).
library(ggplot2)
theme_set(theme_bw())
# ---- Options (tweak here)
measures    <- c("dlog", "dp")        # "dlog": (log p_hat - log p_0) / |log p_0| ; "dp": (p_hat - p_0) / p_0
rho_main    <- 0.50                   # value of rho of type A in the main figure
rho_supp    <- c(0.25, 0.75)          # values of rho of type A in the supplement figure
size_main   <- c(10, 10.5)              # width and height (inches) of the main figure
size_supp   <- c(10, 7.5)             # width and height (inches) of the supplement figure
free_y      <- TRUE                   # TRUE: each row of panels has its own vertical scale; FALSE: one scale for all the rows
methods_A   <- c("EP1", "EP2", "MET", "SOV", "TLR")
labels <- c(MET = "MET", TLR = "TLR", SOV = "SOV", EP1 = "Gaussian-Gamma EP", EP2 = "Structured Gaussian EP")
colors <- c(MET = "black", TLR = "#009E73", SOV = "#CC79A7", EP1 = "#0072B2", EP2 = "#D55E00")
method_order <- c("EP1", "EP2", "MET", "SOV", "TLR")      # order of the legend and of the boxes
ylabs <- list(dlog = expression((log ~ hat(p) - log ~ p[0]) / abs(log ~ p[0])), dp = expression((hat(p) - p[0]) / p[0]))
dir.create("Output/figures_relative/compact", recursive = TRUE, showWarnings = FALSE)

# ---- strip titles (plotmath): "Type A, rho = 0.50", "Type B", ...; and "nu = 5"
type_title <- function(type, rho) { n <- max(length(type), length(rho)); type <- rep(type, length.out = n); rho <- rep(as.numeric(rho), length.out = n)
  ifelse(type == "A", sprintf('paste("Type A, ", rho == "%s")', formatC(rho, format = "f", digits = 2)), sprintf('"Type %s"', type)) }

# ---- type A: error of every run against the exact value
cache <- "Output/exact_reference_A_v2.RDS"
if (!file.exists(cache)) stop("exact values not found: run 28_plots_exact.R first (Output/exact_reference_A_v2.RDS)")
ref <- readRDS(cache)
fA <- file.path("Results", paste0(methods_A, "_A.RDS")); fA <- fA[file.exists(fA)]
if (length(fA) == 0) stop("no results of type A found in Results/: run this script from the folder of the study")
A <- do.call(rbind, lapply(fA, function(f) { x <- readRDS(f); data.frame(method = x$method, rho = x$rho, m = x$m, df = x$df, sigma_id = x$sigma_id, vector_id = x$vector_id, sigma = x$sigma, logP = x$logP) }))
A$key <- sprintf("%.4f|%d|%d|%d|%d", A$rho, A$m, A$df, A$sigma_id, A$vector_id); A <- merge(A, ref, by = "key")
A <- A[is.finite(A$logP), ]; delta <- A$logP - A$logP_exact
A <- data.frame(type = "A", rho = A$rho, df = A$df, m = A$m, method = A$method, x = A$sigma, dlog = delta / abs(A$logP_exact), dp = expm1(delta))

# ---- types B and C: errors against MET, from the collection step
cb <- "Output/collected.RDS"
if (!file.exists(cb)) stop("Output/collected.RDS not found: run 26_collect.R first")
d <- readRDS(cb); d <- d[d$scenario %in% c("B", "C"), ]
BC <- data.frame(type = d$scenario, rho = NA_real_, df = d$df, m = d$m, method = d$method, x = d$sigma, dlog = d$rel_err, dp = d$prob_rel_err)
all <- rbind(A, BC)
bad <- sum(!is.finite(all$dlog) | !is.finite(all$dp)); if (bad > 0) message(bad, " runs with a non-finite estimate are not drawn")
all <- all[is.finite(all$dlog) & is.finite(all$dp), ]

# ---- figures
bs <- function(v) { q <- unname(quantile(v, c(0.25, 0.5, 0.75))); iq <- q[3] - q[1]
  c(lower = q[1], middle = q[2], upper = q[3], ymin = min(v[v >= q[1] - 1.5 * iq]), ymax = max(v[v <= q[3] + 1.5 * iq])) }
make_figs <- function(d, spec, measure, file, size) {
  lv <- type_title(spec$type, spec$rho); d$type_lab <- type_title(d$type, d$rho); d <- d[d$type_lab %in% lv, ]; d$type_lab <- factor(d$type_lab, levels = lv)
  d$nu_lab <- factor(paste0("nu == ", d$df), levels = paste0("nu == ", sort(unique(all$df))))
  d$m_lab <- factor(paste0("m == ", d$m), levels = paste0("m == ", sort(unique(d$m)))); d$y <- d[[measure]]
  present <- method_order[method_order %in% d$method]; d$method <- factor(d$method, levels = present); sg <- sort(unique(all$x));d$xf <- factor(d$x, levels = sg, labels = sprintf("sigma == %s", as.character(sg)))
  common <- list(facet_grid(type_lab + nu_lab ~ m_lab, labeller = label_parsed, scales = if (free_y) "free_y" else "fixed"), scale_x_discrete(labels = function(l) parse(text = l)), labs(x = NULL, y = ylabs[[measure]]),
                 scale_color_manual("", values = colors[present], labels = labels[present], breaks = present), theme(legend.position = "bottom", text = element_text(size = 13)))
  save_fig <- function(p, f) { ggsave(paste0(f, ".pdf"), p, width = size[1], height = size[2]); ggsave(paste0(f, ".png"), p, width = size[1], height = size[2], dpi = 150) }
  p <- ggplot(d, aes(x = xf, y = y, color = method)) + geom_hline(yintercept = 0, color = "darkred", linewidth = 0.4) + geom_boxplot(outlier.size = 0.6) + common
  save_fig(p, file)
  st <- aggregate(y ~ type_lab + nu_lab + m_lab + xf + method, d, bs); st <- do.call(data.frame, st); names(st) <- sub("^y\\.", "", names(st))
  p2 <- ggplot(st, aes(x = xf, color = method, ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax)) +
    geom_hline(yintercept = 0, color = "darkred", linewidth = 0.4) + geom_boxplot(stat = "identity") + common
  save_fig(p2, paste0(file, "_nooutliers"))
}
spec_main <- data.frame(type = c("A", "B", "C"), rho = c(rho_main, NA, NA))
spec_supp <- data.frame(type = "A", rho = rho_supp)
for (me in measures) {
  make_figs(all, spec_main, me, file.path("Output/figures_relative/compact", paste0(me, "_A_rho", formatC(rho_main, format = "f", digits = 2), "_BC")), size_main)
  make_figs(all, spec_supp, me, file.path("Output/figures_relative/compact", paste0(me, "_A_rho", paste(formatC(rho_supp, format = "f", digits = 2), collapse = "_"))), size_supp)
}
cat("Saved in Output/figures_relative/compact/:", paste(sort(unique(sub("\\.(pdf|png)$", "", list.files("Output/figures_relative/compact", pattern = "^(dlog|dp)_A_")))), collapse = ", "), "\n")
