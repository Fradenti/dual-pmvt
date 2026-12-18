# Computational costs: one figure with six panels (type of matrix A, B, C in the columns; elapsed time in seconds and ratio to the time of MET in the rows).
# x axis: dimension m (a factor); one colour per method; boxplots over the runs (thresholds or random vectors, degrees of freedom, matrices of the type and replicates).
# The runs that failed (no value returned, e.g. TLR for types B and C) are excluded. The ratio is computed run by run against the median time of MET in the same setting
# (same matrix, degrees of freedom and threshold). Writes Output/figures/computing_costs.pdf and .png (all the points) and computing_costs_nooutliers.pdf and .png
# (boxes and whiskers only, the axes adapted to them), and Output/tables/computing_costs.csv (median and quartiles).
# Run from the folder of the study, after the method scripts.
library(ggplot2)
theme_set(theme_bw())
# ---- Size of the figure (inches): tweak here
fig_width  <- 11
fig_height <- 6
labels <- c(MET = "MET", TLR = "TLR", SOV = "SOV", EP1 = "Gaussian-Gamma EP", EP2 = "Structured Gaussian EP")
colors <- c(MET = "black", TLR = "#009E73", SOV = "#CC79A7", EP1 = "#0072B2", EP2 = "#D55E00")
method_order <- c("EP1", "EP2", "MET", "SOV", "TLR")      # order of the legend and of the boxes (tweak here)
dir.create("Output/figures", recursive = TRUE, showWarnings = FALSE); dir.create("Output/tables", recursive = TRUE, showWarnings = FALSE)

files <- list.files("Results", pattern = "^(MET|TLR|SOV|EP1|EP2)_[ABC]\\.RDS$", full.names = TRUE)
if (length(files) == 0) stop("no results found in Results/: run this script from the folder of the study, after the method scripts")
raw <- do.call(rbind, lapply(files, function(f) { x <- readRDS(f); thr <- intersect(c("u", "sigma_id", "vector_id"), names(x))
  data.frame(method = x$method, scenario = x$scenario, matrix = x$matrix, m = x$m, df = x$df, setting = do.call(paste, c(x[thr], sep = "|")), logP = x$logP, time = x$time) }))
raw <- raw[!is.na(raw$logP) & !is.na(raw$time), ]
if (!"MET" %in% raw$method) stop("the results of MET are needed for the ratio")
raw$key <- paste(raw$matrix, raw$df, raw$setting)
met <- aggregate(time ~ key, raw[raw$method == "MET", ], median); names(met)[2] <- "time_met"
raw <- merge(raw, met, by = "key"); raw$ratio <- raw$time / raw$time_met

long <- rbind(data.frame(raw[, c("method", "scenario", "m")], measure = "time (s)", value = raw$time),
              data.frame(raw[raw$method != "MET", c("method", "scenario", "m")], measure = "time / time of MET", value = raw$ratio[raw$method != "MET"]))
long <- long[long$value > 0, ]
present <- method_order[method_order %in% long$method]
prep <- function(d) { d$method <- factor(d$method, levels = present); d$m_f <- factor(d$m, levels = sort(unique(long$m)))
  d$measure <- factor(d$measure, levels = c("time (s)", "time / time of MET")); d$type <- factor(paste("Type", d$scenario), levels = paste("Type", c("A", "B", "C"))); d }
long <- prep(long)
ref <- data.frame(measure = factor("time / time of MET", levels = levels(long$measure)), y = 1)
scales <- list(scale_y_log10(), scale_color_manual("", values = colors[present], labels = labels[present], breaks = present))
layout <- list(facet_grid(measure ~ type, scales = "free_y"), labs(x = "m", y = NULL), theme(legend.position = "bottom", text = element_text(size = 14)))
save_fig <- function(p, file) { ggsave(paste0(file, ".pdf"), p, width = fig_width, height = fig_height); ggsave(paste0(file, ".png"), p, width = fig_width, height = fig_height, dpi = 150) }

# ---- all the points
p <- ggplot(long, aes(x = m_f, y = value, color = method)) + geom_hline(data = ref, aes(yintercept = y), color = "darkred") + geom_boxplot() + scales + layout
save_fig(p, "Output/figures/computing_costs")

# ---- boxes and whiskers only: the statistics are computed here (quartiles, whiskers at 1.5 IQR, as in ggplot2), so that the axes of each row adapt to them
bs <- function(v) { q <- unname(quantile(v, c(0.25, 0.5, 0.75))); iq <- q[3] - q[1]
  c(lower = q[1], middle = q[2], upper = q[3], ymin = min(v[v >= q[1] - 1.5 * iq]), ymax = max(v[v <= q[3] + 1.5 * iq])) }
st <- aggregate(value ~ method + scenario + measure + m, long, bs); st <- do.call(data.frame, st); names(st) <- sub("^value\\.", "", names(st)); st <- prep(st)
p2 <- ggplot(st, aes(x = m_f, color = method, ymin = ymin, lower = lower, middle = middle, upper = upper, ymax = ymax)) +
  geom_hline(data = ref, aes(yintercept = y), color = "darkred") + geom_boxplot(stat = "identity") + scales + layout
save_fig(p2, "Output/figures/computing_costs_nooutliers")

out <- st[order(st$measure, st$scenario, st$method, st$m), c("measure", "scenario", "method", "m", "lower", "middle", "upper")]; names(out)[5:7] <- c("q25", "median", "q75")
write.csv(out, "Output/tables/computing_costs.csv", row.names = FALSE)
cat("Saved Output/figures/computing_costs(.pdf, .png), computing_costs_nooutliers(.pdf, .png) and Output/tables/computing_costs.csv\n")
