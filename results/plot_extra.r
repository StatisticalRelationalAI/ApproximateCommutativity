library(ggplot2)
library(dplyr)
library(tidyr)
library(stringr)
library(tikzDevice)

use_tikz = TRUE

results_file = "results.csv"
stats_file   = "results_stats.csv"

### Style ####################################################################
# Matches plot.r so the new figures look identical to the existing ones.

palette_colors = c(
  rgb(247, 192,  26, maxColorValue=255),  # ACP        (yellow)
  rgb( 78, 155, 133, maxColorValue=255),  # eps-ACP    (green)
  rgb( 37, 122, 164, maxColorValue=255),  # accent 1   (blue)
  rgb( 86,  51,  94, maxColorValue=255)   # accent 2   (purple)
)

algo_levels = c("LVE (ACP)", "LVE (ACP $\\pm \\varepsilon$)")
algo_colors = setNames(c(palette_colors[1], palette_colors[2]), algo_levels)
algo_ltys   = setNames(c("solid", "dashed"), algo_levels)
algo_shapes = setNames(c(19, 15), algo_levels)

eps_levels  = c("$\\varepsilon = 0.001$",
                "$\\varepsilon = 0.01$",
                "$\\varepsilon = 0.1$")
eps_colors  = setNames(palette_colors[2:4], eps_levels)
eps_ltys    = setNames(c("solid", "dashed", "dotted"), eps_levels)
eps_shapes  = setNames(c(15, 17, 18), eps_levels)

inst_levels = c("employee", "epidemic")
inst_colors = setNames(c(palette_colors[3], palette_colors[4]), inst_levels)
inst_ltys   = setNames(c("solid", "dashed"), inst_levels)
inst_shapes = setNames(c(16, 17), inst_levels)

base_theme = theme_classic(base_size = 9) +
  theme(
    axis.line.x  = element_line(arrow = grid::arrow(length = unit(0.08, "cm"))),
    axis.line.y  = element_line(arrow = grid::arrow(length = unit(0.08, "cm"))),
    axis.title   = element_text(size = 9),
    axis.text    = element_text(size = 8),
    legend.title = element_blank(),
    legend.text  = element_text(size = 7, margin = margin(r = 6, unit = "pt")),
    legend.background  = element_rect(fill = NA),
    legend.key.height  = unit(0.5, "lines"),
    legend.key.width   = unit(0.9, "lines"),
    legend.margin      = margin(0, 0, 0, 0),
    legend.box.spacing = unit(2, "pt"),
    legend.position    = c(0.22, 0.85),
    plot.margin        = margin(2, 6, 1, 2)
  )

# Where to write the .tex fragments. The paper inputs them from ../../files/.
out_dir = normalizePath(file.path("..", "..", "files"), mustWork = FALSE)
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
file_prefix = file.path(out_dir, "commutative_approx_")

open_dev = function(name, width = 2.9, height = 1.6) {
  path = paste0(file_prefix, name, ".tex")
  if (use_tikz) {
    tikz(path, standAlone = FALSE, width = width, height = height)
  } else {
    pdf(file = sub("\\.tex$", ".pdf", path), width = width, height = height)
  }
}

### Data #####################################################################

data_main = read.csv(results_file, sep=",", dec=".", stringsAsFactors=FALSE)
data_stat = read.csv(stats_file,   sep=",", dec=".", stringsAsFactors=FALSE,
                     check.names=FALSE)

# total_t in results_stats.csv is in nanoseconds.
data_stat = data_stat %>%
  transmute(instance = name, lve_time_ms = total_t / 1e6)

data = left_join(data_main, data_stat, by = "instance")

# Compression ratio (smaller is better).
data$compression_ratio = data$perc_reduced_size

# Parse "true=X;false=Y" -> numeric quotients (used by the query-quotient plot).
quot_match = str_match(data$query_quotient, "true=([^;]+);false=(.+)")
data$quot_true  = suppressWarnings(as.numeric(quot_match[, 2]))
data$quot_false = suppressWarnings(as.numeric(quot_match[, 3]))

# Instance-level epsilon parsed from filename (e.g. "...eps=0001..." -> 0.001),
# so that we can pair ACP rows (epsilon = 0 in the CSV) with the EACP rows from
# the same generated instance.
data$instance_eps = as.numeric(
  str_match(data$instance, "eps=(\\d+)")[, 2]
) / 1000

# Algorithm label.
data$Algorithm = factor(
  ifelse(data$algo == "EACP", algo_levels[2], algo_levels[1]),
  levels = algo_levels
)

# Eps label (only meaningful for EACP rows; ACP rows are tagged by paired eps).
data$EpsLabel = factor(
  ifelse(data$instance_eps == 0.001, eps_levels[1],
  ifelse(data$instance_eps == 0.01,  eps_levels[2], eps_levels[3])),
  levels = eps_levels
)

# Pretty instance label (file uses "epid", paper uses "epidemic").
data$InstanceClean = ifelse(grepl("^epid", data$instance), "epidemic", "employee")
data$InstanceLabel = factor(data$InstanceClean, levels = inst_levels)

# Numeric error columns.
data$kl_divergence = suppressWarnings(as.numeric(data$kl_divergence))
data$chan_dist     = suppressWarnings(as.numeric(data$chan_dist))

### Helpers ##################################################################

# Symmetric log scale that survives very small / zero values by lifting them
# to a small floor before transformation.
floor_log = function(x, floor_val) pmax(x, floor_val)

x_breaks = function(d_values) sort(unique(d_values))

### Main-paper additions #####################################################
# Two panels that complement the existing run-time / quotient figure: the
# compression that drives the speed-up, and the approximation error that the
# eps-relaxation introduces.

# --- (a) compression ratio averaged --------------------------------------
plot_comp_avg = function(d) {
  agg = d %>%
    group_by(d, Algorithm) %>%
    summarise(mean_c = mean(compression_ratio, na.rm = TRUE),
              .groups = "drop") %>%
    filter(is.finite(mean_c))

  ggplot(agg, aes(x = d, y = mean_c,
                  color = Algorithm, linetype = Algorithm, shape = Algorithm)) +
    geom_line(linewidth = 0.45) +
    geom_point(size = 1.1) +
    xlab("domain size $d$") +
    ylab("$|M'| \\mathbin{/} |M|$") +
    scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, by = 0.25)) +
    scale_x_continuous(breaks = x_breaks(agg$d)) +
    scale_color_manual(values = algo_colors, drop = FALSE) +
    scale_linetype_manual(values = algo_ltys, drop = FALSE) +
    scale_shape_manual(values = algo_shapes, drop = FALSE) +
    base_theme +
    theme(
      legend.position    = "bottom",
      legend.direction   = "horizontal",
      legend.box.spacing = unit(2, "pt")
    )
}

# --- (b) KL divergence averaged ------------------------------------------
# Only EACP contributes a non-zero KL (ACP is exact). Plot only EACP, split by
# eps so the reader can see that the approximation error remains tiny across
# all relaxation strengths.
plot_error_avg = function(d, metric = "kl_divergence",
                          y_label = "KL divergence",
                          y_floor = 1e-18) {
  eacp = filter(d, algo == "EACP")
  eacp$y = eacp[[metric]]
  agg = eacp %>%
    group_by(d, EpsLabel) %>%
    summarise(mean_e = mean(y, na.rm = TRUE), .groups = "drop") %>%
    filter(is.finite(mean_e))
  agg$mean_e = floor_log(agg$mean_e, y_floor)

  ggplot(agg, aes(x = d, y = mean_e,
                  color = EpsLabel, linetype = EpsLabel, shape = EpsLabel)) +
    geom_line(linewidth = 0.45) +
    geom_point(size = 1.1) +
    xlab("domain size $d$") +
    ylab(y_label) +
    scale_y_log10() +
    annotation_logticks(sides = "l", short = unit(0.04, "cm"),
                        mid = unit(0.06, "cm"), long = unit(0.08, "cm"),
                        size = 0.2) +
    scale_x_continuous(breaks = x_breaks(agg$d)) +
    scale_color_manual(values = eps_colors, drop = FALSE) +
    scale_linetype_manual(values = eps_ltys, drop = FALSE) +
    scale_shape_manual(values = eps_shapes, drop = FALSE) +
    base_theme +
    theme(legend.position = c(0.32, 0.88))
}

# open_dev("plot_comp_avg")
# print(plot_comp_avg(data))
# dev.off()

# open_dev("plot_error_avg")
# print(plot_error_avg(data, "chan_dist", "Chan distance"))
# dev.off()

### Appendix additions #######################################################

# Query-quotient plot. This mirrors plot_quots() from plot.r but forces the
# value y = 1 to appear as an explicit y-axis tick (the default auto-breaks
# typically land on 0.4 / 0.8 / 1.2 / 1.6 and skip 1, which makes it hard to
# read off whether the quotient is above or below the reference value).
plot_quots = function(d) {
  eacp = filter(d, algo == "EACP")
  long = rbind(
    data.frame(d = eacp$d, quotient = eacp$quot_true),
    data.frame(d = eacp$d, quotient = eacp$quot_false)
  )
  long = long[is.finite(long$quotient), , drop = FALSE]
  if (nrow(long) == 0) return(NULL)

  pad = max(abs(long$quotient - 1), na.rm = TRUE)
  pad = if (!is.finite(pad) || pad == 0) 1e-3 else pad * 1.1

  # Fixed pretty breaks: every 0.2 around the reference value y = 1, which is
  # always labelled. Ticks outside the (data-driven) y-limits are clipped.
  breaks = seq(0.2, 1.8, by = 0.2)

  ggplot(long, aes(x = as.factor(d), y = quotient)) +
    geom_boxplot(color = palette_colors[2], fill = palette_colors[2],
                 alpha = 0.2, outlier.size = 0.4) +
    xlab("domain size $d$") +
    ylab("$p' \\mathbin{/} p$") +
    scale_y_continuous(breaks = breaks) +
    coord_cartesian(ylim = c(1 - pad, 1 + pad)) +
    base_theme +
    theme(legend.position = "none")
}

# (1) LVE inference time per slice. Same scaffolding as plot.r's per-slice
#     compression/quotient figures.
plot_times_slice = function(d) {
  agg = d %>%
    group_by(d, Algorithm) %>%
    summarise(mean_t = mean(lve_time_ms, na.rm = TRUE), .groups = "drop") %>%
    filter(is.finite(mean_t))

  ggplot(agg, aes(x = d, y = mean_t,
                  color = Algorithm, linetype = Algorithm, shape = Algorithm)) +
    geom_line(linewidth = 0.45) +
    geom_point(size = 1.1) +
    xlab("domain size $d$") +
    ylab("time (ms)") +
    scale_y_log10() +
    scale_x_continuous(breaks = x_breaks(agg$d)) +
    scale_color_manual(values = algo_colors, drop = FALSE) +
    scale_linetype_manual(values = algo_ltys, drop = FALSE) +
    scale_shape_manual(values = algo_shapes, drop = FALSE) +
    base_theme
}

# (2) Per-slice error plots. Only EACP rows; nothing to plot if there are no
#     usable rows.
plot_error_slice = function(d, metric, y_label, y_floor = 1e-18) {
  eacp = filter(d, algo == "EACP")
  eacp$y = eacp[[metric]]
  eacp = eacp[is.finite(eacp$y) & eacp$y > 0, , drop = FALSE]
  if (nrow(eacp) == 0) return(NULL)
  eacp$y = floor_log(eacp$y, y_floor)

  agg = eacp %>%
    group_by(d) %>%
    summarise(mean_e = mean(y, na.rm = TRUE),
              max_e  = max(y, na.rm = TRUE), .groups = "drop") %>%
    pivot_longer(c(mean_e, max_e), names_to = "stat", values_to = "val")
  agg$stat = factor(ifelse(agg$stat == "mean_e", "mean", "max"),
                    levels = c("mean", "max"))

  stat_colors = setNames(c(palette_colors[2], palette_colors[4]),
                         c("mean", "max"))
  stat_ltys   = setNames(c("solid", "dashed"), c("mean", "max"))
  stat_shapes = setNames(c(16, 17), c("mean", "max"))

  ggplot(agg, aes(x = d, y = val,
                  color = stat, linetype = stat, shape = stat)) +
    geom_line(linewidth = 0.45) +
    geom_point(size = 1.1) +
    xlab("domain size $d$") +
    ylab(y_label) +
    scale_y_log10() +
    scale_x_continuous(breaks = x_breaks(agg$d)) +
    scale_color_manual(values = stat_colors, drop = FALSE) +
    scale_linetype_manual(values = stat_ltys, drop = FALSE) +
    scale_shape_manual(values = stat_shapes, drop = FALSE) +
    base_theme
}

# (3) Compression for a single instance class. The paper inputs two such
#     plots (one for "employee", one for "epidemic") into a subfigure pair so
#     they can be sized like every other side-by-side panel in the appendix.
plot_comp_single_instance = function(d, instance_name) {
  agg = d %>%
    filter(InstanceClean == instance_name) %>%
    group_by(d, Algorithm) %>%
    summarise(mean_c = mean(compression_ratio, na.rm = TRUE),
              .groups = "drop") %>%
    filter(is.finite(mean_c))

  ggplot(agg, aes(x = d, y = mean_c,
                  color = Algorithm, linetype = Algorithm, shape = Algorithm)) +
    geom_line(linewidth = 0.45) +
    geom_point(size = 1.1) +
    xlab("domain size $d$") +
    ylab("$|M'| \\mathbin{/} |M|$") +
    scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, by = 0.25)) +
    scale_x_continuous(breaks = x_breaks(agg$d)) +
    scale_color_manual(values = algo_colors, drop = FALSE) +
    scale_linetype_manual(values = algo_ltys, drop = FALSE) +
    scale_shape_manual(values = algo_shapes, drop = FALSE) +
    base_theme +
    theme(
      legend.position    = "bottom",
      legend.direction   = "horizontal",
      legend.box.spacing = unit(2, "pt")
    )
}

# (4) LVE speed-up factor (ACP time / EACP time) on a single axis, averaged
#     across queries / instances / eps. Communicates the "why this matters"
#     bottom line of the whole evaluation in one curve.
plot_speedup_avg = function(d) {
  wide = d %>%
    group_by(d, algo) %>%
    summarise(mean_t = mean(lve_time_ms, na.rm = TRUE), .groups = "drop") %>%
    pivot_wider(names_from = algo, values_from = mean_t)
  wide$speedup = wide$ACP / wide$EACP

  ggplot(wide, aes(x = d, y = speedup)) +
    geom_line(linewidth = 0.45, color = palette_colors[2]) +
    geom_point(size = 1.1, color = palette_colors[2], shape = 15) +
    xlab("domain size $d$") +
    ylab("speedup") +
    scale_y_log10() +
    scale_x_continuous(breaks = x_breaks(wide$d)) +
    base_theme +
    theme(legend.position = "none")
}

# (5) Color-passing run time itself (i.e. the wall-clock cost of the algorithm
#     that produced the compressed model, before inference). This plot reports
#     the cost of color-passing itself, not of LVE downstream, so the legend
#     drops the "LVE" qualifier and shows just "ACP" / "ACP $\pm \varepsilon$".
plot_cpruntime_avg = function(d) {
  agg = d %>%
    group_by(d, Algorithm) %>%
    summarise(mean_t = mean(runtime, na.rm = TRUE), .groups = "drop") %>%
    filter(is.finite(mean_t) & mean_t > 0)

  cp_labels = c("ACP", "ACP $\\pm \\varepsilon$")

  ggplot(agg, aes(x = d, y = mean_t,
                  color = Algorithm, linetype = Algorithm, shape = Algorithm)) +
    geom_line(linewidth = 0.45) +
    geom_point(size = 1.1) +
    xlab("domain size $d$") +
    ylab("time (s)") +
    scale_y_log10() +
    scale_x_continuous(breaks = x_breaks(agg$d)) +
    scale_color_manual(values = algo_colors, labels = cp_labels, drop = FALSE) +
    scale_linetype_manual(values = algo_ltys, labels = cp_labels, drop = FALSE) +
    scale_shape_manual(values = algo_shapes, labels = cp_labels, drop = FALSE) +
    base_theme +
    theme(legend.position = c(0.18, 0.92))
}

# --- per-slice writes ----------------------------------------------------
k_values   = sort(unique(data$k))
eps_values = sort(unique(data$instance_eps))

slug = function(k_val, eps_val) {
  eps_str = sub("\\.", "p", format(eps_val, nsmall = 3, trim = TRUE))
  paste0("k=", k_val, "_eps=", eps_str)
}

for (k_val in k_values) {
  for (eps_val in eps_values) {
    slice = filter(data, k == k_val & instance_eps == eps_val)
    if (nrow(slice) == 0) next
    s = slug(k_val, eps_val)

    open_dev(paste0("plot_times_", s))
    print(plot_times_slice(slice))
    dev.off()

    # Overwrite plot.r's per-slice quots figure so that y = 1 is a tick.
    p_q = plot_quots(slice)
    if (!is.null(p_q)) {
      open_dev(paste0("plot_quots_", s))
      print(p_q)
      dev.off()
    }
  }
}

# Averaged query-quotient plot (same override as the per-slice version).
p_quots_avg = plot_quots(data)
if (!is.null(p_quots_avg)) {
  open_dev("plot_quots_avg")
  print(p_quots_avg)
  dev.off()
}

# --- aggregate writes ----------------------------------------------------
open_dev("plot_comp_instance_employee", height = 1.75)
print(plot_comp_single_instance(data, "employee"))
dev.off()

open_dev("plot_comp_instance_epidemic", height = 1.75)
print(plot_comp_single_instance(data, "epidemic"))
dev.off()

open_dev("plot_speedup_avg")
print(plot_speedup_avg(data))
dev.off()

open_dev("plot_cpruntime_avg")
print(plot_cpruntime_avg(data))
dev.off()
