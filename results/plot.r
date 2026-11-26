library(ggplot2)
library(dplyr)
library(stringr)
library(tikzDevice)

use_tikz = TRUE

results_file = "results.csv"
stats_file   = "results_stats.csv"

### Style ####################################################################

# Style-guide palette: yellow for ACP, green for EACP (matches the IJCAI
# color-passing-epsilon paper).
palette_colors = c(
  rgb(247, 192,  26, maxColorValue=255),
  rgb( 78, 155, 133, maxColorValue=255),
  rgb( 37, 122, 164, maxColorValue=255),
  rgb( 86,  51,  94, maxColorValue=255)
)

algo_levels = c("LVE (ACP)", "LVE (ACP $\\pm \\varepsilon$)")
algo_colors = setNames(c(palette_colors[1], palette_colors[2]), algo_levels)
algo_ltys   = setNames(c("solid", "dashed"), algo_levels)
algo_shapes = setNames(c(19, 15), algo_levels)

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
    legend.position    = c(0.22, 0.91),
    legend.spacing.y   = unit(4, "pt"),
    plot.margin        = margin(2, 6, 1, 2)
  )

out_dir = normalizePath(file.path("..", "..", "files"), mustWork = FALSE)
file_prefix = file.path(out_dir, "commutative_approx_")

open_dev = function(name, width = 2.9, height = 1.6) {
  if (use_tikz) {
    tikz(paste0(file_prefix, name, ".tex"), standAlone = FALSE,
         width = width, height = height)
  } else {
    pdf(file = paste0(file_prefix, name, ".pdf"),
        width = width, height = height)
  }
}

### Data #####################################################################

data_main = read.csv(results_file, sep=",", dec=".", stringsAsFactors=FALSE)
data_stat = read.csv(stats_file,   sep=",", dec=".", stringsAsFactors=FALSE,
                     check.names=FALSE)

# total_t in results_stats.csv is in nanoseconds (e.g. 3.1M ≈ 3.1 ms).
data_stat = data_stat %>%
  transmute(instance = name, lve_time_ms = total_t / 1e6)

data = left_join(data_main, data_stat, by = "instance")

# Parse "true=X;false=Y" → numeric values.
quot_match = str_match(data$query_quotient, "true=([^;]+);false=(.+)")
data$quot_true  = suppressWarnings(as.numeric(quot_match[, 2]))
data$quot_false = suppressWarnings(as.numeric(quot_match[, 3]))

# Compression ratio (|M'| / |M|): 1.0 means no compression, smaller is better.
data$compression_ratio = data$perc_reduced_size

# Instance-level epsilon (parsed from filename: "...eps=0001..." → 0.001),
# used to pair ACP/EACP rows from the same generated instance.
data$instance_eps = as.numeric(
  str_match(data$instance, "eps=(\\d+)")[, 2]
) / 1000

# Display label for algorithms.
data$Algorithm = factor(
  ifelse(data$algo == "EACP", algo_levels[2], algo_levels[1]),
  levels = algo_levels
)

# Numeric divergence columns (replace "timeout"/"NaN" with NA).
data$kl_divergence = suppressWarnings(as.numeric(data$kl_divergence))
data$chan_dist     = suppressWarnings(as.numeric(data$chan_dist))

### Plot helpers #############################################################

plot_times = function(d) {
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
    scale_x_continuous(breaks = sort(unique(agg$d))) +
    scale_color_manual(values = algo_colors, drop = FALSE) +
    scale_linetype_manual(values = algo_ltys, drop = FALSE) +
    scale_shape_manual(values = algo_shapes, drop = FALSE) +
    base_theme
}

plot_compression = function(d) {
  agg = d %>%
    group_by(d, Algorithm) %>%
    summarise(mean_c = mean(compression_ratio, na.rm = TRUE), .groups = "drop") %>%
    filter(is.finite(mean_c))

  ggplot(agg, aes(x = d, y = mean_c,
                  color = Algorithm, linetype = Algorithm, shape = Algorithm)) +
    geom_line(linewidth = 0.45) +
    geom_point(size = 1.1) +
    xlab("domain size $d$") +
    ylab("$|M'| \\mathbin{/} |M|$") +
    scale_y_continuous(limits = c(0, 1.05), breaks = seq(0, 1, by = 0.25)) +
    scale_x_continuous(breaks = sort(unique(agg$d))) +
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

plot_quots = function(d) {
  eacp = filter(d, algo == "EACP")
  long = rbind(
    data.frame(d = eacp$d, quotient = eacp$quot_true),
    data.frame(d = eacp$d, quotient = eacp$quot_false)
  )
  long = long[is.finite(long$quotient), , drop = FALSE]
  if (nrow(long) == 0) return(NULL)

  # Symmetric y limits around 1, padded slightly beyond the observed spread.
  pad = max(abs(long$quotient - 1), na.rm = TRUE)
  pad = if (!is.finite(pad) || pad == 0) 1e-3 else pad * 1.1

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

### Main paper ###############################################################

# Two plots placed next to each other in the LaTeX figure: inference time and
# query-result quotient, both averaged over instances/k/eps.
open_dev("plot_times_avg")
print(plot_times(data))
dev.off()

p_quots = plot_quots(data)
if (!is.null(p_quots)) {
  open_dev("plot_quots_avg")
  print(p_quots)
  dev.off()
}

### Appendix #################################################################

# One slice per (k, instance_eps) pair. For each slice the appendix shows
# inference time, compression ratio, and query-result quotient.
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
    print(plot_times(slice))
    dev.off()

    # Only the smallest and largest eps slices of the compression plot are
    # used in the paper (they are placed side by side per k).
    if (eps_val %in% c(0.001, 0.1)) {
      open_dev(paste0("plot_comp_", s), height = 1.75)
      print(plot_compression(slice))
      dev.off()
    }

    p_q = plot_quots(slice)
    if (!is.null(p_q)) {
      open_dev(paste0("plot_quots_", s))
      print(p_q)
      dev.off()
    }
  }
}
