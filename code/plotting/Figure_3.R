# Figure 3. Drug nomination, library composition and reporter calibration.
# Run from the project root.

library(ggplot2)
library(cowplot)
library(grid)
library(dplyr)

set.seed(20261103)
theme_set(theme_cowplot(font_family = "Arial", font_size = 11, line_size = .35) +
  theme(
    axis.text = element_text(size = 10.5, colour = "black"), axis.title = element_text(size = 11),
    legend.text = element_text(size = 10.5), legend.title = element_text(size = 10.5),
    strip.text = element_text(size = 11), strip.background = element_blank(),
    plot.margin = margin(2, 2, 2, 2, "mm"), legend.key.size = unit(3, "mm")
  ))

out <- "results/figures/Figure_3"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# 3a and 3d are diagrams in the figure deck.
# Panel b: Three OCTAD nomination lists
p_b <- readRDS("data/inputs/submission/objects/Figure_3/Fig3_b.rds")
ggsave(file.path(out, "Fig3_b.png"), p_b,
  width = 101.95, height = 90.66, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

# 3c. Count library entries by annotated pathway.
library_data <- read.csv("data/inputs/submission/source_data/Figure_3/c/fig1c_library_composition.csv")
library_data <- library_data[order(-library_data$n_compounds, !library_data$is_residual), ]
library_data$mce_pathway <- factor(library_data$mce_pathway, rev(library_data$mce_pathway))
p_c <- ggplot(library_data, aes(n_compounds, mce_pathway)) +
  geom_col(fill = "#1F78B4", width = .72) +
  geom_text(aes(label = n_compounds), hjust = -.2, family = "Arial", size = 10.5 / .pt) +
  scale_x_continuous(expand = expansion(mult = c(0, .12))) +
  labs(x = "Library entries", y = NULL) +
  theme_cowplot(font_family = "Arial", font_size = 11)
ggsave(file.path(out, "Fig3_c.png"), p_c,
  width = 110, height = 95, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

# 3e. Show both lines at 1,250, 2,500 and 5,000 cells per well.
calibration <- "results/reporter_calibration"
densities <- c(1250, 2500, 5000)
models <- c("LASCPC-01", "LASCPC-AR")
colors <- c("#A6CEE3", "#FDBF6F")
channels <- c("Firefly", "Renilla", "ratio")
long <- read.csv(file.path(calibration, "plot_values.csv"))
long$cell_line <- factor(long$cell_line, levels = models)
means <- read.csv(file.path(calibration, "well_means.csv"))
stats <- read.csv(file.path(calibration, "statistics.csv"))
panels <- list()
titles <- c(Firefly = "FLuc (RLU)", Renilla = "RLuc (RLU)", ratio = "FLuc/RLuc")
for (channel in channels) {
  log_axis <- channel != "ratio"
  title <- titles[[channel]]
  points <- filter(long, readout == channel)
  bars <- filter(means, readout == channel)
  labels <- filter(stats, readout == channel)
  labels$height <- if (log_axis) labels$maximum * 1.13 else labels$maximum + .06
  p <- ggplot(points) +
    geom_point(aes(x, signal, fill = cell_line), shape = 21, size = 1.8, stroke = .28) +
    geom_segment(data = bars, aes(
      x = center - .12, xend = center + .12, y = mean,
      yend = mean
    ), linewidth = .45) +
    geom_segment(data = labels, aes(
      x = middle - .19, xend = middle + .19, y = height,
      yend = height
    ), linewidth = .3) +
    geom_text(data = labels, aes(middle, height, label = label), vjust = -.45, size = 2.8) +
    scale_fill_manual(values = colors, name = NULL) +
    scale_x_continuous(
      breaks = seq_along(densities), labels = scales::comma(densities),
      limits = c(.52, 3.48)
    ) +
    labs(x = "Cells per well", y = title) +
    theme(legend.position = "bottom")
  panels[[channel]] <- if (log_axis) {
    p + scale_y_log10(
      labels = scales::label_comma(),
      expand = expansion(mult = c(.06, .16))
    )
  } else {
    p + scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, .16)))
  }
}
legend <- get_legend(panels[[1]])
row <- plot_grid(
  plotlist = lapply(panels, function(p) p + theme(legend.position = "none")),
  nrow = 1, align = "h", axis = "tb"
)
panel <- plot_grid(row, legend, ncol = 1, rel_heights = c(1, .16))
ggsave(file.path(out, "Fig3_e.png"), panel,
  width = 177, height = 74, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

# 3f. Plot the calibration series and original fit statistics for each run.
linearity <- read.csv("data/inputs/submission/source_data/Figure_3/f/reporter_linearity_summary.csv")
fits <- read.csv("data/inputs/submission/source_data/Figure_3/f/reporter_linearity_statistics.csv")
linearity$cell_line <- sub("LASCPC-01-AR", "LASCPC-AR", linearity$cell_line)
fits$cell_line <- sub("LASCPC-01-AR", "LASCPC-AR", fits$cell_line)
fits$label <- sprintf("R² = %.3f", fits$r2_full)
fits$label_y <- ifelse(fits$buffer == "pH5.2", 1e8, 3e7)
p_f <- ggplot(linearity, aes(cells, mean_rlu, colour = buffer, group = buffer)) +
  geom_errorbar(aes(ymin = pmax(mean_rlu - sd_rlu, 1), ymax = mean_rlu + sd_rlu), width = 0, linewidth = .35) +
  geom_line(linewidth = .55) +
  geom_point(size = 1.8) +
  geom_text(
    data = fits, aes(x = 53, y = label_y, label = label), inherit.aes = FALSE,
    hjust = 0, family = "Arial", size = 10.5 / .pt
  ) +
  facet_grid(channel ~ cell_line, scales = "free_y") +
  scale_x_log10(breaks = c(53, 1250, 20000), labels = c("53", "1.25k", "20k")) +
  scale_y_log10(labels = scales::label_scientific()) +
  scale_colour_manual(
    values = c("pH5.2" = "#2166AC", "pH7.4" = "#B2182B"),
    labels = c("Run 1", "Run 2"), name = NULL
  ) +
  labs(x = "Cells seeded per well", y = "Luminescence (RLU)") +
  theme_cowplot(font_family = "Arial", font_size = 11) +
  theme(legend.position = "bottom")
ggsave(file.path(out, "Fig3_f.png"), p_f,
  width = 150, height = 94, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)
