# Figure 4. Selective compounds and concentration responses.
# Run from the project root.

library(ggplot2)
library(cowplot)
library(grid)
library(dplyr)
library(ComplexHeatmap)

set.seed(20261103)
theme_set(theme_cowplot(font_family = "Arial", font_size = 11, line_size = .35) +
  theme(
    axis.text = element_text(size = 10.5, colour = "black"), axis.title = element_text(size = 11),
    legend.text = element_text(size = 10.5), legend.title = element_text(size = 10.5),
    strip.text = element_text(size = 11), strip.background = element_blank(),
    plot.margin = margin(2, 2, 2, 2, "mm"), legend.key.size = unit(3, "mm")
  ))

out <- "results/figures/Figure_4"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Dose curves use the saved fit coordinates and the acquisition-specific summaries.
model_colors <- c(
  "LNCaP" = "#1F78B4", "LNCaP/AR" = "#A6CEE3", "LASCPC-01" = "#FF7F00",
  "LASCPC-01-AR" = "#FDBF6F", "LNCaP/AR-sgTP53/RB1" = "#6A3D9A", "NCI-H660" = "#33A02C",
  "22Rv1" = "#E31A1C", "DU145" = "#B2DF8A", "PC3" = "#CAB2D6"
)
model_shapes <- setNames(c(16, 17, 15, 18, 8, 0, 1, 2, 5), names(model_colors))
# Panel a: 37 selective parents from 870 compound–dose comparisons.
data_a <- read.csv("results/reporter_screen/selectivity_870.csv") |>
  mutate(
    viability_difference = mean_LNCaP - mean_LASCPC, evidence = -log10(q),
    status = factor(ifelse(hit, "Hit", "Non-hit"), c("Non-hit", "Hit"))
  )
stopifnot(nrow(data_a) == 870, length(unique(data_a$parent_compound[data_a$hit])) == 37)
label_order <- c("Serdemetan", "WZ-3146", "Amsacrine", "Econazole (nitrate)", "Alantolactone", "Scriptaid")
label_parents <- c("serdemetan", "wz 3146", "amsacrine", "econazole", "alantolactone", "scriptaid")
labels <- data_a |>
  filter(hit, parent_compound %in% label_parents) |>
  group_by(parent_compound) |>
  arrange(difference, q, .by_group = TRUE) |>
  slice_head(n = 1) |>
  ungroup()
labels$representative_compound_name <- label_order[match(labels$parent_compound, label_parents)]
labels$label_y <- seq(3.6, 1.85, length.out = 6)[match(labels$representative_compound_name, label_order)]
p_a <- ggplot(data_a, aes(viability_difference, evidence)) +
  geom_point(aes(color = if_else(hit, mean_LASCPC, NA_real_), size = status, shape = status), alpha = .5) +
  scale_color_gradientn(
    colors = c("blue", "purple", "red"), na.value = "grey50",
    name = "LASCPC-01\nrelative\nviability", breaks = c(.1, .2, .3, .4)
  ) +
  scale_size_manual(values = c("Non-hit" = 1.1, "Hit" = 2.1), guide = "none") +
  scale_shape_manual(values = c("Non-hit" = 16, "Hit" = 16), name = NULL) +
  geom_vline(xintercept = .3, linetype = 2, alpha = .3, linewidth = .35) +
  geom_hline(yintercept = -log10(.05), linetype = 2, alpha = .3, linewidth = .35) +
  scale_x_continuous(breaks = c(-1, 0, 1)) +
  coord_cartesian(xlim = c(-1.5, 1.5)) +
  geom_segment(data = labels, aes(xend = -.05, yend = label_y), linewidth = .25, color = "grey30") +
  geom_text(
    data = labels, aes(x = -.08, y = label_y, label = representative_compound_name),
    hjust = 1, family = "Arial", size = 10.5 / ggplot2::.pt, color = "black"
  ) +
  labs(x = "Viability difference (LNCaP-LASCPC)", y = expression(-log[10] ~ "adjusted P-value")) +
  cowplot::theme_cowplot(font_family = "Arial", font_size = 11, line_size = .35) +
  theme(
    axis.text = element_text(size = 10.5, color = "black"), axis.title = element_text(size = 11),
    axis.title.y = element_text(size = 12),
    legend.title = element_text(size = 10.5), legend.text = element_text(size = 10.5),
    legend.position = "right", legend.direction = "vertical", legend.box = "vertical",
    plot.margin = margin(2, 2, 2, 2, "mm")
  ) +
  guides(
    color = guide_colorbar(
      order = 1, direction = "vertical", display = "rectangles", nbin = 256,
      barheight = unit(23, "mm"), barwidth = unit(3, "mm")
    ),
    shape = guide_legend(order = 2, override.aes = list(
      color = c("grey50", "purple"),
      size = c(1.3, 2.1), alpha = .6
    ))
  )
ggsave(file.path(out, "Fig4_a.png"), p_a,
  width = 122.77, height = 96.66, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

# Panel b: All 37 selective candidates
p_b <- readRDS("data/inputs/submission/objects/Figure_4/Fig4_b.rds")
for (j in seq_along(p_b@ht_list)) {
  block <- p_b@ht_list[[j]]
  stopifnot(identical(colnames(block@matrix), c("0.1", "1", "10")), identical(block@column_order, 1:3))
  block@matrix_legend_param$title <- "Viability\nLNCaP-LASCPC"
  block@column_names_param$show <- FALSE
  block@matrix_param$width <- unit(22.5, "mm")
  p_b@ht_list[[j]] <- block
}
ragg::agg_png(file.path(out, "Fig4_b.png"), 193, 104.07, units = "mm", res = 600, background = "white")
draw(p_b, auto_adjust = FALSE, ht_gap = unit(4, "mm"), heatmap_legend_side = "right", padding = unit(c(12, 2, 2, 2), "mm"))
for (j in 1:2) {
  decorate_heatmap_body(paste0("Selectivity", j), {
    dose_labels <- colnames(p_b@ht_list[[j]]@matrix)
    grid.text(dose_labels,
      x = (seq_along(dose_labels) - .5) / length(dose_labels), y = unit(-3, "mm"),
      gp = gpar(fontfamily = "Arial", fontsize = 10.5)
    )
    grid.text("Dose (µM)", x = .5, y = unit(-9, "mm"), gp = gpar(fontfamily = "Arial", fontsize = 11))
  })
}
dev.off()


# 4c. Plot odds ratios and their confidence intervals by drug class.
d <- read.csv("data/inputs/submission/source_data/Figure_4/c/Selective_candidate_category_statistics.csv")
d <- d[order(d$odds_ratio), ]
d$row <- seq_len(nrow(d))
d$p_label <- sprintf("italic(P) == '%.3f'", d$p_value)
p_c <- ggplot2::ggplot(d, ggplot2::aes(odds_ratio, row)) +
  ggplot2::geom_vline(xintercept = 1, colour = "grey55", linetype = "dashed", linewidth = .35) +
  ggplot2::geom_segment(ggplot2::aes(x = ci_low, xend = ci_high, yend = row), linewidth = .45) +
  ggplot2::geom_point(colour = "#AE690C", size = 2.2) +
  ggplot2::geom_text(ggplot2::aes(x = 135, label = p_label), parse = TRUE, hjust = 0, size = 8 / ggplot2::.pt) +
  ggplot2::scale_x_log10(breaks = c(.01, .1, 1, 10, 100), labels = c("0.01", "0.1", "1", "10", "100")) +
  ggplot2::scale_y_continuous(breaks = d$row, labels = d$label) +
  ggplot2::coord_cartesian(xlim = c(.006, 100), ylim = c(.5, nrow(d) + .5), expand = FALSE, clip = "off") +
  ggplot2::labs(x = "Odds ratio (95% CI)", y = NULL) +
  ggplot2::theme_classic(base_size = 9, base_family = "Arial") +
  ggplot2::theme(
    axis.line.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
    axis.text = ggplot2::element_text(size = 8, colour = "black"),
    plot.margin = ggplot2::margin(4, 46, 3, 3)
  )
ggsave(file.path(out, "Fig4_c.png"), p_c,
  width = 110, height = 52, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

# Panel d: Viability and reporter-hit overlap
p_d <- readRDS("data/inputs/submission/objects/Figure_4/Fig4_d.rds")
labels_d <- p_d$layers[[3]]$data$label
labels_d <- sub("NEPC-selective", "Selective hits", labels_d, fixed = TRUE)
p_d$layers[[3]]$data$label <- sub("Reporter-active", "ARE reporter hits", labels_d, fixed = TRUE)
ggsave(file.path(out, "Fig4_d.png"), p_d,
  width = 59.97, height = 51.86, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

# 4e and 4f. Plot the observed dose means above each table of fitted IC50 values.
for (letter in c("e", "f")) {
  directory <- file.path("data/inputs/submission/source_data/Figure_4", letter)
  points_file <- file.path(directory, "points.csv")
  curves_file <- file.path(directory, "curves.csv")
  statistics_file <- file.path(directory, "statistics.csv")
  points <- read.csv(points_file)
  curves <- read.csv(curves_file)
  fits <- read.csv(statistics_file)
  order <- c("LASCPC-01", "LNCaP", "LNCaP/AR", "LNCaP/AR-sgTP53/RB1", "NCI-H660", "22Rv1", "DU145", "PC3")
  points$cell_line <- factor(points$cell_line, order)
  curves$cell_line <- factor(curves$cell_line, order)
  points$experiment <- ifelse(points$cell_line %in% c("LASCPC-01", "LNCaP"),
    "LASCPC-01 / LNCaP", "LNCaP/AR derivatives"
  )
  curves$experiment <- ifelse(curves$cell_line %in% c("LASCPC-01", "LNCaP"),
    "LASCPC-01 / LNCaP", "LNCaP/AR derivatives"
  )
  p <- ggplot(points, aes(concentration_uM, mean, colour = cell_line, shape = cell_line)) +
    geom_hline(yintercept = 100, colour = "grey75", linetype = "dotted", linewidth = .25) +
    geom_line(
      data = filter(curves, fit_status != "No inhibitory profile"),
      aes(y = response, linetype = fit_status), linewidth = .55
    ) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = .035, linewidth = .35) +
    geom_point(size = 1.7, stroke = .55) +
    scale_colour_manual(values = model_colors, guide = "none") +
    scale_shape_manual(values = model_shapes, guide = "none") +
    scale_linetype_manual(values = c(
      "Estimated" = 1, "IC50 not identifiable" = 2,
      "IC50 outside tested range" = 2, "No inhibitory profile" = 2,
      "No clear improvement over constant" = 2
    ), guide = "none") +
    scale_x_log10(breaks = c(.01, .1, 1, 10), labels = c("0.01", "0.1", "1", "10")) +
    labs(x = "Drug concentration (µM)", y = "Normalized viability signal (%)") +
    theme_cowplot(font_family = "Arial", font_size = 11) +
    theme(axis.text = element_text(size = 10.5), strip.background = element_blank())
  p <- p + facet_grid(. ~ experiment)
  fits <- fits[order(match(fits$cell_line, order)), ]
  fits$row <- nrow(fits):1
  fits$estimate <- ifelse(fits$status == "Estimated",
    sprintf("%.3g (%.3g–%.3g)", fits$IC50_uM, fits$CI_low_uM, fits$CI_high_uM), "NR"
  )
  table <- ggplot(fits, aes(y = row)) +
    geom_point(aes(x = 0, colour = cell_line, shape = cell_line), size = 1.9) +
    geom_text(aes(x = .1, label = cell_line), hjust = 0, family = "Arial", size = 10.5 / .pt) +
    geom_text(aes(x = 1.7, label = estimate), hjust = 0, family = "Arial", size = 10.5 / .pt) +
    annotate("text",
      x = 1.7, y = nrow(fits) + 1, label = "Relative IC₅₀ (95% CI), µM", hjust = 0,
      family = "Arial", size = 10.5 / .pt
    ) +
    scale_colour_manual(values = model_colors, guide = "none") +
    scale_shape_manual(values = model_shapes, guide = "none") +
    xlim(-.08, 3.8) +
    ylim(.3, nrow(fits) + 1.6) +
    theme_void()
  combined <- plot_grid(p, table, ncol = 1, rel_heights = c(70, (nrow(fits) + 2) * 4.7))
  ggsave(file.path(out, paste0("Fig4_", letter, ".png")), combined,
    width = 146, height = 98.2,
    units = "mm", dpi = 600, device = ragg::agg_png, bg = "white"
  )
}
