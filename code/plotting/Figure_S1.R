# Figure S1. RNA-seq quality control, contrasts and pathway enrichment.
# Run from the project root.

library(ggplot2)
library(cowplot)
library(grid)
library(ggrepel)
library(ggtext)  # Format pathway labels in panels h–k.
library(tidyplots)
library(ComplexHeatmap)

set.seed(20261103)
theme_set(theme_cowplot(font_family = "Arial", font_size = 11, line_size = .35) +
  theme(
    axis.text = element_text(size = 10.5, colour = "black"), axis.title = element_text(size = 11),
    legend.text = element_text(size = 10.5), legend.title = element_text(size = 10.5),
    strip.text = element_text(size = 11), strip.background = element_blank(),
    plot.margin = margin(2, 2, 2, 2, "mm"), legend.key.size = unit(3, "mm")
  ))

out <- "results/figures/Figure_S1"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# S1a and S1b. Draw PCA scores for all 27 libraries and the LASCPC subset.
for (panel in c("a", "b")) {
  template <- readRDS(file.path("data/inputs/submission/objects/Figure_S1", paste0("FigS1_", panel, ".rds")))
  labels <- template$layers[[2]]$data
  filename <- if (panel == "a") "pca_all_27_points.csv" else "pca_lascpc_points.csv"
  scores <- read.csv(file.path("data/inputs/submission/source_data/Figure_S1", panel, filename))
  # The plotted color and shape keys encode the cell model and medium.
  original_order <- match(template$data$sample_id, scores$sample_id)
  stopifnot(!anyNA(original_order))
  template$data$PC1 <- scores$PC1[original_order]
  template$data$PC2 <- scores$PC2[original_order]
  template$layers <- list()
  plot <- template +
    geom_point(aes(colour = colour_key, shape = model), size = 1.8, alpha = .8) +
    ggrepel::geom_text_repel(
      data = labels, aes(label = display_label, hjust = hjust, colour = colour_key),
      nudge_x = labels$lx - labels$PC1, nudge_y = labels$ly - labels$PC2, family = "Arial", size = 11 / .pt,
      seed = 20261102, max.iter = 0, max.time = 0, max.overlaps = Inf, force = 0, force_pull = 0,
      box.padding = .2, point.padding = .15, min.segment.length = 0, segment.size = .25
    )
  width <- if (panel == "a") 109.71 else 99.84
  ggsave(file.path(out, paste0("FigS1_", panel, ".png")), plot,
    width = width, height = 71.97,
    units = "mm", dpi = 600, device = ragg::agg_png, bg = "white"
  )
}

# S1c. Intersections of differential gene sets across the five contrasts.
p_c <- readRDS("data/inputs/submission/objects/Figure_S1/FigS1_c.rds")
ragg::agg_png(file.path(out, "FigS1_c.png"),
  width = 179.92, height = 77.96, units = "mm", res = 600,
  background = "white"
)
draw(p_c, heatmap_legend_side = "right", padding = unit(rep(2, 4), "mm"))
dev.off()

# Plot the differential-expression results for each contrast.
# Filled circles show genes below the display cap. Triangles mark values above it.
for (panel in c("d", "e", "f")) {
  source_dir <- file.path("data/inputs/submission/source_data/Figure_S1", panel)
  genes <- read.csv(file.path(source_dir, "plot_data.csv"))
  template <- readRDS(file.path("data/inputs/submission/objects/Figure_S1", paste0("FigS1_", panel, ".rds")))
  labels <- template$layers[[5]]$data
  label_limits <- template$layers[[5]]$geom_params
  # Keep the source labels, color scale and directional arrows in the original positions.
  arrows_and_labels <- template$layers[6:9]
  plot <- template
  plot$data <- genes
  plot$layers <- list()
  plot <- plot +
    geom_hline(yintercept = -log10(.05), linetype = "dashed", colour = "#999999", linewidth = .35) +
    geom_point(
      data = subset(genes, testable & !above_cap), aes(colour = direction), size = 1,
      alpha = .48, stroke = 0
    ) +
    geom_point(
      data = subset(genes, testable & above_cap), aes(colour = direction), shape = 17,
      size = 1.45, alpha = .6, stroke = 0
    ) +
    geom_point(data = labels, aes(colour = direction), shape = 1, size = 1.9, stroke = .38) +
    ggrepel::geom_text_repel(
      data = labels, aes(label = label), nudge_x = labels$nudge_x, nudge_y = labels$nudge_y,
      family = "Arial", fontface = "italic", size = 14 / .pt, colour = "black", seed = 20261102, box.padding = .32,
      point.padding = .13, min.segment.length = 0, segment.color = "#333333", segment.size = .25, max.overlaps = Inf,
      max.iter = 30000, max.time = Inf, force = 2, force_pull = .2, xlim = label_limits$xlim, ylim = label_limits$ylim
    ) +
    arrows_and_labels
  ggsave(file.path(out, paste0("FigS1_", panel, ".png")), plot,
    width = 124.88, height = 114.65, units = "mm",
    dpi = 600, device = ragg::agg_png, bg = "white"
  )
}

# S1g. Interactions for the Nelson androgen-response gene set.
p <- readRDS("data/inputs/03_results/ar_selectivity_20261108/v2/objects/supp_nelson_signature.rds")
ggsave(file.path(out, "FigS1_g.png"), p,
  width = 125, height = 82, units = "mm", dpi = 600,
  device = ragg::agg_png, bg = "white"
)

# Panel h: LASCPC-AR · R1881 vs LASCPC-AR · CSS · function-collapsed
p_g <- readRDS("data/inputs/submission/objects/Figure_S1/FigS1_g.rds")
ggsave(file.path(out, "FigS1_h.png"), p_g,
  width = 151.34, height = 126.65, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

# Panel i: LASCPC-AR · R1881 vs LASCPC-01 · R1881 · function-collapsed
p_h <- readRDS("data/inputs/submission/objects/Figure_S1/FigS1_h.rds")
ggsave(file.path(out, "FigS1_i.png"), p_h,
  width = 156.28, height = 126.65, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

# Panel j: LASCPC-01 · R1881 vs LASCPC-01 · CSS · function-collapsed
p_i <- readRDS("data/inputs/submission/objects/Figure_S1/FigS1_i.rds")
ggsave(file.path(out, "FigS1_j.png"), p_i,
  width = 151.34, height = 130.53, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

# Panel k: LASCPC-AR · CSS vs LASCPC-01 · CSS · function-collapsed
p_j <- readRDS("data/inputs/submission/objects/Figure_S1/FigS1_j.rds")
ggsave(file.path(out, "FigS1_k.png"), p_j,
  width = 156.28, height = 126.65, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)
