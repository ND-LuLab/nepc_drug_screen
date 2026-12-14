# Figure 2. RNA-seq contrasts and expression programs.
# Run from the project root.

library(ggplot2)
library(cowplot)
library(grid)
library(ComplexHeatmap)
library(tidyr)
library(ggtext)
library(ggrepel)

set.seed(20261103)
theme_set(theme_cowplot(font_family = "Arial", font_size = 11, line_size = .35) +
  theme(
    axis.text = element_text(size = 10.5, colour = "black"), axis.title = element_text(size = 11),
    legend.text = element_text(size = 10.5), legend.title = element_text(size = 10.5),
    strip.text = element_text(size = 11), strip.background = element_blank(),
    plot.margin = margin(2, 2, 2, 2, "mm"), legend.key.size = unit(3, "mm")
  ))

out <- "results/figures/Figure_2"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Plot the differential-expression results for each contrast.
# Filled circles show genes below the display cap. Triangles mark values above it.
for (panel in c("a", "b")) {
  source_dir <- file.path("data/inputs/submission/source_data/Figure_2", panel)
  genes <- read.csv(file.path(source_dir, "plot_data.csv"))
  template <- readRDS(file.path("data/inputs/submission/objects/Figure_2", paste0("Fig2_", panel, ".rds")))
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
  ggsave(file.path(out, paste0("Fig2_", panel, ".png")), plot,
    width = 124.88, height = 114.65, units = "mm",
    dpi = 600, device = ragg::agg_png, bg = "white"
  )
}

# Panel c: GSVA · condition means
p_c <- readRDS("data/inputs/submission/objects/Figure_2/Fig2_c.rds")
ragg::agg_png(file.path(out, "Fig2_c.png"),
  width = 143.93, height = 173.92, units = "mm",
  res = 600, background = "white"
)
draw(p_c, heatmap_legend_side = "right", padding = unit(rep(2, 4), "mm"))
dev.off()

# 2d–f, clinical panels. Show each Labrecque specimen and its phenotype mean.
for (panel in c("d", "e", "f")) {
  program <- c(d = "AR", e = "NEURO_I", f = "NEURO_II")[[panel]]
  base <- file.path(
    "data/inputs/submission/objects/plot_inputs/Figure_2", paste0(panel, "_clinical"),
    paste0("F2e_", program)
  )
  data_file <- paste0(base, ".csv")
  summary_file <- paste0(base, "_summary.csv")
  annotations_file <- paste0(base, "_annotations.csv")
  d <- read.csv(data_file)
  s <- read.csv(summary_file)
  a <- read.csv(annotations_file)
  top <- c(AR = 1.3, NEURO_I = 1.15, NEURO_II = 1.05)[program]
  lane <- .1 * top / 1.3
  a$tip_y <- a$y - .15 * lane
  a$text_y <- a$y + .08 * lane
  ticks <- 1:5
  labels <- c("ARPC", "ARLPC", "AMPC", "DNPC", "SCNPC")
  p <- ggplot(d, aes(x, score))
  p <- p +
    geom_point(aes(colour = plot_color), position = position_jitter(
      width = .17, height = 0,
      seed = 20261102
    ), size = 1.35, alpha = .65) +
    geom_segment(
      data = s, aes(x = x - .25, xend = x + .25, y = mean, yend = mean, colour = plot_color),
      inherit.aes = FALSE, linewidth = .7
    )
  p <- p + scale_colour_identity() + scale_fill_identity() +
    scale_x_continuous(breaks = ticks, labels = labels, expand = expansion(add = .5)) +
    scale_y_continuous(breaks = seq(0, 1, .25), expand = expansion(mult = 0)) +
    coord_cartesian(ylim = c(0, top), clip = "off") +
    labs(x = NULL, y = paste(gsub("_", " ", program), "UCell score")) +
    theme_cowplot(font_family = "Arial", font_size = 11, line_size = .4) +
    theme(
      axis.text = element_text(size = 10.5, colour = "black"), axis.title = element_text(size = 11),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), plot.margin = margin(3, 3, 3, 3, "mm")
    ) +
    geom_segment(data = a, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = .35) +
    geom_segment(data = a, aes(x = x1, xend = x1, y = y, yend = tip_y), inherit.aes = FALSE, linewidth = .35) +
    geom_segment(data = a, aes(x = x2, xend = x2, y = y, yend = tip_y), inherit.aes = FALSE, linewidth = .35) +
    geom_text(
      data = a, aes(x = (x1 + x2) / 2, y = text_y, label = label), inherit.aes = FALSE,
      vjust = 0, family = "Arial", size = 10.5 / .pt
    )
  ggsave(file.path(out, paste0("Fig2_", panel, "_clinical.png")), p,
    width = 71.97, height = 86.78,
    units = "mm", dpi = 600, bg = "white", device = ragg::agg_png
  )
}

# 2d–f, model panels. Use the ANOVA and adjusted comparisons from analysis 07.
model_data <- "results/model_programs"
lines <- c("LASCPC-01", "LASCPC-AR")
media <- c("NTC", "CSS", "R1881")
fmt <- function(p, prefix = "") {
  ifelse(p < 0.0001, "< 0.0001", paste0(prefix, trimws(formatC(p, format = "g", digits = 3))))
}
for (panel in c("d", "e", "f")) {
  program <- c(d = "AR", e = "NEURO_I", f = "NEURO_II")[[panel]]
  d <- read.csv(file.path(model_data, paste0("Fig2_", panel, "_models_scores.csv")))
  d$line <- factor(d$line, lines)
  d$medium <- factor(d$medium, media)
  all_tests <- read.csv(file.path(model_data, "ANOVA.csv"))
  panel_tests <- all_tests[all_tests$panel == panel, ]
  contrast_data <- read.csv(file.path(model_data, "Comparisons.csv"))
  contrast_data <- contrast_data[contrast_data$panel == panel, ]
  w <- subset(contrast_data, family != "Between lines")
  b <- subset(contrast_data, family == "Between lines")
  within <- data.frame(contrast = w$contrast, line = w$family)
  between <- data.frame(medium = sub(".* at ", "", b$contrast))
  d$x <- 2 * (as.integer(d$medium) - 1) + as.integer(d$line)
  s <- aggregate(score ~ line + x, d, function(x) c(mean = mean(x), sd = sd(x)))
  s$mean <- s$score[, "mean"]
  s$sd <- s$score[, "sd"]
  peak <- max(c(d$score, s$mean + s$sd))
  gap <- peak * .20
  pairs <- do.call(rbind, strsplit(as.character(within$contrast), " - ", fixed = TRUE))

  ann <- data.frame(
    x1 = match(pairs[, 1], media), x2 = match(pairs[, 2], media),
    p = w$p_holm, line = as.character(within$line)
  )
  ann <- subset(ann, p < .05 & x2 == 3)
  line_index <- match(ann$line, lines)
  ann$x1 <- 2 * (ann$x1 - 1) + line_index
  ann$x2 <- 2 * (ann$x2 - 1) + line_index
  pos <- match(between$medium, media)
  cross <- subset(data.frame(x1 = 2 * pos - 1, x2 = 2 * pos, p = b$p_holm, line = "between"), p < .05)
  cross$y <- vapply(cross$x1, function(x) {
    idx <- s$x %in% c(x, x + 1)
    max(s$mean[idx] + s$sd[idx], d$score[d$x %in% c(x, x + 1)]) + .45 * gap
  }, numeric(1))
  ann <- ann[order(ann$x2 - ann$x1), ]
  ann$y <- max(c(peak, cross$y)) + gap * seq_len(nrow(ann))
  ann <- rbind(ann, cross)
  ymax <- max(ann$y) + gap * (1 + sum(panel_tests$p < .05) * .67)
  ann$label <- fmt(ann$p)
  omnibus <- subset(panel_tests, p < .05)
  terms <- c(line = "Cell Line", medium = "Treatment", "line:medium" = "Interaction")
  heading <- paste(paste(terms[omnibus$term], "<i>P</i>", sub("<", "&lt;", fmt(
    omnibus$p,
    "= "
  ), fixed = TRUE)), collapse = "<br>")
  p <- ggplot(d, aes(x, score)) +
    geom_col(data = s, aes(y = mean, fill = line), width = .65, alpha = .78) +
    geom_errorbar(data = s, aes(y = mean, ymin = mean - sd, ymax = mean + sd), width = .16, linewidth = .35) +
    geom_point(aes(fill = line),
      show.legend = FALSE, shape = 21, size = 1.5, stroke = .3,
      position = position_jitter(width = .09, height = 0, seed = 20261102)
    ) +
    geom_segment(data = ann, aes(x = x1, xend = x2, y = y, yend = y), inherit.aes = FALSE, linewidth = .3) +
    geom_segment(data = ann, aes(x = x1, xend = x1, y = y, yend = y - .15 * gap), inherit.aes = FALSE, linewidth = .3) +
    geom_segment(data = ann, aes(x = x2, xend = x2, y = y, yend = y - .15 * gap), inherit.aes = FALSE, linewidth = .3) +
    geom_text(
      data = ann, aes(x = (x1 + x2) / 2, y = y, label = label), vjust = -.15, size = 3.5,
      inherit.aes = FALSE, family = "Arial"
    ) +
    ggtext::geom_richtext(
      fill = NA, label.colour = NA, label.padding = grid::unit(rep(0, 4), "pt"),
      data = data.frame(line = factor(lines[1], levels = lines), label = heading),
      aes(x = 6.52, y = ymax * .995, label = label), inherit.aes = FALSE, hjust = 1, vjust = 1,
      family = "Arial", size = 3.4, lineheight = 1
    ) +
    scale_x_continuous(breaks = c(1.5, 3.5, 5.5), labels = media, limits = c(.45, 6.55)) +
    scale_y_continuous(expand = expansion(mult = 0)) +
    coord_cartesian(ylim = c(0, ymax), clip = "off") +
    scale_fill_manual(values = setNames(c("#FF7F00", "#FDBF6F"), lines)) +
    labs(x = NULL, y = paste(gsub("_", " ", program), "UCell score")) +
    theme_cowplot(font_family = "Arial", font_size = 10, line_size = .4) +
    theme(
      legend.position = "inside", legend.position.inside = c(.025, .995),
      legend.justification.inside = c(0, 1), legend.direction = "vertical",
      legend.title = element_blank(), legend.key.height = unit(3, "mm"), legend.key.width = unit(4, "mm"),
      legend.box.spacing = unit(1, "mm"), legend.margin = margin(0, 0, 0, 0),
      legend.text = element_text(size = 10.5), strip.background = element_blank(),
      strip.text = element_text(size = 10),
      axis.text = element_text(size = 10.5, colour = "black"),
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1), plot.margin = margin(2, 2, 1, 1, "mm")
    )
  ggsave(file.path(out, paste0("Fig2_", panel, "_models.png")), p,
    width = 88, height = 77.96,
    units = "mm", dpi = 600, device = ragg::agg_png, bg = "white"
  )
}
# Panel g: AR, NEURO I and NEURO II genes · all LASCPC media
p_g <- readRDS("data/inputs/submission/objects/Figure_2/Fig2_g.rds")
ragg::agg_png(file.path(out, "Fig2_g.png"),
  width = 144.99, height = 82.9, units = "mm", res = 600,
  background = "white"
)
draw(p_g, heatmap_legend_side = "right", padding = unit(rep(2, 4), "mm"))
dev.off()
