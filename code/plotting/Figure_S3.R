# Figure S3. HDAC expression in cell models and the Labrecque cohort.
# Run from the project root.

library(ggplot2)
library(cowplot)
library(grid)
library(ComplexHeatmap)
library(circlize)

set.seed(20261103)
theme_set(theme_cowplot(font_family = "Arial", font_size = 11, line_size = .35) +
  theme(
    axis.text = element_text(size = 10.5, colour = "black"), axis.title = element_text(size = 11),
    legend.text = element_text(size = 10.5), legend.title = element_text(size = 10.5),
    strip.text = element_text(size = 11), strip.background = element_blank(),
    plot.margin = margin(2, 2, 2, 2, "mm"), legend.key.size = unit(3, "mm")
  ))

out <- "results/figures/Figure_S3"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# S3a. Cluster all 14 profiles using the row-standardized expression of 11 HDAC genes.
expr <- readRDS("data/inputs/01_processed/current/combat_corrected_expr.rds")
profiles <- readRDS("data/inputs/submission/objects/Figure_1/Fig1_b.rds")$data
classes <- list(I = c(1, 2, 3, 8), IIa = c(4, 5, 7, 9), IIb = c(6, 10), IV = 11)
genes <- paste0("HDAC", unlist(classes, use.names = FALSE))
stopifnot(setequal(genes, grep("^HDAC[0-9]+$", rownames(expr), value = TRUE)))
z <- t(scale(t(expr[genes, , drop = FALSE])))
labels <- profiles$display[match(colnames(z), profiles$sample)]
stopifnot(length(labels) == 14, !anyNA(labels), !anyDuplicated(labels), all(is.finite(z)))
colnames(z) <- labels
class_id <- factor(rep(names(classes), lengths(classes)), levels = names(classes))
tree <- hclust(dist(t(z)), method = "complete")
h <- Heatmap(z,
  name = "Expression\n(row z-score)", col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
  column_title = NULL,
  cluster_columns = tree, column_dend_reorder = FALSE, column_dend_height = unit(19, "mm"),
  column_dend_side = "top", column_names_side = "bottom", column_names_rot = 45,
  column_names_gp = gpar(fontsize = 9),
  cluster_rows = FALSE, row_split = class_id, cluster_row_slices = FALSE, row_title = NULL, row_gap = unit(.7, "mm"),
  left_annotation = rowAnnotation(
    `HDAC class` = class_id,
    col = list(`HDAC class` = c(I = "#476F8D", IIa = "#C48C42", IIb = "#489181", IV = "#A7789E")),
    show_annotation_name = FALSE, simple_anno_size = unit(2.5, "mm")
  ),
  row_names_side = "left", row_names_gp = gpar(fontsize = 10, fontface = "italic"),
  heatmap_legend_param = list(at = -2:2, title_gp = gpar(fontsize = 10), labels_gp = gpar(fontsize = 9))
)
ragg::agg_png(file.path(out, "FigS3_a.png"), width = 108, height = 112, units = "mm", res = 600, background = "white")
drawn <- draw(h, show_heatmap_legend = FALSE, show_annotation_legend = FALSE, padding = unit(rep(2.5, 4), "mm"))
stopifnot(identical(as.integer(column_order(drawn)), tree$order))
dev.off()

# S3c. Order the Labrecque specimens within each phenotype.
template <- readRDS("data/inputs/submission/objects/Figure_2/Fig2_d_clinical.rds")
key <- unique(template$data[c("group", "plot_color", "x")])
key <- key[order(key$x), ]
groups <- key$group
phenotype_colors <- setNames(key$plot_color, groups)
classes <- list(I = c(1, 2, 3, 8), IIa = c(4, 5, 7, 9), IIb = c(6, 10), IV = 11)
genes <- paste0("HDAC", unlist(classes, use.names = FALSE))
class_id <- setNames(rep(names(classes), lengths(classes)), genes)
cols <- c(I = "#476F8D", IIa = "#C48C42", IIb = "#489181", IV = "#A7789E")
folder <- "data/figure_tables/Supplementary_Figure_S3"
d <- read.delim(file.path(folder, "S3c_d_Labrecque_metadata.tsv"))
d$group <- factor(d$group, groups)
d <- d[order(d$group, -d$mean_HDAC_z, d$sample_id), ]
obs <- read.delim(file.path(folder, "S3c_98_Labrecque_specimens.tsv"))
z <- as.matrix(xtabs(row_z ~ gene + sample_id, obs))[genes, d$sample_id]
stopifnot(ncol(z) == 98, nrow(z) == 11, max(abs(colMeans(z) - d$mean_HDAC_z)) < 1e-8)
top <- HeatmapAnnotation(
  Label = anno_block(
    labels = groups, labels_rot = 45, labels_gp = gpar(fontsize = 9),
    gp = gpar(fill = "white", col = NA), height = unit(12, "mm")
  ), Phenotype = d$group,
  col = list(Phenotype = phenotype_colors),
  show_annotation_name = FALSE, show_legend = FALSE, simple_anno_size = unit(2.6, "mm")
)
rows <- genes
g <- factor(class_id[rows], levels = names(classes))
h <- Heatmap(z[rows, , drop = FALSE],
  name = "Expression\n(row z-score)",
  col = colorRamp2(c(-2, 0, 2), c("#2166AC", "white", "#B2182B")),
  cluster_rows = FALSE, cluster_columns = FALSE, cluster_column_slices = FALSE,
  row_split = g, cluster_row_slices = FALSE, row_title = NULL, row_gap = unit(.7, "mm"),
  left_annotation = rowAnnotation(
    `HDAC class` = g, col = list(`HDAC class` = cols[unique(as.character(g))]),
    show_annotation_name = FALSE, simple_anno_size = unit(2.5, "mm")
  ),
  column_split = d$group, column_gap = unit(1, "mm"), column_title = NULL,
  row_names_side = "left", row_names_gp = gpar(fontsize = 10, fontface = "italic"),
  top_annotation = top, show_column_names = FALSE, column_labels = colnames(z),
  column_names_gp = gpar(fontsize = 9), column_names_side = "top", column_names_rot = 90,
  heatmap_legend_param = list(at = -2:2, title_gp = gpar(fontsize = 10), labels_gp = gpar(fontsize = 9))
)
ragg::agg_png(file.path(out, "FigS3_c.png"),
  width = 174, height = 49 + 2.7 * length(rows), units = "mm",
  res = 600, background = "white"
)
draw(h, padding = unit(rep(2.5, 4), "mm"))
dev.off()

# S3b and S3d. Show class scores and Holm-adjusted comparisons against the reference group.
for (panel in c("b", "d")) {
  clinical_contrast <- panel == "d"
  if (clinical_contrast) {
    data <- read.delim(file.path(folder, "S3d_Labrecque_class_scores.tsv"))
    data$score <- data$class_z
    stats <- read.delim(file.path(folder, "S3d_Labrecque_contrasts.tsv"))
    group_names <- groups
    title <- "Labrecque 2019 (n = 98)"
  } else {
    data <- read.delim(file.path(folder, "S3b_model_scores.tsv"))
    data$score <- data$row_z
    stats <- read.delim(file.path(folder, "S3b_model_contrasts.tsv"))
    stats$group <- gsub("[()]", "", sub(" - LNCaP$", "", stats$contrast))
    group_names <- unique(read.delim(file.path(folder, "S3b_baseline_gene_expression.tsv"))$group)
    title <- "Baseline cell lines (n = 15)"
  }
  name <- paste0("FigS3_", panel)
  data$class <- factor(data$class, names(classes), paste("Class", names(classes)))
  data$x <- match(data$group, group_names)
  data$plot_color <- key$plot_color[data$x]
  a <- subset(stats, p_holm < .05)
  a$class <- factor(a$class, names(classes), levels(data$class))
  a$x1 <- 1
  a$x2 <- match(a$group, group_names)
  a <- a[order(a$class, a$x2), ]
  span <- diff(range(data$score))
  a$lane <- span * .115
  a$y <- vapply(seq_len(nrow(a)), function(i) {
    max(data$score[data$class == a$class[i]]) + span * .055 +
      sum(a$class[seq_len(i - 1)] == a$class[i]) * a$lane[i]
  }, numeric(1))
  a$label <- ifelse(a$p_holm < .0001, "<0.0001", formatC(a$p_holm, digits = 2, format = "g"))
  p <- template
  p$data <- data
  p$layers[[2]]$data <- aggregate(list(mean = data$score), data[c("class", "group", "x", "plot_color")], mean)
  for (i in 3:6) p$layers[[i]]$data <- a
  if (clinical_contrast) {
    dots <- geom_point(aes(colour = plot_color),
      size = 1.15, alpha = .90,
      position = position_jitter(width = .17, height = 0, seed = 20261102)
    )
    means <- p$layers[[2]]$data
    bar <- aes(x = x - .26, xend = x + .26, y = mean, yend = mean)
    halo <- geom_segment(data = means, mapping = bar, inherit.aes = FALSE, colour = "white", linewidth = 1.15)
    line <- geom_segment(data = means, mapping = bar, inherit.aes = FALSE, colour = "#202020", linewidth = .62)
    p$layers <- c(list(dots, halo, line), p$layers[3:6])
  }
  p$scales$scales <- Filter(function(s) !any(c("x", "y") %in% s$aesthetics), p$scales$scales)
  p <- p + facet_wrap(~class, nrow = 1) + scale_x_continuous(
    breaks = 1:5, labels = group_names,
    limits = c(.5, 5.5)
  ) +
    scale_y_continuous(breaks = scales::breaks_pretty(5)) +
    coord_cartesian(ylim = c(min(data$score) - .06 * span, max(c(data$score, a$y)) + .11 * span)) +
    labs(x = NULL, y = "Mean HDAC class z-score", title = title) +
    theme(
      plot.title = element_text(hjust = .5, face = "bold", size = 11), strip.background = element_blank(),
      strip.text = element_text(size = 10, face = "bold"), axis.text.x = element_text(size = 8, angle = 45, hjust = 1),
      panel.spacing = unit(4, "mm")
    )
  ggsave(file.path(out, paste0(name, ".png")), p,
    width = 228, height = 91, units = "mm", dpi = 600,
    device = ragg::agg_png, bg = "white"
  )
}
