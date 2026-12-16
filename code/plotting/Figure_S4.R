# Figure S4. Bliss scores across drug and enzalutamide doses.
# Run from the project root.

library(ggplot2)
library(cowplot)
library(grid)
library(ComplexHeatmap)
library(circlize)

out <- "results/figures/Figure_S4"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# The left and right blocks show CSS and CSS plus R1881, respectively.
scores <- read.csv("results/combination_response/Bliss_dose_means.csv")
partners <- c(a = "KB-R7943", b = "Scutellarin", c = "Itanapraced",
              d = "Dorsomorphin", e = "Palbociclib", f = "Kenpaullone",
              g = "Luteolin", h = "Mebendazole", i = "TPCA-1")
for (letter in names(partners)) {
  d <- scores[scores$display_name == partners[[letter]], ]
  d$row <- match(d$drug_uM, sort(unique(d$drug_uM), decreasing = TRUE))
  d$column <- match(d$enza_uM, sort(unique(d$enza_uM))) + 4 * (d$condition == "CSS_R1881")
  stopifnot(nrow(d) == 40, all(d$n_runs == 2), !anyDuplicated(d[c("row", "column")]))
  values <- matrix(NA_real_, 5, 8)
  values[cbind(d$row, d$column)] <- d$bliss_score_pp
  doses <- sort(unique(d$drug_uM), decreasing = TRUE)
  enza <- sort(unique(d$enza_uM))
  rownames(values) <- vapply(doses, function(x) {
    format(signif(x, 3),
      trim = TRUE,
      scientific = FALSE
    )
  }, character(1))
  labels <- vapply(enza, function(x) format(signif(x, 3), trim = TRUE, scientific = FALSE), character(1))
  heat <- Heatmap(values,
    name = "Bliss", col = colorRamp2(c(-40, 0, 40), c("#2166AC", "white", "#B2182B")),
    cluster_rows = FALSE, cluster_columns = FALSE, cluster_column_slices = FALSE,
    column_split = factor(rep(c("CSS", "CSS + R1881"), each = 4), c("CSS", "CSS + R1881")),
    column_gap = unit(4, "mm"), column_labels = rep(labels, 2), column_names_rot = 45,
    column_title_gp = gpar(fontfamily = "Arial", fontsize = 11, fontface = "plain"),
    row_title = paste0(d$display_name[1], " (µM)"), row_title_side = "left",
    row_title_gp = gpar(fontfamily = "Arial", fontsize = 11, fontface = "plain"),
    row_names_side = "left", row_names_gp = gpar(fontfamily = "Arial", fontsize = 10.5),
    column_names_gp = gpar(fontfamily = "Arial", fontsize = 10.5),
    rect_gp = gpar(col = "white", lwd = .6), width = unit(84, "mm"), height = unit(40, "mm"),
    cell_fun = function(j, i, x, y, width, height, fill) {
      value <- if (abs(values[i, j]) < .05) 0 else values[i, j]
      grid.text(sprintf("%.1f", value), x, y, gp = gpar(
        fontfamily = "Arial", fontsize = 10.5,
        col = if (abs(value) > 27.2) "white" else "black"
      ))
    },
    heatmap_legend_param = list(
      title = "Bliss\nscore (pp)", at = c(-40, -20, 0, 20, 40),
      title_gp = gpar(fontfamily = "Arial", fontsize = 10.5, fontface = "plain"),
      labels_gp = gpar(fontfamily = "Arial", fontsize = 10.5), legend_height = unit(32, "mm")
    )
  )
  attr(heat, "x_axis_title") <- "Enzalutamide (µM)"
  ragg::agg_png(file.path(out, paste0("FigS4_", letter, ".png")), 126, 64,
    units = "mm", res = 600,
    background = "white"
  )
  draw(heat, heatmap_legend_side = "right", padding = unit(c(7, 2, 2, 2), "mm"))
  grid.text("Enzalutamide (µM)", x = .48, y = unit(3.5, "mm"), gp = gpar(fontfamily = "Arial", fontsize = 11))
  dev.off()
}
