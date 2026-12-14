# Figure S4. Bliss scores across drug and enzalutamide doses.
# Run from the project root.

library(ggplot2)
library(cowplot)
library(grid)
library(ComplexHeatmap)
library(circlize)

out <- "results/figures/Figure_S4"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Build one dose matrix for each compound. The left and right blocks show the two media.
files <- c(
  a = "data/inputs/submission/source_data/Figure_S4/a/Bliss_dose_KB_R7943.csv",
  b = "data/inputs/submission/source_data/Figure_S4/b/Bliss_dose_Niclosamide.csv",
  c = "data/inputs/submission/source_data/Figure_S4/c/Bliss_dose_Itanapraced.csv",
  d = "data/inputs/submission/source_data/Figure_S4/d/Bliss_dose_Dorsomorphin.csv",
  e = "data/inputs/submission/source_data/Figure_S4/e/Bliss_dose_Palbociclib.csv",
  f = "data/inputs/submission/source_data/Figure_S4/f/Bliss_dose_Kenpaullone.csv",
  g = "data/inputs/submission/source_data/Figure_S4/g/Bliss_dose_Luteolin.csv",
  h = "data/inputs/submission/source_data/Figure_S4/h/Bliss_dose_Mebendazole.csv",
  i = "data/inputs/submission/source_data/Figure_S4/i/Bliss_dose_TPCA_1.csv"
)
for (letter in names(files)) {
  csv <- files[[letter]]
  d <- read.csv(csv)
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
