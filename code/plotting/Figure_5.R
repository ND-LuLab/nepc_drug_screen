# Figure 5. Reporter hits, qPCR validation and combination response.
# Run from the project root.

library(ggplot2)
library(cowplot)
library(grid)
library(ComplexHeatmap)
library(circlize)
library(ggrepel)
library(dplyr)
library(ggtext)

set.seed(20261103)
theme_set(theme_cowplot(font_family = "Arial", font_size = 11, line_size = .35) +
  theme(
    axis.text = element_text(size = 10.5, colour = "black"), axis.title = element_text(size = 11),
    legend.text = element_text(size = 10.5), legend.title = element_text(size = 10.5),
    strip.text = element_text(size = 11), strip.background = element_blank(),
    plot.margin = margin(2, 2, 2, 2, "mm"), legend.key.size = unit(3, "mm")
  ))

out <- "results/figures/Figure_5"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Panel a: AR activity volcano · top-five qualifying candidates
p_a <- readRDS("data/inputs/03_results/figure5a_viability_20261210/v1/Fig5_a.rds")
p_a <- p_a + labs(x = expression(log[2] ~ "fold change (Fluc/Rluc)"))
ggsave(file.path(out, "Fig5_a.png"), p_a,
  width = 122.77, height = 96.66, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

# Panel b: AR activation · LASCPC-01 and LNCaP · square tiles
p_b <- readRDS("data/inputs/submission/objects/Figure_5/Fig5_b.rds")
p_b@matrix_legend_param$title <- expression(atop("Fluc/Rluc", log[2] * " fold"))
ragg::agg_png(file.path(out, "Fig5_b.png"), 107.24, 119.24, units = "mm", res = 600, background = "white")
draw(p_b, heatmap_legend_side = "right", padding = unit(c(12, 2, 2, 2), "mm"))
decorate_heatmap_body("AR", column_slice = 1, {
  grid.text("Concentration (µM)",
    x = unit(17, "mm"), y = unit(-9, "mm"),
    gp = gpar(fontfamily = "Arial", fontsize = 11)
  )
})
dev.off()

# 5c. Enrichment among reporter-positive formulations.
p_c <- readRDS("data/inputs/03_results/enrichment_forests_20261211/v1/Fig5_c.rds")
ggsave(file.path(out, "Fig5_c.png"), p_c,
  width = 82, height = 116, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

# 5d. Use the plotted wells, geometric means and plate-specific Tukey results.
for (g in c("AR", "KLK3", "ASCL1", "NCAM1")) {
  prefix <- file.path("data/inputs/03_results/figure5_qpcr_top_inducers_20261109/v2/source_data", paste0("Fig5_e_", g))
  b <- read.csv(paste0(prefix, "_summary.csv"))
  w <- read.csv(paste0(prefix, "_wells.csv"))
  t <- read.csv(paste0(prefix, "_statistics.csv"))
  height <- max(b$highest, b$upper)
  p <- readRDS(paste0("data/inputs/submission/objects/Figure_5/Fig5_e_", g, ".rds"))
  p$data <- b
  p$layers[[4]]$data <- w
  p$layers[[5]]$data <- t
  p$layers[[6]]$data <- t
  p$layers[[6]]$aes_params$size <- 10.5 / ggplot2::.pt
  p$scales$scales <- Filter(function(s) !any(c("x", "y") %in% s$aesthetics), p$scales$scales)
  p <- p + scale_x_continuous(
    breaks = b$x, labels = b$display_label,
    limits = c(.45, max(b$x) + .55), expand = expansion(mult = 0)
  ) +
    scale_y_continuous(
      limits = c(0, max(t$y) + height * .14), expand = expansion(mult = 0),
      breaks = scales::breaks_pretty(n = 4)
    ) +
    labs(y = paste0("<i>", g, "</i> relative RNA")) +
    theme(
      axis.text = element_text(size = 11, colour = "black"),
      axis.text.x = element_text(size = 11, angle = 55, hjust = 1, vjust = 1),
      axis.text.y = element_text(size = 11),
      axis.title.y = ggtext::element_markdown(size = 11, family = "Arial"),
      plot.margin = margin(2, 2, 2, 2, "mm")
    )
  ggsave(file.path(out, paste0("Fig5_d_", g, ".png")), p,
    width = 85, height = 85, units = "mm", dpi = 600,
    bg = "white", device = ragg::agg_png
  )
}

# 5e. Each line spans the two biological replicate means.
runs <- read.csv("results/combination_response/run_scores.csv")
summary_data <- runs |>
  tidyr::pivot_longer(c(HSA, Bliss), names_to = "measure", values_to = "score") |>
  group_by(display_name, condition, measure) |>
  summarise(avg = mean(score), low = min(score), high = max(score), .groups = "drop")
partners <- summary_data |>
  filter(condition == "CSS_R1881", measure == "HSA") |>
  arrange(avg) |>
  pull(display_name)
summary_data <- summary_data |>
  mutate(y = match(display_name, partners) + ifelse(condition == "CSS", .14, -.14),
         measure = factor(measure, c("HSA", "Bliss"), c("Added inhibition (pp)", "Bliss score (pp)")))
p_e <- ggplot(summary_data, aes(avg, y, colour = condition)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey55", linewidth = .35) +
  geom_segment(aes(x = low, xend = high, yend = y), linewidth = .5) +
  geom_point(size = 2) +
  facet_wrap(~measure, scales = "free_x", nrow = 1) +
  scale_y_continuous(breaks = seq_along(partners), labels = partners, expand = expansion(add = .5)) +
  scale_colour_manual(values = c(CSS = "#8AC5ED", CSS_R1881 = "#0072BD"),
                      labels = c("CSS", "CSS + R1881")) +
  labs(x = NULL, y = NULL, colour = NULL) +
  theme(legend.position = "bottom", panel.spacing = unit(5, "mm"),
        axis.text = element_text(size = 10), strip.text = element_text(size = 10))
ggsave(file.path(out, "Fig5_e.png"), p_e, width = 128, height = 107,
       units = "mm", dpi = 600, device = ragg::agg_png, bg = "white")

# The left and right blocks show CSS and CSS plus R1881, respectively.
scores <- read.csv("results/combination_response/Bliss_dose_means.csv")
partners <- c(f = "Niclosamide", g = "OSI-930")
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
  ragg::agg_png(file.path(out, paste0("Fig5_", letter, ".png")), 126, 64, units = "mm", res = 600, background = "white")
  draw(heat, heatmap_legend_side = "right", padding = unit(c(7, 2, 2, 2), "mm"))
  grid.text("Enzalutamide (µM)", x = .48, y = unit(3.5, "mm"), gp = gpar(fontfamily = "Arial", fontsize = 11))
  dev.off()
}
