# Figure 1. Prostate cancer cell models and clinical expression profiles.
# Run from the project root.

library(ggplot2)
library(cowplot)
library(grid)
library(ggrepel)

set.seed(20261103)
theme_set(theme_cowplot(font_family = "Arial", font_size = 11, line_size = .35) +
  theme(
    axis.text = element_text(size = 10.5, colour = "black"), axis.title = element_text(size = 11),
    legend.text = element_text(size = 10.5), legend.title = element_text(size = 10.5),
    strip.text = element_text(size = 11), strip.background = element_blank(),
    plot.margin = margin(2, 2, 2, 2, "mm"), legend.key.size = unit(3, "mm")
  ))

out <- "results/figures/Figure_1"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# 1a and 1b are immunoblot images. The design diagram in 1f is in the slide deck.
# 1c. Place each profile using the two scaled CDHu40 gene-group means.
dat <- "results/cdhu40"
landscape <- readRDS("data/inputs/submission/objects/Figure_1/Fig1_b.rds")
points <- read.csv(file.path(dat, "Fig1_b.csv"))
idx <- match(landscape$data$display, points$Profile)
stopifnot(!anyNA(idx))
landscape$data$AR_score <- points$Lower_in_NEPC_mean_z[idx]
landscape$data$NE_score <- points$Higher_in_NEPC_mean_z[idx]
landscape$data$ar01 <- points$Lower_in_NEPC_scaled[idx]
landscape$data$ne01 <- points$Higher_in_NEPC_scaled[idx]
landscape <- landscape + labs(
  x = "CDHu40-NE score",
  y = "CDHu40-AR score"
)
ggsave(file.path(out, "Fig1_c.png"), landscape,
  width = 144.99, height = 134.76,
  units = "mm", dpi = 600, device = ragg::agg_png, bg = "white"
)

# 1d. Keep the reported gene order and the ten displayed cell models.
heat <- readRDS("data/inputs/submission/objects/Figure_1/Fig1_c.rds")
heat_data <- read.csv(file.path(dat, "Fig1_c.csv"))
heat_data$gene <- factor(heat_data$gene, unique(heat_data$gene))
heat_data$cell_line <- factor(heat_data$cell_line, rev(unique(heat_data$cell_line)))
heat_data$direction <- factor(heat_data$direction, c("Lower in NEPC", "Higher in NEPC"))
heat$data <- heat_data
heat$facet$params$labeller <- labeller(direction = c(
  "Lower in NEPC" = "CDHu40-AR",
  "Higher in NEPC" = "CDHu40-NE"
))
ggsave(file.path(out, "Fig1_d.png"), heat,
  width = 171.8, height = 65.97, units = "mm",
  dpi = 600, device = ragg::agg_png, bg = "white"
)

# 1e. The saved ternary plot retains the separate cohort and phenotype legends.
p <- readRDS("data/inputs/03_results/figure1d_native_legend_20261211/v2/Fig1_d.rds")
ggsave(file.path(out, "Fig1_e.png"), p,
  width = 143, height = 94, units = "mm", dpi = 600,
  device = ragg::agg_png, bg = "white"
)
