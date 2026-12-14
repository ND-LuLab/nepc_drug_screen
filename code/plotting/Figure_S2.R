# Figure S2. Concentration responses and relative IC50 estimates.
# Run from the project root.

library(ggplot2)
library(cowplot)
library(grid)
library(dplyr)
library(tidyr)

set.seed(20261103)
theme_set(theme_cowplot(font_family = "Arial", font_size = 11, line_size = .35) +
  theme(
    axis.text = element_text(size = 10.5, colour = "black"), axis.title = element_text(size = 11),
    legend.text = element_text(size = 10.5), legend.title = element_text(size = 10.5),
    strip.text = element_text(size = 11), strip.background = element_blank(),
    plot.margin = margin(2, 2, 2, 2, "mm"), legend.key.size = unit(3, "mm")
  ))

out <- "results/figures/Figure_S2"
dir.create(out, recursive = TRUE, showWarnings = FALSE)

# Recover the measured Scriptaid vehicle controls using the original offsets.
wells <- read.csv("data/inputs/submission/source_data/v29_method_support/dose_response/Dose_all_wells_existing_QC.csv")
norm <- read.csv("data/inputs/submission/source_data/v29_method_support/dose_response/Dose_scriptaid_six_normalization.csv")
scr_file <- "data/inputs/00_raw_data/recovered/03_results/20261028_rewritten_v3_plots/source_data/F5d_Scriptaid_six_technical_wells.csv"
scr <- read.csv(scr_file)
scr_vehicle_file <- "data/inputs/00_raw_data/recovered/03_results/20261006_v34_raw_data_recovery/data/S6_Scriptaid_raw_vehicle_Prism.csv"
scr_vehicle <- read.csv(scr_vehicle_file, check.names = FALSE) |>
  mutate(source_row = row_number()) |>
  pivot_longer(-c(X_nM, source_row),
    names_to = c("cell_line", "replicate"),
    names_pattern = "(.+)_R([0-9]+)", values_to = "vehicle_relative_signal"
  ) |>
  mutate(cell_line = recode(cell_line, "22RV1" = "22Rv1")) |>
  left_join(distinct(scr, cell_line, pooled_vehicle_net_mean), by = "cell_line") |>
  left_join(norm, by = "cell_line") |>
  mutate(
    concentration_uM = round(X_nM / 1000, 12),
    net_signal = vehicle_relative_signal / 100 * pooled_vehicle_net_mean,
    normalized_signal = 100 * (net_signal - zero_net) / denominator
  )
panel_ids <- c(
  "a_left", "a_right", "b", "c", "d_left", "d_right", "e_left", "e_right", "f_left",
  "f_right", "g_left", "g_right", "h_left", "h_right", "i_left", "i_right"
)
model_order <- c("LNCaP", "LASCPC-01", "LNCaP/AR", "LNCaP/AR-sgTP53/RB1", "NCI-H660", "22Rv1", "DU145", "PC3")
labels <- setNames(model_order, model_order)
labels["LNCaP/AR-sgTP53/RB1"] <- "LNCaP/AR DKO"
for (id in panel_ids) {
  src <- file.path("data/inputs/submission/source_data/Figure_S3", id)
  points <- read.csv(file.path(src, "points.csv"))
  curves <- read.csv(file.path(src, "curves.csv"))
  fits <- read.csv(file.path(src, "statistics.csv"))
  # The retained S3c object points to a different plot; reuse the six-model layout.
  template_id <- if (id == "c") "a_right" else id
  original <- readRDS(paste0("data/inputs/submission/objects/Figure_S3/FigS3_", template_id, ".rds"))
  old_curve <- original$children$curve$children[[1]]
  old_panel <- old_curve$grobs[[which(old_curve$layout$name == "panel")]]
  old_points <- old_panel$children[[grep("geom_point", names(old_panel$children))[1]]]
  template_points <- read.csv(file.path("data/inputs/submission/source_data/Figure_S3", template_id, "points.csv"))
  palette <- unique(data.frame(
    cell_line = template_points$cell_line, color = old_points$gp$col,
    shape = old_points$pch
  ))
  colors <- setNames(palette$color, palette$cell_line)
  shapes <- setNames(palette$shape, palette$cell_line)
  title <- old_curve$grobs[[which(old_curve$layout$name == "title")]]$children[[1]]$label
  if (id == "c") title <- "Scriptaid"

  if (id == "c") {
    vehicle <- scr_vehicle |>
      filter(concentration_uM == 0) |>
      transmute(
        assay = "S6", drug = "Scriptaid", cell_line, concentration_uM,
        technical_replicate = paste(source_row, replicate, sep = ":"),
        normalized_signal, denominator,
        denominator_source = "saved Scriptaid offset and model-specific reference",
        source_workbook = scr_vehicle_file, acquisition_well = NA_character_, included = TRUE,
        blank_status = "Saved inhibited-dose reference; see Scriptaid normalization ledger"
      )
  } else {
    vehicle <- wells |>
      filter(assay == fits$assay[1], drug == fits$drug[1], concentration_uM == 0, included) |>
      semi_join(points, by = "cell_line") |>
      select(
        assay, drug, cell_line, concentration_uM, technical_replicate, normalized_signal,
        denominator, denominator_source, source_workbook, acquisition_well, included, blank_status
      )
  }
  control <- vehicle |>
    group_by(cell_line) |>
    summarise(
      concentration_uM = 0, mean = mean(normalized_signal), sd = sd(normalized_signal),
      n = n(), .groups = "drop"
    )
  stopifnot(setequal(control$cell_line, unique(points$cell_line)), all(control$n >= 2))
  display_vehicle <- min(points$concentration_uM) / 30
  control <- control |>
    arrange(match(cell_line, model_order)) |>
    mutate(display_concentration_uM = display_vehicle * 10^seq(-.42, .42, length.out = n()))
  plot_points <- bind_rows(mutate(control, point_type = "vehicle"), mutate(points, point_type = "treated")) |>
    mutate(
      display_concentration_uM = if_else(point_type == "vehicle", display_concentration_uM,
        concentration_uM
      ),
      cell_line = factor(cell_line, model_order)
    )
  curves$cell_line <- factor(curves$cell_line, model_order)
  curve_min <- min(points$concentration_uM)
  p <- ggplot(plot_points, aes(display_concentration_uM, mean, colour = cell_line, shape = cell_line)) +
    geom_hline(yintercept = 100, colour = "grey75", linetype = "dotted", linewidth = .3) +
    geom_vline(
      xintercept = sqrt(display_vehicle * curve_min), colour = "grey80",
      linetype = "dotted", linewidth = .3
    ) +
    geom_line(
      data = filter(curves, fit_status != "No inhibitory profile"),
      aes(x = concentration_uM, y = response, linetype = fit_status), linewidth = .6
    ) +
    geom_errorbar(aes(ymin = mean - sd, ymax = mean + sd), width = .035, linewidth = .35) +
    geom_point(size = 1.8, stroke = .6, fill = "white") +
    scale_colour_manual(values = colors, breaks = model_order, labels = labels, name = NULL) +
    scale_shape_manual(values = shapes, breaks = model_order, labels = labels, name = NULL) +
    scale_linetype_manual(values = c(
      "Estimated" = 1, "IC50 not identifiable" = 2,
      "IC50 outside tested range" = 2, "No clear improvement over constant" = 2
    ), guide = "none") +
    scale_x_log10(
      breaks = c(display_vehicle, .01, 1, 10), labels = c("Vehicle", "0.01", "1", "10"),
      expand = expansion(mult = c(.06, .05))
    ) +
    scale_y_continuous(expand = expansion(mult = c(.06, .08))) +
    expand_limits(y = 0) +
    labs(title = title, x = "Concentration (µM)", y = "Normalized signal (%)") +
    theme_cowplot(font_family = "Arial", font_size = 15, line_size = .35) +
    theme(
      axis.text = element_text(size = 15, colour = "black"), axis.title = element_text(size = 15),
      plot.title = element_text(size = 15, face = "plain"), legend.text = element_text(size = 15),
      legend.key.size = unit(3, "mm"), legend.spacing.y = unit(0, "mm"), legend.position = "right",
      legend.margin = margin(0, 0, 0, 0), plot.margin = margin(2, 2, 2, 2, "mm")
    ) +
    guides(colour = guide_legend(override.aes = list(linetype = 0)))

  # Keep the original table and layout; update only text size and IC50 typography.
  combined <- original
  combined$children$curve$children[[1]] <- ggplotGrob(p)
  tab <- combined$children$table$children[[1]]
  panel_index <- which(tab$layout$name == "panel")
  text_index <- grep("GRID.text", names(tab$grobs[[panel_index]]$children))
  if (id == "c") {
    st <- fits[match(c("LNCaP", "LASCPC-01", "NCI-H660", "22Rv1", "DU145", "PC3"), fits$cell_line), ]
    tab$grobs[[panel_index]]$children[[text_index]]$label[seq(4, 14, 2)] <- st$display
  }
  table_labels <- recode(tab$grobs[[panel_index]]$children[[text_index]]$label,
    "AR-OE" = "LNCaP/AR", "AR-DKO" = "LNCaP/AR DKO"
  )
  table_labels <- as.expression(as.list(table_labels))
  table_labels[[2]] <- quote(plain(IC)[50] ~ "(95% CI), µM")
  tab$grobs[[panel_index]]$children[[text_index]]$label <- table_labels
  tab$grobs[[panel_index]]$children[[text_index]]$gp$fontsize <- rep(15, length(table_labels))
  tab$grobs[[panel_index]]$children[[text_index]]$gp$fontsize[2] <- 17
  combined$children$table$children[[1]] <- tab
  width <- 118
  table_height <- as.numeric(combined$children$table$vp$height) + 4
  height <- 78 + table_height + 5
  combined$children$curve$vp$height <- unit(78, "mm")
  combined$children$table$vp$height <- unit(table_height, "mm")
  combined$children$curve$vp$y <- unit(height - 1.5 - 39, "mm")
  combined$children$table$vp$y <- unit(1.5 + table_height / 2, "mm")
  # The original fit templates use left/right suffixes for paired and six-model panels.
  name <- sub("_left$", "_paired", sub("_right$", "_six_models", id))
  ragg::agg_png(file.path(out, paste0("FigS2_", name, ".png")), width, height,
    units = "mm",
    res = 600, background = "white"
  )
  grid.draw(combined)
  dev.off()
}
