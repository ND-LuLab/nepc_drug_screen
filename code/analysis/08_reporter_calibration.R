# Run from the project root.
library(dplyr)
library(tidyr)
out <- "results/reporter_calibration"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
raw <- read.csv("data/inputs/submission/source_data/Figure_3/f/reporter_linearity_well_level.csv")
densities <- c(1250, 2500, 5000)
selected <- subset(raw, cells %in% densities & cell_line %in% c(
  "LASCPC-01",
  "LASCPC-01-AR"
) & !prism_excluded)
stopifnot(nrow(selected) == 96, !anyDuplicated(selected[c(
  "cells", "buffer", "cell_line",
  "technical_well", "channel"
)]))
wells <- selected |>
  select(-prism_excluded) |>
  pivot_wider(names_from = channel, values_from = rlu) |>
  mutate(
    cell_line = recode(cell_line, "LASCPC-01-AR" = "LASCPC-AR"),
    run = recode(buffer, pH5.2 = "Run 1", pH7.4 = "Run 2"),
    ratio = Firefly / Renilla
  )
stopifnot(all(is.finite(wells$ratio)), all(table(wells$cells, wells$cell_line, wells$run) == 4))
write.csv(wells, file.path(out, "paired_wells.csv"), row.names = FALSE)
models <- c("LASCPC-01", "LASCPC-AR")
channels <- c("Firefly", "Renilla", "ratio")
long <- wells |>
  mutate(
    cell_line = factor(cell_line, levels = models),
    center = match(cells, densities) + if_else(cell_line == models[1], -.19, .19),
    x = center + (technical_well + if_else(run == "Run 2", 4, 0) - 4.5) * .028
  ) |>
  pivot_longer(all_of(channels), names_to = "readout", values_to = "signal")
means <- long |>
  group_by(readout, cells, cell_line, center) |>
  summarise(n = n(), mean = mean(signal), .groups = "drop")
write.csv(means, file.path(out, "well_means.csv"), row.names = FALSE)

# Compare cell lines at each of the three densities and adjust the nine tests together.
stats <- long |>
  group_by(readout, cells) |>
  summarise(
    p = t.test(signal[cell_line == models[2]], signal[cell_line == models[1]])$p.value,
    maximum = max(signal), .groups = "drop"
  ) |>
  mutate(
    p_holm = p.adjust(p, method = "holm"), middle = match(cells, densities),
    label = if_else(p_holm < .001, "P < 0.001", sprintf("P = %.3f", p_holm))
  )
write.csv(stats, file.path(out, "statistics.csv"), row.names = FALSE)
write.csv(long, file.path(out, "plot_values.csv"), row.names = FALSE)
