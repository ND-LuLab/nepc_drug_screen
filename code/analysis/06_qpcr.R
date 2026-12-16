# qPCR ΔΔCq and the complete plate/gene-specific Tukey families.
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(readr)
  library(readxl)
  library(stringr)
})
out <- "results/qpcr"
dir.create(file.path(out, "source_data"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(out, "objects"), recursive = TRUE, showWarnings = FALSE)
files <- list.files("data/inputs/00_raw_data/validation/qpcr", full.names = TRUE)
raw <- map_dfr(files, function(f) {
  x <- read_excel(f, sheet = "0", .name_repair = "minimal")
  series <- ifelse(grepl("052724", f), "2024-05-27", "2024-05-29")
  plate <- ifelse(grepl("plate2|Plate2", f), "P2", "P1")
  transmute(x, series, plate,
    source_file = f, source_sheet = "0", source_row = row_number() + 1,
    well = Well, sample_raw = Sample, gene = recode(Target, PSA = "KLK3"), cq = Cq,
    group = recode(Sample,
      EV = "Parental", `AR-OT` = "AR-OE", `OSI 930` = "OSI-930",
      Mebondazole = "Mebendazole", ITP = "Itanapraced", NTZ = "Nitazoxanide", TPCA = "TPCA-1"
    ),
    biological_set = `Biological Set Name`, cached_fc = `fold change`
  )
})

# Normalize each target to the GAPDH mean for its plate and treatment group.
ref <- raw |>
  filter(gene == "GAPDH") |>
  group_by(series, plate, group) |>
  summarise(gapdh_mean_cq = mean(cq), gapdh_wells = n(), .groups = "drop")
d <- raw |>
  left_join(ref, by = c("series", "plate", "group")) |>
  mutate(delta_cq = cq - gapdh_mean_cq)
cal <- d |>
  filter(group == "Parental") |>
  group_by(series, plate, gene) |>
  summarise(parental_delta_cq = mean(delta_cq), .groups = "drop")
d <- d |>
  left_join(cal, by = c("series", "plate", "gene")) |>
  mutate(log2_fc = parental_delta_cq - delta_cq, fold_change = 2^log2_fc)
write_csv(d, file.path(out, "source_data/all_wells.csv"))
write_csv(ref, file.path(out, "source_data/GAPDH_reference.csv"))
d <- d |> filter(gene != "GAPDH", is.finite(cq), group != "NTC")
bars <- d |>
  group_by(series, plate, gene, group) |>
  summarise(
    n_pcr_wells = n(), mean_log2_fc = mean(log2_fc), sd_log2_fc = sd(log2_fc),
    fold_change = 2^mean_log2_fc, lower = 2^(mean_log2_fc - sd_log2_fc),
    upper = 2^(mean_log2_fc + sd_log2_fc), highest = max(fold_change, 2^max(log2_fc)), .groups = "drop"
  )
write_csv(bars, file.path(out, "source_data/expression_summary.csv"))
fits <- list()
tests <- list()
keys <- distinct(d, series, plate, gene)
for (i in seq_len(nrow(keys))) {
  k <- keys[i, ]
  x <- d |> filter(series == k$series, plate == k$plate, gene == k$gene)
  x$group <- relevel(factor(x$group), "Parental")
  fit <- aov(delta_cq ~ group, data = x)
  fits[[paste(k$series, k$plate, k$gene, sep = "_")]] <- fit
  tt <- as.data.frame(TukeyHSD(fit, "group")$group)
  tests[[i]] <- bind_cols(k[rep(1, nrow(tt)), ], tibble(
    comparison = rownames(tt),
    delta_cq_difference = tt$diff, lower95 = tt$lwr, upper95 = tt$upr, p_tukey = tt$`p adj`
  ))
}
tests <- bind_rows(tests)
write_csv(tests, file.path(out, "source_data/biological_replicate_Tukey_all_pairs.csv"))
saveRDS(fits, file.path(out, "objects/ANOVA_models.rds"))
vs <- tests |>
  filter(str_ends(comparison, "-Parental")) |>
  mutate(
    group = str_remove(comparison, "-Parental"), model_fold = 2^(-delta_cq_difference),
    model_fold_lower95 = 2^(-upper95), model_fold_upper95 = 2^(-lower95),
    inference_unit = "Biological replicate normalized to group-mean GAPDH"
  )
write_csv(vs, file.path(out, "source_data/biological_replicate_Tukey_vs_parental.csv"))

writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
