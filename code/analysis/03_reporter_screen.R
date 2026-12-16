# Complete screening families; four biological replicates per condition.
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})
out <- "results/reporter_screen"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
w <- read.csv("data/inputs/submission/source_data/Screening/Screening_well_measurements.csv")

# Match screened formulations to their parent compounds before counting selective hits.
parent_map <- read.csv("data/inputs/submission/tables/S1_Screened_compounds.csv", check.names = FALSE) |>
  transmute(Compound, parent_compound = `Parent compound`)
d <- w |>
  filter(!Compound %in% c("Vehicle", "NTC")) |>
  group_by(Compound, Concentration, CellLine) |>
  summarise(
    mean = mean(Normalized_Proliferation), variance = var(Normalized_Proliferation),
    n = n(), .groups = "drop"
  ) |>
  pivot_wider(names_from = CellLine, values_from = c(mean, variance, n)) |>
  left_join(parent_map, by = "Compound") |>
  mutate(
    difference = mean_LASCPC - mean_LNCaP, a = variance_LASCPC / n_LASCPC, b = variance_LNCaP / n_LNCaP,
    t = difference / sqrt(a + b), df = (a + b)^2 / (a^2 / (n_LASCPC - 1) + b^2 / (n_LNCaP - 1)),
    p = 2 * pt(-abs(t), df), q = p.adjust(p, "BH"), hit = mean_LASCPC < .5 & difference < -.3 & q < .05
  )
write.csv(d, file.path(out, "selectivity_870.csv"), row.names = FALSE)
reporter <- w |>
  filter(CellLine == "LASCPC", Compound != "Vehicle") |>
  group_by(Compound, Concentration) |>
  summarise(
    mean_AR = mean(Normalized_AR_Activity), sd_AR = sd(Normalized_AR_Activity),
    viability = mean(Normalized_Proliferation), n = n(), .groups = "drop"
  ) |>
  mutate(
    log2FC = log2(mean_AR), t = (mean_AR - 1) / (sd_AR / sqrt(n)), p = 2 * pt(-abs(t), n - 1),
    q = p.adjust(p, "BH"), reporter_hit = mean_AR > 2 & viability > .5 & q < .05
  )
write.csv(reporter, file.path(out, "reporter_one_sample_873.csv"), row.names = FALSE)
parents <- d |>
  group_by(parent_compound) |>
  summarise(selective_hit = any(hit), .groups = "drop")
write.csv(parents, file.path(out, "selective_parents.csv"), row.names = FALSE)

# Fisher tests preserve each figure's recorded enrichment background.
background <- read.csv("data/inputs/submission/source_data/Complete_statistical_families/screen/Candidate_status_all_parents.csv")
counts <- read.csv("data/inputs/submission/source_data/Complete_statistical_families/screen/Figure4c_parent_class_enrichment.csv")
enrichment <- bind_rows(lapply(seq_len(nrow(counts)), function(i) {
  d <- counts[i, ]
  a <- d$hits_in_class
  b <- d$class_total - a
  c <- sum(background$selective_hit) - a
  d0 <- nrow(background) - a - b - c
  fit <- fisher.test(matrix(c(a, b, c, d0), 2))
  odds <- (a + .5) * (d0 + .5) / ((b + .5) * (c + .5))
  se <- sqrt(sum(1 / (c(a, b, c, d0) + .5)))
  data.frame(
    class = d$class, odds_ratio = odds, ci_low = exp(log(odds) - 1.96 * se),
    ci_high = exp(log(odds) + 1.96 * se), p_value = fit$p.value
  )
})) |> mutate(p_adjusted = p.adjust(p_value, "BH"))
write.csv(enrichment, file.path(out, "selective_class_enrichment.csv"), row.names = FALSE)
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
# Apply the one-sample reporter and between-model viability criteria to treated groups.
complete <- d |>
  inner_join(reporter, by = c("Compound", "Concentration"), suffix = c("_viability", "_reporter")) |>
  mutate(dose = c("100nM" = 0.1, "1uM" = 1, "10uM" = 10)[Concentration]) |>
  arrange(Compound, dose) |>
  transmute(Formulation = Compound, Parent = parent_compound, Dose_uM = dose,
            LASCPC_01_viability = mean_LASCPC, LNCaP_viability = mean_LNCaP,
            Viability_difference_pp = 100 * (mean_LNCaP - mean_LASCPC),
            Viability_P = p_viability, Viability_BH_P = q_viability,
            AR_fold_change = mean_AR, AR_P = p_reporter, AR_BH_P = q_reporter,
            Selective = hit, AR_elevating = reporter_hit)
stopifnot(nrow(complete) == 870, !anyNA(complete), n_distinct(complete$Parent) == 268,
          !anyDuplicated(complete[c("Formulation", "Dose_uM")]))
write.table(complete, file.path(out, "screen_all_870.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
parent_hits <- complete |>
  group_by(Parent) |>
  summarise(Selective = any(Selective), AR_elevating = any(AR_elevating), .groups = "drop")
stopifnot(sum(parent_hits$Selective) == 37, sum(parent_hits$AR_elevating) == 19,
          sum(parent_hits$Selective & parent_hits$AR_elevating) == 3)
write.csv(parent_hits, file.path(out, "screen_all_268_parents.csv"), row.names = FALSE)
