# Calculate Bliss and inhibition beyond the stronger single agent for each run.
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})
out <- "results/combination_response"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
bound <- function(x) pmax(0, pmin(1, x))
w <- read.csv("data/inputs/submission/source_data/Combination_experiments/plate_wells.csv") |>
  select(drug_index:absorbance_595) |>
  mutate(signal = absorbance_570 - absorbance_595) |>
  group_by(sheet_name, run, condition) |>
  mutate(control_signal = signal[drug_uM == 0 & enza_uM == 0], viability = signal / control_signal) |>
  ungroup()

# Match each combination well to single agents from the same run and medium.
drug_control <- w |>
  filter(enza_uM == 0) |>
  select(sheet_name, run, condition, drug_uM, drug_alone = viability)
enza_control <- w |>
  filter(drug_uM == 0) |>
  select(sheet_name, run, condition, enza_uM, enza_alone = viability)
w <- w |>
  left_join(drug_control, by = c("sheet_name", "run", "condition", "drug_uM")) |>
  left_join(enza_control, by = c("sheet_name", "run", "condition", "enza_uM")) |>
  mutate(
    # Only the Bliss calculation uses viability on the probability scale.
    bliss_score_pp = 100 * (bound(drug_alone) * bound(enza_alone) - bound(viability)),
    hsa_score_pp = 100 * (pmin(drug_alone, enza_alone) - viability)
  )
write.csv(w, file.path(out, "plate_wells.csv"), row.names = FALSE)
runs <- w |>
  filter(drug_uM > 0, enza_uM > 0) |>
  group_by(sheet_name, display_name, condition, run) |>
  summarise(Bliss = mean(bliss_score_pp), HSA = mean(hsa_score_pp), n_dose_pairs = n(), .groups = "drop")
write.csv(runs, file.path(out, "run_scores.csv"), row.names = FALSE)
shifts <- runs |>
  select(sheet_name, display_name, run, condition, Bliss) |>
  pivot_wider(names_from = condition, values_from = Bliss) |>
  mutate(shift_pp = CSS_R1881 - CSS)
write.csv(shifts, file.path(out, "Bliss_run_shifts.csv"), row.names = FALSE)
write.csv(
  w |> filter(drug_uM > 0, enza_uM > 0) |>
    group_by(sheet_name, display_name, condition, drug_uM, enza_uM) |>
    summarise(bliss_score_pp = mean(bliss_score_pp), n_runs = n(), .groups = "drop"),
  file.path(out, "Bliss_dose_means.csv"),
  row.names = FALSE
)
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
