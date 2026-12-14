# Retain acquisition-specific normalization and regenerate the reported model curves.
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})
out <- "results/dose_response"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
w <- read.csv("data/inputs/submission/source_data/v29_method_support/dose_response/Dose_all_wells_existing_QC.csv")
fits <- read.csv("data/inputs/submission/source_data/v29_method_support/dose_response/complete_saved_fits.csv")
summary <- w |>
  filter(included, concentration_uM > 0) |>
  group_by(assay, drug, cell_line, concentration_uM) |>
  summarise(mean = mean(normalized_signal), sd = sd(normalized_signal), n = n(), .groups = "drop")
write.csv(summary, file.path(out, "technical_well_summary.csv"), row.names = FALSE)

# Evaluate each saved curve at the measured concentration range.
curves <- list()
for (i in which(is.finite(fits$IC50_uM) & is.finite(fits$slope) & is.finite(fits$top))) {
  f <- fits[i, ]
  doses <- w$concentration_uM[w$assay == f$assay & w$drug == f$drug & w$cell_line == f$cell_line & w$included & w$concentration_uM > 0]
  if (!length(doses)) next
  x <- exp(seq(log(min(doses)), log(max(doses)), length.out = 160))
  curves[[i]] <- data.frame(
    assay = f$assay, drug = f$drug, cell_line = f$cell_line, concentration_uM = x,
    response = f$bottom + (f$top - f$bottom) * plogis(-f$slope * (log(x) - f$logIC50)), status = f$status
  )
}
write.csv(bind_rows(curves), file.path(out, "curves_from_reported_parameters.csv"), row.names = FALSE)
write.csv(fits, file.path(out, "reported_fit_statistics.csv"), row.names = FALSE)
# Current fits, confidence intervals and QC decisions stay tied to the original acquisitions.
# Their original refit implementation is in the retired ZIP under recovered_originals/.
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
