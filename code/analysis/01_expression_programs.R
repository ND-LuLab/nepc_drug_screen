# UCell scores and complete program-wise comparison families.
suppressPackageStartupMessages({
  library(UCell)
  library(dplyr)
  library(tidyr)
  library(nlme)
  library(emmeans)
})
set.seed(20261029)
out <- "results/expression_programs"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
x <- readRDS("data/inputs/01_processed/current/ucell_scoring_inputs.rds")
states <- c("LDL-CSS", "LDL-10R", "LDA-CSS", "LDA-10R", "LDL-NTC", "LDA-NTC", "LNCaP", "1892", "86G3ER")
subtypes <- c("ARPC", "ARLPC", "AMPC", "DNPC", "SCNPC")
suffix <- c(Lab_AR = "AR", Lab_NEI = "NEURO_I", Lab_NEII = "NEURO_II")
models <- list()

# Score the same three gene programs in each expression matrix.
for (cohort in c("experimental", "clinical")) {
  expression <- x[[paste0(cohort, "_expression")]]
  metadata <- x[[paste0(cohort, "_metadata")]]
  u <- ScoreSignatures_UCell(
    matrix = expression, features = x$features, maxRank = x$settings$maxRank,
    missing_genes = "skip", ties.method = "average", name = "", chunk.size = 100, BPPARAM = BiocParallel::SerialParam()
  )
  scores <- as.data.frame(u) |>
    tibble::rownames_to_column("sample_id") |>
    pivot_longer(-sample_id, names_to = "program_id", values_to = "score")
  if (cohort == "clinical") names(metadata)[names(metadata) == "sample"] <- "sample_id"
  scores <- left_join(scores, metadata, by = "sample_id")
  write.csv(scores, file.path(out, paste0(cohort, "_UCell_scores.csv")), row.names = FALSE)
  for (program in names(suffix)) {
    d <- filter(scores, program_id == program)
    if (cohort == "experimental") {
      d$group <- factor(d$state, states)
      pairs <- t(combn(states, 2))
      tests <- bind_rows(lapply(seq_len(nrow(pairs)), function(i) {
        a <- d$score[d$group == pairs[i, 1]]
        b <- d$score[d$group == pairs[i, 2]]
        z <- t.test(a, b)
        data.frame(
          group1 = pairs[i, 1], group2 = pairs[i, 2], estimate = mean(a) - mean(b),
          SE = sqrt(var(a) / length(a) + var(b) / length(b)), df = unname(z$parameter),
          ci_low = z$conf.int[1], ci_high = z$conf.int[2], statistic = unname(z$statistic), p_raw = z$p.value
        )
      }))
    } else {
      d$subtype <- factor(d$subtype, subtypes)
      fit <- lme(score ~ subtype, random = ~ 1 | patient, weights = varIdent(form = ~ 1 | subtype), data = d, method = "REML")
      models[[program]] <- fit
      tests <- as.data.frame(summary(contrast(emmeans(fit, ~subtype, mode = "containment"),
        "pairwise",
        adjust = "none"
      ), infer = c(TRUE, TRUE), adjust = "none")) |>
        rename(ci_low = lower.CL, ci_high = upper.CL, statistic = t.ratio, p_raw = p.value) |>
        mutate(group1 = sub(" - .*", "", contrast), group2 = sub(".* - ", "", contrast))
    }
    if (cohort == "experimental") {
      families <- c(
        setNames(rep("LASCPC-01", 3), c("LDL-NTC", "LDL-CSS", "LDL-10R")),
        setNames(rep("LASCPC-AR", 3), c("LDA-NTC", "LDA-CSS", "LDA-10R")),
        setNames(rep("LNCaP", 3), c("LNCaP", "1892", "86G3ER"))
      )
      tests <- tests |>
        filter(families[group1] == families[group2]) |>
        mutate(comparison_family = unname(families[group1])) |>
        group_by(comparison_family) |>
        mutate(p_holm = p.adjust(p_raw, "holm")) |>
        ungroup()
    } else {
      tests <- tests |>
        filter(group1 == "ARPC") |>
        mutate(p_holm = p.adjust(p_raw, "holm"))
    }
    tests$program <- program
    write.csv(tests, file.path(out, paste0(cohort, "_", suffix[program], "_statistics.csv")), row.names = FALSE)
  }
}
saveRDS(models, file.path(out, "clinical_mixed_models.rds"))
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
