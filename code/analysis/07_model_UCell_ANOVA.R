# Analyze the independent biological libraries as a balanced 2 x 3 design.
library(emmeans)
out <- "results/model_programs"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
lines <- c("LASCPC-01", "LASCPC-AR")
media <- c("NTC", "CSS", "R1881")
tests <- contrasts_out <- list()

# Fit each program separately using three biological libraries per cell line and medium.
for (panel in c("d", "e", "f")) {
  program <- c(d = "AR", e = "NEURO_I", f = "NEURO_II")[[panel]]
  input <- sprintf("data/inputs/submission/source_data/Figure_2/%s_models/F2d_%s.csv", panel, program)
  data <- read.csv(input)
  d <- subset(data, cell_line %in% c("LASCPC-01", "LASCPC-01-AR"))
  d$line <- factor(ifelse(d$cell_line == "LASCPC-01", lines[1], lines[2]), levels = lines)
  d$medium <- factor(d$medium, levels = media)
  stopifnot(all(table(d$line, d$medium) == 3), nrow(d) == 18, !anyDuplicated(d$sample_id))
  fit <- lm(score ~ line * medium, data = d)
  f <- as.data.frame(anova(fit))[1:3, ]
  tests[[panel]] <- data.frame(panel, program,
    term = rownames(f), df = f$Df,
    df_error = df.residual(fit), F = f[["F value"]], p = f[["Pr(>F)"]]
  )
  # Adjust each line's three treatment contrasts, and the three line contrasts,
  # as three distinct families per program. Intervals are nominal.
  extract <- function(grid, reverse = FALSE) {
    as.data.frame(summary(pairs(grid, reverse = reverse), infer = c(TRUE, TRUE), adjust = "none"))
  }
  within <- extract(emmeans(fit, ~ medium | line))
  between <- extract(emmeans(fit, ~ line | medium), reverse = TRUE)
  pack <- function(a, family) {
    data.frame(panel, program, family,
      contrast = a$contrast, estimate = a$estimate, SE = a$SE,
      df = a$df, lower_95 = a$lower.CL, upper_95 = a$upper.CL, p_raw = a$p.value,
      p_holm = ave(a$p.value, family, FUN = function(p) p.adjust(p, "holm"))
    )
  }
  w <- pack(within, as.character(within$line))
  b <- pack(between, rep("Between lines", 3))
  b$contrast <- paste(b$contrast, between$medium, sep = " at ")
  contrasts_out[[panel]] <- rbind(w, b)
  d$x <- 2 * (as.integer(d$medium) - 1) + as.integer(d$line)
  write.csv(d, file.path(out, paste0("Fig2_", panel, "_models_scores.csv")), row.names = FALSE)
}
write.csv(do.call(rbind, tests), file.path(out, "ANOVA.csv"), row.names = FALSE)
write.csv(do.call(rbind, contrasts_out), file.path(out, "Comparisons.csv"), row.names = FALSE)
