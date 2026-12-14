# Reproduce the four baseline class comparisons in the displayed S3b panel.
out <- "results/hdac"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
x <- read.delim("data/figure_tables/Supplementary_Figure_S3/S3b_baseline_gene_expression.tsv")
classes <- list(I = c(1, 2, 3, 8), IIa = c(4, 5, 7, 9), IIb = c(6, 10), IV = 11)
for (cl in names(classes)) x$class[x$gene %in% paste0("HDAC", classes[[cl]])] <- cl
scores <- aggregate(row_z ~ sample_id + group + class, x, mean)
scores$group <- relevel(factor(scores$group), "LNCaP")
stopifnot(nrow(scores) == 60L, all(table(scores$group, scores$class) == 3))
stats <- do.call(rbind, lapply(names(classes), function(cl) {
  fit <- lm(row_z ~ group, subset(scores, class == cl))
  tab <- as.data.frame(summary(emmeans::contrast(emmeans::emmeans(fit, ~group),
    "trt.vs.ctrl",
    ref = 1
  ), infer = TRUE, adjust = "none"))
  tab$class <- cl
  tab$p_holm <- p.adjust(tab$p.value, "holm")
  tab
}))
write.csv(scores, file.path(out, "S3b_model_scores.csv"), row.names = FALSE)
write.csv(stats, file.path(out, "S3b_model_contrasts.csv"), row.names = FALSE)


# Use patient as a random intercept for repeated clinical specimens.
clinical <- read.delim("data/figure_tables/Supplementary_Figure_S3/S3d_Labrecque_class_scores.tsv")
clinical$group <- factor(clinical$group, c("ARPC", "ARLPC", "AMPC", "DNPC", "SCNPC"))
contrasts <- lapply(split(clinical, clinical$class), function(d) {
  fit <- nlme::lme(class_z ~ group,
    data = d, random = ~ 1 | id, weights = nlme::varIdent(form = ~ 1 | group),
    method = "REML", control = nlme::lmeControl(opt = "optim", msMaxIter = 500)
  )
  em <- emmeans::emmeans(fit, ~group, mode = "containment")
  tab <- as.data.frame(summary(emmeans::contrast(em, "trt.vs.ctrl", ref = 1), infer = TRUE, adjust = "none"))
  tab$class <- d$class[1]
  tab$p_holm <- p.adjust(tab$p.value, "holm")
  tab
})
write.csv(do.call(rbind, contrasts), file.path(out, "S3d_clinical_contrasts.csv"), row.names = FALSE)
