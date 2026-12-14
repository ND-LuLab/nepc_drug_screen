# Current DESeq2 contrasts, GSEA and six-condition GSVA.
suppressPackageStartupMessages({
  library(DESeq2)
  library(edgeR)
  library(fgsea)
  library(GSVA)
  library(limma)
  library(dplyr)
  library(tidyr)
  library(data.table)
})
set.seed(20261103)
out <- "results/rnaseq_pathways"
dir.create(out, recursive = TRUE, showWarnings = FALSE)
dds <- readRDS("data/inputs/01_processed/current/dds_all27.rds")
meta <- as.data.frame(colData(dds))
write.csv(meta, file.path(out, "RNAseq_samples.csv"), row.names = FALSE)
# The retained fitted object uses design ~state and rowSums(counts)>1.
# To refit it: dds <- DESeq(DESeqDataSetFromMatrix(counts(dds),meta,~state),quiet=TRUE)
contrasts <- read.csv("data/inputs/submission/source_data/v29_method_support/GSEA_resources/current_contrasts.csv")
pathways <- readRDS("data/inputs/01_processed/current/GSEA_gene_sets.rds")
set_info <- fread("data/inputs/submission/source_data/v29_method_support/GSEA_resources/gene_set_metadata.csv")
original_order <- read.csv("data/inputs/01_processed/current/GSEA_original_contrast_order.csv")

# Rank genes within each DESeq2 contrast before testing the pathway sets.
all_gsea <- list()
for (i in seq_len(nrow(contrasts))) {
  ct <- contrasts$contrast[i]
  # Preserve the deposited full-precision Wald tables and the original per-contrast seed.
  de <- fread(paste0("data/inputs/submission/source_data/v29_method_support/GSEA_resources/DE_", ct, ".csv.gz"))
  ranks <- de |>
    filter(!is.na(gene), gene != "", is.finite(stat)) |>
    arrange(desc(abs(stat)), gene) |>
    distinct(gene, .keep_all = TRUE) |>
    arrange(desc(stat), gene)
  set.seed(20261102 + match(ct, original_order$contrast))
  z <- fgseaMultilevel(pathways, setNames(ranks$stat, ranks$gene),
    minSize = 15, maxSize = 500,
    gseaParam = 1, scoreType = "std", sampleSize = 101, nPermSimple = 10000, eps = 0,
    BPPARAM = BiocParallel::SerialParam()
  ) |>
    as.data.frame() |>
    select(-padj) |>
    left_join(select(set_info, collection, pathway), by = "pathway") |>
    mutate(contrast = ct, FDR_contrast = p.adjust(pval, "BH")) |>
    group_by(collection) |>
    mutate(FDR_collection = p.adjust(pval, "BH")) |>
    ungroup()
  all_gsea[[ct]] <- z
}
gsea <- bind_rows(all_gsea)
saveRDS(gsea, file.path(out, "current_GSEA.rds"))
gsea$leadingEdge <- vapply(gsea$leadingEdge, paste, character(1), collapse = ";")
fwrite(gsea, file.path(out, "current_GSEA.csv.gz"))

# GSVA uses the saved TMM logCPM matrix and full pathway memberships.
expression <- readRDS("data/inputs/01_processed/current/GSVA_TMM_logCPM.rds")
sets <- readRDS("data/inputs/01_processed/current/GSVA_gene_sets.rds")
m <- read.csv("data/inputs/01_processed/current/GSVA_samples.csv")
m$condition <- factor(m$condition, c(
  "Parental_NTC", "Parental_CSS", "Parental_R1881",
  "AR_NTC", "AR_CSS", "AR_R1881"
))
scores <- gsva(gsvaParam(expression, sets,
  minSize = 5, maxSize = 500, kcdf = "Gaussian", tau = 1,
  maxDiff = TRUE, absRanking = FALSE, sparse = FALSE, checkNA = "yes", use = "all.obs", filterRows = TRUE,
  ondisk = "no", verbose = FALSE
), verbose = FALSE, BPPARAM = BiocParallel::SerialParam(progressbar = FALSE))
scores <- scores[names(sets), m$sample_id]
fwrite(data.frame(pathway = rownames(scores), scores, check.names = FALSE), file.path(out, "GSVA_scores.csv"))
saveRDS(scores, file.path(out, "GSVA_scores.rds"))
design <- model.matrix(~ 0 + condition, m)
colnames(design) <- levels(m$condition)
fit <- lmFit(scores, design)
contrast <- makeContrasts(
  AR_ligand = AR_R1881 - AR_CSS, Parental_ligand = Parental_R1881 - Parental_CSS,
  AR_CSS_vs_NTC = AR_CSS - AR_NTC, Parental_CSS_vs_NTC = Parental_CSS - Parental_NTC,
  AR_vs_parental_NTC = AR_NTC - Parental_NTC, AR_vs_parental_CSS = AR_CSS - Parental_CSS,
  AR_vs_parental_R1881 = AR_R1881 - Parental_R1881,
  AR_by_R1881 = (AR_R1881 - AR_CSS) - (Parental_R1881 - Parental_CSS),
  AR_by_CSS = (AR_CSS - AR_NTC) - (Parental_CSS - Parental_NTC), levels = design
)
moderated <- eBayes(contrasts.fit(fit, contrast))
stats <- bind_rows(lapply(colnames(contrast), function(ct) {
  topTable(moderated, coef = ct, number = Inf, sort.by = "none", confint = TRUE) |>
    tibble::rownames_to_column("pathway") |>
    mutate(contrast = ct)
})) |>
  rename(delta_GSVA = logFC, p_raw = P.Value, FDR_contrast = adj.P.Val) |>
  mutate(FDR_all_tests = p.adjust(p_raw, "BH"))
fwrite(stats, file.path(out, "GSVA_contrasts.csv"))
saveRDS(list(fit = fit, contrasts = contrast, moderated = moderated), file.path(out, "GSVA_models.rds"))
writeLines(capture.output(sessionInfo()), file.path(out, "session_info.txt"))
