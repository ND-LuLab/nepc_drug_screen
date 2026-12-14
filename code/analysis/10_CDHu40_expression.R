# Compute the two published gene-group summaries and the ten-profile heatmap table.
dat <- "results/cdhu40"
dir.create(dat, recursive = TRUE, showWarnings = FALSE)
reference <- read.delim("data/inputs/03_results/cdhu40_20261210/v1/data/Liu_CDHu40_Fig4A.tsv", check.names = FALSE)
expr <- readRDS("data/inputs/01_processed/current/combat_corrected_expr.rds")
directions <- c("Lower in NEPC", "Higher in NEPC")
stopifnot(
  identical(reference$uKIN_rank, 1:40), !anyDuplicated(reference$Published_gene),
  !anyDuplicated(reference$Expression_matrix_symbol),
  identical(as.integer(table(factor(reference$Direction, directions))), c(13L, 27L))
)
present <- reference$Expression_matrix_symbol %in% rownames(expr)
members <- reference[present, ]
values <- expr[members$Expression_matrix_symbol, , drop = FALSE]
rownames(values) <- members$Published_gene
stopifnot(all(is.finite(values)), all(apply(values, 1, sd) > 0), ncol(values) == 14)

# Check low abundance directly in the original count matrix for the libraries used
# to calculate untreated in-house profiles. Use zero only for observed count zero.
dds <- readRDS("data/inputs/01_processed/current/dds_all27.rds")
untreated <- SummarizedExperiment::colData(dds)$treatment == "untreated"
raw <- DESeq2::counts(dds)[reference$Expression_matrix_symbol, untreated, drop = FALSE]
stopifnot(ncol(raw) == 15)
coverage <- transform(reference,
  In_integrated_matrix = present,
  Untreated_libraries_with_reads = rowSums(raw > 0),
  Untreated_min_reads = apply(raw, 1, min),
  Untreated_max_reads = apply(raw, 1, max)
)
write.table(coverage, file.path(dat, "CDHu40_coverage.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(data.frame(Published_gene = reference$Published_gene, raw, check.names = FALSE),
  file.path(dat, "CDHu40_untreated_counts.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(data.frame(Published_gene = members$Published_gene, values, check.names = FALSE),
  file.path(dat, "CDHu40_integrated_expression.tsv"),
  sep = "\t", quote = FALSE,
  row.names = FALSE
)

# The scatterplot is a descriptive summary of the two published gene groups.
# Scale within each gene across the 14 profiles; then rescale each group mean.
standardize <- function(matrix) t(scale(t(matrix)))
unit_range <- function(x) (x - min(x)) / diff(range(x))

# Match the expression matrix to the profile order used in the scatterplot.
landscape <- readRDS("data/inputs/submission/objects/Figure_1/Fig1_b.rds")
z <- standardize(values)
stopifnot(setequal(landscape$data$sample, colnames(z)))
group_mean <- function(direction) {
  colMeans(z[members$Direction == direction, landscape$data$sample, drop = FALSE])
}
landscape$data$AR_score <- unname(group_mean(directions[1]))
landscape$data$NE_score <- unname(group_mean(directions[2]))
landscape$data$ar01 <- unit_range(landscape$data$AR_score)
landscape$data$ne01 <- unit_range(landscape$data$NE_score)
points <- with(landscape$data, data.frame(
  Profile = display, Source = origin,
  Lower_in_NEPC_mean_z = AR_score, Higher_in_NEPC_mean_z = NE_score,
  Lower_in_NEPC_scaled = ar01, Higher_in_NEPC_scaled = ne01
))
write.csv(points, file.path(dat, "Fig1_b.csv"), row.names = FALSE)

# The original heatmap standardizes within its ten displayed cell models.
# LNCaP in the heatmap is the CCLE profile. Retain untruncated z scores in the data.
model <- c(
  "NCI-H660" = "NCI-H660", "LASCPC-AR" = "LASCPC-01-AR",
  "LASCPC-01" = "LASCPC-01", "PC3" = "PC-3", "DU145" = "DU 145",
  "22Rv1" = "22Rv1", "VCaP" = "VCaP", "LNCaP-AR DKO" = "DKO (sgTP53/RB1)",
  "LNCaP/AR" = "LNCaP-AR", "LNCaP" = "LNCaP clone FGC"
)

heat_values <- standardize(values[, unname(model), drop = FALSE])
colnames(heat_values) <- names(model)
heat_data <- expand.grid(
  gene = members$Published_gene, cell_line = rev(names(model)),
  KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE
)
heat_data$z_score <- as.numeric(heat_values[cbind(heat_data$gene, heat_data$cell_line)])
heat_data$direction <- factor(members$Direction[match(
  heat_data$gene,
  members$Published_gene
)], levels = directions)
heat_data$gene <- factor(heat_data$gene, levels = members$Published_gene)
heat_data$cell_line <- factor(heat_data$cell_line, levels = names(model))
write.csv(heat_data, file.path(dat, "Fig1_c.csv"), row.names = FALSE)
