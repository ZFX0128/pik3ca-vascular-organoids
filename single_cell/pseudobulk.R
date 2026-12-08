script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(normalizePath(script)), "common.R"))
args <- commandArgs(TRUE)
if (length(args) < 4L || length(args) > 5L) {
  stop("Usage: pseudobulk.R organoid|human broad_annotated.rds compartment out_dir [human_CPM_pseudocount]")
}
mode <- match.arg(args[1], c("organoid", "human"))
if ((mode == "human" && length(args) != 5L) || (mode == "organoid" && length(args) != 4L)) stop("Check mode-specific arguments.")
obj <- readRDS(args[2])
meta <- obj[[]]
if (!all(c("sample_id", "group", "compartment") %in% names(meta))) stop("Input needs broad annotations.")
samples <- unique(meta[, c("sample_id", "group"), drop = FALSE])
if (anyNA(samples) || anyDuplicated(samples$sample_id)) stop("Each preparation must have one group.")
cells <- rownames(meta)[meta$compartment == args[3] & !is.na(meta$compartment)]
if (!length(cells) || !setequal(meta[cells, "sample_id"], samples$sample_id)) stop("Each preparation must contain cells in ", args[3])
raw <- counts_layer(obj)[, cells, drop = FALSE]
values <- if (inherits(raw, "sparseMatrix") && "x" %in% methods::slotNames(raw)) raw@x else as.vector(raw)
if (anyNA(values) || any(!is.finite(values) | values < 0 | values != floor(values))) {
  stop("RNA assay must contain unnormalized integer counts.")
}
design <- Matrix::sparseMatrix(i = seq_along(cells), j = match(meta[cells, "sample_id"], samples$sample_id),
                               x = 1, dims = c(length(cells), nrow(samples)))
counts <- as.matrix(raw %*% design)
dimnames(counts) <- list(rownames(raw), samples$sample_id)
samples$cells <- as.integer(Matrix::colSums(design))
samples$library_size <- colSums(counts)
if (any(samples$library_size == 0) || any(counts > .Machine$integer.max)) stop("Invalid pseudobulk library size or count.")
out <- out_dir(args[4])
write_tsv(samples, file.path(out, "preparations.tsv"))
write_tsv(data.frame(gene = rownames(counts), counts, check.names = FALSE), file.path(out, "counts.tsv"))
if (mode == "organoid") {
  suppressPackageStartupMessages(library(DESeq2))
  if (!setequal(samples$group, c("WT", "PIK")) || min(table(samples$group)) < 2L) stop("Need independently replicated WT and PIK preparations.")
  rownames(samples) <- samples$sample_id
  samples$group <- factor(samples$group, levels = c("WT", "PIK"))
  storage.mode(counts) <- "integer"
  dds <- DESeqDataSetFromMatrix(counts, samples, design = ~ group)
  dds <- DESeq(dds[rowSums(counts) > 0, ])
  result <- as.data.frame(results(dds, contrast = c("group", "PIK", "WT")))
  result$gene <- rownames(result)
  write_tsv(result[order(result$padj, na.last = TRUE), ], file.path(out, "PIK_vs_WT.tsv"))
} else {
  if (nrow(samples) != 2L || !setequal(samples$group, c("control", "lesion"))) stop("Expected one matched lesion/control pair.")
  pseudo <- as.numeric(args[5])
  if (!is.finite(pseudo) || pseudo <= 0) stop("Choose a positive CPM pseudocount.")
  cpm <- sweep(counts, 2, colSums(counts), "/") * 1e6
  control <- cpm[, samples$group == "control"]
  lesion <- cpm[, samples$group == "lesion"]
  result <- data.frame(gene = rownames(cpm), control_CPM = control, lesion_CPM = lesion,
                       log2_lesion_over_control = log2((lesion + pseudo) / (control + pseudo)),
                       CPM_pseudocount = pseudo)
  write_tsv(result, file.path(out, "lesion_vs_control_descriptive.tsv"))
}
record_versions(out)
