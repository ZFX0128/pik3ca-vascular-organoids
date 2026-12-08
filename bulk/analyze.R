#!/usr/bin/env Rscript
# Stage-specific genotype contrasts and signed-Wald pre-ranked enrichment.
suppressPackageStartupMessages(library(DESeq2))
suppressPackageStartupMessages(library(fgsea))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4L || length(args) > 5L) {
  stop("Usage: Rscript analyze.R COUNTS.tsv SAMPLES.tsv OUTPUT_DIR SETS.gmt [D5,D10,D21]")
}
counts_path <- args[[1]]
manifest_path <- args[[2]]
out <- args[[3]]
gmt <- args[[4]]
read_tsv <- function(path) {
  read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, colClasses = "character",
             quote = "", comment.char = "", na.strings = c("", "NA"))
}
write_tsv <- function(x, path) {
  write.table(x, path, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
}
meta <- read_tsv(manifest_path)
raw <- read_tsv(counts_path)
if (!all(c("sample", "stage", "genotype") %in% names(meta)) ||
    anyNA(meta[, c("sample", "stage", "genotype")]) ||
    anyDuplicated(meta$sample) || !nrow(meta) || !all(meta$genotype %in% c("WT", "PIK"))) {
  stop("Supply unique samples, an explicit stage and genotype WT or PIK")
}
stages <- if (length(args) == 5L) strsplit(args[[5]], ",", fixed = TRUE)[[1]] else unique(meta$stage)
if (!length(stages) || !all(stages %in% meta$stage) || anyDuplicated(stages) ||
    any(!grepl("^[A-Za-z0-9][A-Za-z0-9_.-]*$", stages))) stop("Invalid stage list")
if (!all(c("Geneid", "symbol", meta$sample) %in% names(raw)) || anyDuplicated(names(raw)) ||
    !nrow(raw) || anyNA(raw$Geneid) || anyDuplicated(raw$Geneid)) {
  stop("Counts require unique Geneid, symbol and all manifest sample IDs as exact column names")
}
count_matrix <- as.matrix(raw[, meta$sample, drop = FALSE])
suppressWarnings(storage.mode(count_matrix) <- "double")
if (any(!is.finite(count_matrix)) || any(count_matrix < 0 | count_matrix != floor(count_matrix)) ||
    any(count_matrix > .Machine$integer.max)) stop("Counts must be nonnegative, unnormalized integers")
storage.mode(count_matrix) <- "integer"
rownames(count_matrix) <- raw$Geneid
symbols <- setNames(trimws(raw$symbol), raw$Geneid)

# Refuse repeated GMT names before parsing so definitions cannot silently merge.
gmt_lines <- readLines(gmt, warn = FALSE)
gmt_fields <- strsplit(gmt_lines, "\t", fixed = TRUE)
if (!length(gmt_fields) || any(lengths(gmt_fields) < 3L)) stop("Invalid GMT")
set_names <- vapply(gmt_fields, `[[`, character(1), 1L)
if (any(!nzchar(set_names)) || anyDuplicated(set_names)) stop("Empty or duplicate GMT name")
pathways <- setNames(lapply(gmt_fields, function(x) unique(x[-c(1L, 2L)])), set_names)
if (file.exists(out)) stop("Choose a new output directory: ", out)
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)

run <- function() {
  tmp <- tempfile(pattern = ".bulk-analysis-", tmpdir = dirname(out))
  if (!dir.create(tmp)) stop("Cannot create staging directory")
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  set.seed(2026)
  for (stage in stages) {
    m <- meta[meta$stage == stage, , drop = FALSE]
    m$genotype <- factor(m$genotype, levels = c("WT", "PIK"))
    if (any(table(m$genotype) < 2L)) stop("At least two libraries per genotype required: ", stage)
    rownames(m) <- m$sample
    block <- count_matrix[, m$sample, drop = FALSE]
    keep <- rowSums(block >= 10L) >= 3L
    if (!any(keep)) stop("No genes passed the count filter at ", stage)
    dds <- DESeqDataSetFromMatrix(block[keep, , drop = FALSE], m, design = ~ genotype)
    dds <- DESeq(dds, quiet = TRUE)
    res <- as.data.frame(results(dds, contrast = c("genotype", "PIK", "WT"),
                                 independentFiltering = FALSE))
    res$Geneid <- rownames(res)
    res$symbol <- unname(symbols[res$Geneid])
    norm <- counts(dds, normalized = TRUE)[res$Geneid, , drop = FALSE]
    res$mean_normalized_WT <- rowMeans(norm[, m$genotype == "WT", drop = FALSE])
    res$mean_normalized_PIK <- rowMeans(norm[, m$genotype == "PIK", drop = FALSE])
    res$log2_ratio_of_means <- log2((res$mean_normalized_PIK + 1) / (res$mean_normalized_WT + 1))
    folder <- file.path(tmp, stage)
    dir.create(folder)
    write_tsv(res[, c("Geneid", "symbol", setdiff(names(res), c("Geneid", "symbol")))],
              file.path(folder, "differential_expression.tsv"))
    write_tsv(data.frame(sample = m$sample, genotype = m$genotype, size_factor = sizeFactors(dds)),
              file.path(folder, "size_factors.tsv"))

    ranks <- res[!is.na(res$symbol) & nzchar(res$symbol) &
                 is.finite(res$stat) & is.finite(res$pvalue), , drop = FALSE]
    ranks <- ranks[order(-ranks$baseMean, ranks$Geneid), , drop = FALSE]
    ranks <- ranks[!duplicated(ranks$symbol), , drop = FALSE]
    ordered <- sort(setNames(ranks$stat, ranks$symbol), decreasing = TRUE)
    if (!length(ordered)) stop("No eligible gene symbols for enrichment at ", stage)
    write_tsv(data.frame(symbol = names(ordered), stat = unname(ordered)),
              file.path(folder, "wald_ranks.tsv"))
    sizes <- vapply(pathways, function(p) length(intersect(p, names(ordered))), integer(1))
    if (!any(sizes >= 15L & sizes <= 500L)) stop("No eligible gene sets at ", stage,
                                                ". Check GMT and gene symbol namespace")
    fg <- as.data.frame(fgseaMultilevel(pathways = pathways, stats = ordered,
                                        minSize = 15, maxSize = 500, nproc = 1))
    fg$leadingEdge <- vapply(fg$leadingEdge, paste, collapse = ",", FUN.VALUE = character(1))
    write_tsv(fg[order(fg$padj, fg$pathway), ], file.path(folder, "enrichment.tsv"))
  }
  write_tsv(data.frame(role = c("counts", "manifest", "gene_sets"),
                       file = basename(c(counts_path, manifest_path, gmt)),
                       md5 = unname(tools::md5sum(c(counts_path, manifest_path, gmt)))),
            file.path(tmp, "inputs.tsv"))
  writeLines(c(paste("Stages:", paste(stages, collapse = ",")), "Seed: 2026", capture.output(sessionInfo())),
             file.path(tmp, "session.txt"))
  if (file.exists(out) || !file.rename(tmp, out)) stop("Could not finalize output")
}
run()
