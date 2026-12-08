# Process organoids and patient tissue in separate runs.
script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(normalizePath(script)), "common.R"))
suppressPackageStartupMessages(library(scDblFinder))
suppressPackageStartupMessages(library(SingleCellExperiment))
args <- commandArgs(TRUE)
if (length(args) != 4L) stop("Usage: Rscript prepare.R organoid|human libraries.tsv out_dir seed")
mode <- match.arg(args[1], c("organoid", "human"))
manifest_path <- normalizePath(args[2])
meta <- read_tsv(manifest_path, c("sample_id", "group", "matrix_dir"))
if (anyDuplicated(meta$sample_id) || any(grepl(":", meta$sample_id, fixed = TRUE))) {
  stop("Use one unique, colon-free preparation ID per independently processed library.")
}
expected <- if (mode == "organoid") c("WT", "PIK") else c("control", "lesion")
if (!setequal(meta$group, expected)) stop("Expected groups: ", paste(expected, collapse = ", "))
out <- out_dir(args[3])
seed <- as.integer(args[4])
if (is.na(seed) || seed < 1) stop("Pass a positive integer seed.")
objects <- list()
summary_rows <- list()
for (i in seq_len(nrow(meta))) {
  id <- meta$sample_id[i]
  matrix_dir <- meta$matrix_dir[i]
  if (!grepl("^/", matrix_dir)) matrix_dir <- file.path(dirname(manifest_path), matrix_dir)
  raw <- Read10X(matrix_dir, gene.column = 2, unique.features = TRUE)
  if (is.list(raw)) {
    if (is.null(raw[["Gene Expression"]])) stop("Missing Gene Expression matrix for ", id)
    raw <- raw[["Gene Expression"]]
  }
  if (!any(grepl("^MT-", rownames(raw)))) stop("Expected human gene symbols including MT- genes: ", id)
  colnames(raw) <- paste(id, colnames(raw), sep = ":")
  depth <- Matrix::colSums(raw)
  genes <- Matrix::colSums(raw > 0)
  mito <- 100 * Matrix::colSums(raw[grepl("^MT-", rownames(raw)), , drop = FALSE]) / pmax(depth, 1)
  keep <- if (mode == "organoid") genes >= 500 & mito < 25 else genes >= 300 & mito <= 30
  if (!any(keep)) stop("No cells meet QC for ", id)
  sce <- SingleCellExperiment(assays = list(counts = raw[, keep, drop = FALSE]))
  # Supply the seed to the serial BiocParallel backend used by scDblFinder.
  set.seed(seed)
  sce <- scDblFinder(sce, BPPARAM = BiocParallel::SerialParam(RNGseed = seed))
  doublet_call <- rep(NA_character_, ncol(raw))
  doublet_call[match(colnames(sce), colnames(raw))] <- as.character(sce$scDblFinder.class)
  singlet <- keep & !is.na(doublet_call) & doublet_call == "singlet"
  if (!any(singlet)) stop("No singlets for ", id)
  qc <- data.frame(cell_id = colnames(raw), sample_id = id, detected_genes = genes,
                   umi_counts = depth, mitochondrial_pct = mito, passed_qc = keep,
                   doublet_call = doublet_call, retained = singlet)
  write_tsv(qc, file.path(out, sprintf("library_%03d_qc.tsv", i)))
  object <- CreateSeuratObject(raw[, singlet, drop = FALSE], project = id)
  object$sample_id <- id
  object$group <- meta$group[i]
  object$mitochondrial_pct <- unname(mito[singlet])
  objects[[i]] <- object
  summary_rows[[i]] <- data.frame(library_index = i, sample_id = id, group = meta$group[i],
                                  input = length(keep), pass_qc = sum(keep), singlets = sum(singlet))
}
object <- merge(objects[[1]], y = objects[-1], merge.data = FALSE)
if (inherits(object[["RNA"]], "Assay5")) object[["RNA"]] <- SeuratObject::JoinLayers(object[["RNA"]])
object <- fit_clusters(object, resolution = 0.4, seed = seed)
saveRDS(object, file.path(out, "broad.rds"))
write_tsv(do.call(rbind, summary_rows), file.path(out, "sample_qc.tsv"))
write_tsv(data.frame(cell_id = colnames(object), sample_id = object$sample_id,
                     cluster = as.character(Idents(object))), file.path(out, "clusters.tsv"))
record_versions(out)
