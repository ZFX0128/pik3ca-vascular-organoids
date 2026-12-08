suppressPackageStartupMessages(library(Seurat))

read_tsv <- function(path, columns) {
  tbl <- read.delim(path, colClasses = "character", check.names = FALSE,
                    stringsAsFactors = FALSE, na.strings = c("", "NA"))
  if (!all(columns %in% names(tbl)) || !nrow(tbl)) stop("Missing columns or rows in ", path)
  if (anyNA(tbl[, columns, drop = FALSE])) stop("Missing values in ", path)
  tbl
}
write_tsv <- function(x, path) {
  write.table(x, path, row.names = FALSE, sep = "\t", quote = FALSE, na = "NA")
}
out_dir <- function(path) {
  if (!dir.exists(path) && !dir.create(path, recursive = TRUE)) stop("Cannot create ", path)
  path
}
record_versions <- function(path) {
  writeLines(capture.output(sessionInfo()), file.path(path, "sessionInfo.txt"))
}
fit_clusters <- function(object, resolution, seed) {
  object <- NormalizeData(object, normalization.method = "LogNormalize", scale.factor = 10000)
  object <- FindVariableFeatures(object, selection.method = "vst", nfeatures = 3000)
  if (min(ncol(object), length(VariableFeatures(object))) <= 30) {
    stop("Thirty PCs require more than 30 cells and variable features.")
  }
  object <- ScaleData(object, features = VariableFeatures(object))
  object <- RunPCA(object, npcs = 30, seed.use = seed)
  object <- FindNeighbors(object, dims = 1:30)
  object <- FindClusters(object, resolution = resolution, random.seed = seed)
  RunUMAP(object, dims = 1:30, seed.use = seed)
}
counts_layer <- function(object) {
  assay <- object[["RNA"]]
  if (!inherits(assay, "Assay5")) return(GetAssayData(object, assay = "RNA", slot = "counts"))
  layers <- SeuratObject::Layers(assay, search = "^counts($|[.])")
  if (!length(layers)) stop("Missing raw counts.")
  if (length(layers) > 1L) {
    assay <- SeuratObject::JoinLayers(assay, layers = "^counts($|[.])", new = "counts")
    layers <- "counts"
  }
  SeuratObject::LayerData(assay, layer = layers[[1L]])
}
