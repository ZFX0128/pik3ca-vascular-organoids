script <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1L])
source(file.path(dirname(normalizePath(script)), "common.R"))
args <- commandArgs(TRUE)
if (length(args) < 1L) stop("Use annotate or recluster; see README.md.")
action <- match.arg(args[1], c("annotate", "recluster"))
if (action == "annotate") {
  if (length(args) != 5L) stop("Usage: states.R annotate in.rds compartment|state labels.tsv out_dir")
  obj <- readRDS(args[2])
  field <- match.arg(args[3], c("compartment", "state"))
  if (!"sample_id" %in% names(obj[[]])) stop("Missing preparation IDs.")
  if (field == "state" && (!"compartment" %in% names(obj[[]]) ||
      anyNA(obj$compartment) || length(unique(obj$compartment)) != 1L)) {
    stop("Annotate states within a single previously assigned compartment.")
  }
  tbl <- read_tsv(args[4], "label")
  if (all(c("cell_id", "cluster") %in% names(tbl))) stop("Specify one annotation key.")
  if ("cell_id" %in% names(tbl)) {
    key <- tbl$cell_id
    lookup <- colnames(obj)
  } else if ("cluster" %in% names(tbl)) {
    key <- tbl$cluster
    lookup <- as.character(obj$seurat_clusters)
  } else stop("Expected cell_id or cluster plus label.")
  if (anyNA(key) || anyDuplicated(key) || !setequal(key, lookup)) stop("Annotation keys do not match input.")
  obj[[field]] <- unname(tbl$label[match(lookup, key)])
  meta <- obj[[]]
  out <- out_dir(args[5])
  freq <- as.data.frame(table(sample_id = meta$sample_id, label = meta[[field]]))
  freq$fraction <- freq$Freq / ave(freq$Freq, freq$sample_id, FUN = sum)
  write_tsv(freq, file.path(out, "fractions.tsv"))
  write_tsv(data.frame(cell_id = rownames(meta), meta[, intersect(c("sample_id", "group", "compartment", "state"), names(meta)), drop = FALSE]), file.path(out, "annotations.tsv"))
  saveRDS(obj, file.path(out, "annotated.rds"))
} else {
  if (length(args) != 6L) stop("Usage: states.R recluster broad_annotated.rds compartment resolution seed out_dir")
  obj <- readRDS(args[2])
  if (!"compartment" %in% names(obj[[]])) stop("Broad annotation required.")
  ids <- colnames(obj)[which(obj$compartment == args[3])]
  if (!length(ids)) stop("No cells with compartment ", args[3])
  res <- as.numeric(args[4])
  seed <- as.integer(args[5])
  if (!is.finite(res) || res <= 0 || is.na(seed) || seed < 1) stop("Invalid resolution or seed.")
  out <- out_dir(args[6])
  obj <- fit_clusters(subset(obj, cells = ids), res, seed)
  write_tsv(data.frame(cell_id = colnames(obj), sample_id = obj$sample_id,
                       cluster = as.character(Idents(obj))), file.path(out, "clusters.tsv"))
  saveRDS(obj, file.path(out, "subclustered.rds"))
}
record_versions(out)
