# Recovered study function with a portable command-line wrapper.
suppressPackageStartupMessages(library(Seurat))
export_ec6_markers <- function(ec, out_dir, broad = NULL) {
  targets <- c("Venous-like", "Transitional", "Venous-like remodeling",
               "PTGDS/REN-high", "Microvascular-like", "Angiogenic/activated")
  samples <- c("WT1", "WT2", "PIK1", "PIK2")
  meta <- ec[[]]
  stopifnot(all(c("EC_state_plot", "sample") %in% names(meta)))
  state <- as.character(meta$EC_state_plot)
  sample_id <- as.character(meta$sample)
  if (anyNA(state) || length(unique(state)) != 11 || !all(targets %in% state))
    stop("Check the 11 saved state labels: ", paste(sort(unique(state)), collapse = " | "))
  stopifnot(setequal(sample_id, samples))

  raw_counts <- function(object) {
    assay <- object[["RNA"]]
    if (inherits(assay, "Assay5")) {
      layers <- SeuratObject::Layers(assay, search = "^counts($|[.])")
      if (!length(layers)) stop("RNA raw counts are missing.")
      if (length(layers) > 1L) {
        assay <- SeuratObject::JoinLayers(assay, layers = "^counts($|[.])", new = "counts")
        layers <- "counts"
      }
      return(SeuratObject::LayerData(assay, layer = layers[[1]]))
    }
    SeuratObject::GetAssayData(object, assay = "RNA", slot = "counts")
  }
  normalise <- function(counts, lib_size) {
    if (any(lib_size <= 0)) stop("Found a cell with zero RNA library size.")
    ans <- counts %*% Matrix::Diagonal(x = 10000 / lib_size)
    dimnames(ans) <- dimnames(counts)
    ans
  }

  counts <- raw_counts(ec)
  if (!setequal(colnames(counts), rownames(meta))) stop("RNA cells and EC metadata differ.")
  counts <- counts[, rownames(meta), drop = FALSE]
  lib <- Matrix::colSums(counts)
  # Remove technical families before ranking. Keep the complete library sizes for normalisation.
  technical <- grepl("^(MT-|RP[SL][0-9]|RPLP[0-9])", rownames(counts))
  keep <- !technical & Matrix::rowSums(counts > 0) >= 5
  counts <- counts[keep, , drop = FALSE]
  expr <- normalise(counts, lib)
  states <- sort(unique(state))
  design <- Matrix::sparseMatrix(i = seq_along(state), j = match(state, states),
                                  x = 1, dims = c(length(state), length(states)))
  means_by_state <- function(m) {
    result <- sweep(as.matrix(m %*% design), 2, Matrix::colSums(design), "/")
    dimnames(result) <- list(rownames(m), states)
    result
  }
  avg <- means_by_state(expr)
  det <- means_by_state(counts > 0)
  n_cells <- table(factor(state, levels = targets), factor(sample_id, levels = samples))

  rank_state <- function(target) {
    peers <- setdiff(states, target)
    other <- avg[, peers, drop = FALSE]
    strongest <- apply(other, 1, max)
    # Equal weight for the ten other states. 0.1 is a stabiliser on the linear CP10K scale.
    log_ratio <- function(a, b) log2((a + 0.1) / (b + 0.1))
    by_sample <- matrix(NA_real_, nrow(avg), length(samples),
                        dimnames = list(rownames(avg), samples))
    for (s in samples) {
      a <- which(sample_id == s & state == target)
      b <- which(sample_id == s & state != target)
      if (min(length(a), length(b)) >= 20L) {
        by_sample[, s] <- log_ratio(Matrix::rowMeans(expr[, a, drop = FALSE]),
                                     Matrix::rowMeans(expr[, b, drop = FALSE]))
      }
    }
    df <- data.frame(state = target, gene = rownames(avg),
                     detected_fraction = det[, target], mean_CP10K = avg[, target],
                     log2FC_vs_other_states = log_ratio(avg[, target], rowMeans(other)),
                     log2FC_vs_next_state = log_ratio(avg[, target], strongest),
                     n_samples_evaluable = rowSums(!is.na(by_sample)),
                     n_samples_positive = rowSums(by_sample > 0, na.rm = TRUE),
                     row.names = NULL)
    colnames(by_sample) <- paste0("log2FC_", samples)
    df <- cbind(df, by_sample)
    df <- df[df$detected_fraction >= 0.20 & df$log2FC_vs_other_states >= 0.5, ]
    df <- df[order(-df$log2FC_vs_next_state, -df$log2FC_vs_other_states, df$gene), ]
    df$core <- rep(FALSE, nrow(df))
    good <- which(df$log2FC_vs_next_state > 0 & df$n_samples_evaluable >= 2 &
                    df$n_samples_positive == df$n_samples_evaluable)
    df$core[head(good, 15)] <- TRUE
    df
  }
  results <- do.call(rbind, lapply(targets, rank_state))
  core <- results[results$core, , drop = FALSE]

  # The broad object is optional. Flag stromal expression without changing the EC-derived list.
  if (!is.null(broad) && nrow(core)) {
    bm <- broad[[]]
    if (!"broad_celltype" %in% names(bm)) stop("broad has no broad_celltype column.")
    bc <- raw_counts(broad)
    cells <- intersect(colnames(bc), rownames(bm)[which(bm$broad_celltype == "Stromal")])
    genes <- intersect(unique(core$gene), rownames(bc))
    core$stromal_mean_CP10K <- NA_real_
    if (length(cells) && length(genes)) {
      broad_lib <- Matrix::colSums(bc)[match(cells, colnames(bc))]
      v <- Matrix::rowMeans(normalise(bc[genes, cells, drop = FALSE], broad_lib))
      core$stromal_mean_CP10K <- unname(v[core$gene])
    }
    core$stromal_at_least_target_EC <- core$stromal_mean_CP10K >= core$mean_CP10K
  }

  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  output <- function(x, name) utils::write.csv(x, file.path(out_dir, name), row.names = FALSE)
  output(core, "EC6_core_markers_for_bulk.csv")
  output(results, "EC6_marker_candidates.csv")
  summary <- data.frame(state = targets, n_core = as.integer(table(factor(core$state, targets))),
                        as.data.frame.matrix(n_cells), row.names = NULL)
  output(summary, "EC6_marker_summary.csv")
  print(summary, row.names = FALSE)
  message("Output: ", normalizePath(out_dir))
  invisible(summary)
}

if (sys.nframe() == 0L) {
  args <- commandArgs(trailingOnly = TRUE)
  if (!length(args) %in% 2:3) stop("Usage: Rscript ec6_markers.R ec.rds out_dir [broad.rds]")
  ec <- readRDS(args[1])
  if (!"EC_state_plot" %in% names(ec[[]]) && "state" %in% names(ec[[]])) ec$EC_state_plot <- ec$state
  if (!"sample" %in% names(ec[[]]) && "sample_id" %in% names(ec[[]])) ec$sample <- ec$sample_id
  broad <- if (length(args) == 3) readRDS(args[3]) else NULL
  if (!is.null(broad) && !"broad_celltype" %in% names(broad[[]]) && "compartment" %in% names(broad[[]])) broad$broad_celltype <- broad$compartment
  export_ec6_markers(ec, args[2], broad)
}
