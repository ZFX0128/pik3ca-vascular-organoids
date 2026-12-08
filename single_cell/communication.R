# Sample-resolved CellChat inference and cross-system summaries.
options(stringsAsFactors = FALSE)
args <- commandArgs(trailingOnly = TRUE)
save_tsv <- function(x, folder, name) {
  write.table(x, file.path(folder, name), sep = "\t", row.names = FALSE, quote = FALSE, na = "NA")
}
ensure_out <- function(folder) {
  if (!dir.exists(folder) && !dir.create(folder, recursive = TRUE)) stop("Could not create ", folder)
}
get_rna <- function(object) {
  assay <- object[["RNA"]]
  if (inherits(assay, "Assay5")) {
    layers <- SeuratObject::Layers(assay, search = "^data($|[.])")
    if (!length(layers)) stop("Missing log-normalized RNA layers.")
    if (length(layers) > 1) {
      assay <- SeuratObject::JoinLayers(assay, layers = "^data($|[.])", new = "data")
      layers <- "data"
    }
    return(SeuratObject::LayerData(assay, layer = layers[1]))
  }
  SeuratObject::GetAssayData(object, assay = "RNA", slot = "data")
}
read_part <- function(path, sample, role, min_cells) {
  object <- readRDS(path)
  meta <- object[[]]
  if (!all(c("sample_id", "group", "compartment", "state") %in% names(meta))) stop("Missing annotations in ", path)
  ids <- which(meta$sample_id == sample)
  if (!length(ids)) stop("Sample missing in ", role, " object: ", sample)
  part <- meta[ids, c("state", "group", "compartment"), drop = FALSE]
  if (anyNA(part) || any(!nzchar(as.character(part$state))) || length(unique(part$compartment)) != 1L ||
      length(unique(part$group)) != 1L) stop("Incomplete or mixed state annotations in ", role)
  aliases <- if (role == "endothelial") c("ec", "endothelial") else c("stroma", "stromal")
  if (!tolower(as.character(part$compartment[1])) %in% aliases) stop("Object compartment does not match its ", role, " input.")
  freq <- as.data.frame(table(as.character(part$state)), stringsAsFactors = FALSE)
  names(freq) <- c("state", "n_cells")
  freq$role <- role
  freq$eligible <- freq$n_cells >= min_cells
  keep <- rownames(part)[part$state %in% freq$state[freq$eligible]]
  if (!length(keep)) stop("No eligible ", role, " states in ", sample)
  expr <- get_rna(object)
  if (!all(keep %in% colnames(expr))) stop("Missing cells in RNA data for ", role)
  list(expr = expr[, keep, drop = FALSE], state = as.character(part[keep, "state"]),
       freq = freq, group = as.character(part$group[1]))
}
run_infer <- function(a) {
  if (length(a) != 11L) stop("Usage: communication.R infer ec.rds stroma.rds sample_id out_dir min_cells alpha nboot seed human_all|database.rds triMean|median")
  integer_args <- as.numeric(a[c(6, 8, 9)])
  if (any(!is.finite(integer_args)) || any(integer_args != trunc(integer_args) | integer_args < 1 | integer_args > .Machine$integer.max)) stop("Counts and seed must be positive integers.")
  min_cells <- as.integer(integer_args[1])
  nboot <- as.integer(integer_args[2])
  seed <- as.integer(integer_args[3])
  alpha <- as.numeric(a[7])
  if (!is.finite(alpha) || alpha <= 0 || alpha > 1) stop("Invalid permutation P-value cutoff.")
  method <- match.arg(a[11], c("triMean", "median"))
  ec <- read_part(a[2], a[4], "endothelial", min_cells)
  st <- read_part(a[3], a[4], "stromal", min_cells)
  if (ec$group != st$group || anyDuplicated(c(colnames(ec$expr), colnames(st$expr)))) stop("Check sample assignments and overlapping cell IDs.")
  if (!setequal(rownames(ec$expr), rownames(st$expr))) stop("Compartments must have the same RNA features.")
  db <- if (a[10] == "human_all") CellChat::CellChatDB.human else readRDS(a[10])
  if (!all(c("interaction_name", "pathway_name", "ligand", "receptor") %in% names(db$interaction))) stop("Invalid CellChat database.")
  features <- intersect(rownames(ec$expr), unique(c(db$interaction$ligand, db$interaction$receptor)))
  if (!length(features)) stop("No database ligands or receptors matched the RNA features. Check human gene symbols.")
  expr <- cbind(ec$expr, st$expr[rownames(ec$expr), , drop = FALSE])
  state <- c(ec$state, st$state)
  role <- rep(c("endothelial", "stromal"), c(ncol(ec$expr), ncol(st$expr)))
  freq <- rbind(ec$freq, st$freq)
  freq$cluster_id <- sprintf("c%03d", seq_len(nrow(freq)))
  row_map <- merge(data.frame(row = seq_along(role), role = role, state = state), freq, by = c("role", "state"))
  row_map <- row_map[order(row_map$row), ]
  stopifnot(nrow(row_map) == ncol(expr))
  meta <- data.frame(label = row_map$cluster_id, samples = a[4], row.names = colnames(expr))
  cc <- CellChat::createCellChat(object = expr, meta = meta, group.by = "label")
  cc@DB <- db
  cc <- CellChat::subsetData(cc)
  cc <- CellChat::identifyOverExpressedGenes(cc)
  cc <- CellChat::identifyOverExpressedInteractions(cc)
  if (!nrow(cc@LR$LRsig)) stop("No candidate interactions after overexpression filtering.")
  cc <- CellChat::computeCommunProb(cc, type = method, raw.use = TRUE, population.size = FALSE,
                                    nboot = nboot, seed.use = seed)
  prob <- cc@net$prob
  pval <- cc@net$pval
  if (!identical(dim(prob), dim(pval)) || any(vapply(dimnames(prob), is.null, logical(1)))) stop("Incomplete CellChat arrays.")
  hit <- which(prob > 0 & pval < alpha, arr.ind = TRUE)
  labels <- dimnames(prob)
  src <- match(labels[[1]][hit[, 1]], freq$cluster_id)
  tgt <- match(labels[[2]][hit[, 2]], freq$cluster_id)
  lr <- labels[[3]][hit[, 3]]
  db_rows <- match(lr, db$interaction$interaction_name)
  if (anyNA(c(src, tgt, db_rows))) stop("Unknown state or interaction in inferred network.")
  edges <- data.frame(source_role = freq$role[src], source_state = freq$state[src],
                      target_role = freq$role[tgt], target_state = freq$state[tgt],
                      interaction = lr, ligand = db$interaction$ligand[db_rows],
                      receptor = db$interaction$receptor[db_rows], pathway = db$interaction$pathway_name[db_rows],
                      probability = prob[hit], permutation_p = pval[hit])
  edges <- edges[edges$source_role != edges$target_role, , drop = FALSE]
  out <- a[5]
  ensure_out(out)
  db_id <- if (a[10] == "human_all") "CellChatDB.human (full)" else unname(tools::md5sum(a[10]))
  cfg <- data.frame(sample_id = a[4], group = ec$group, database = db_id,
                    CellChat = as.character(utils::packageVersion("CellChat")), min_cells = min_cells,
                    alpha = alpha, nboot = nboot, seed = seed, estimator = method)
  save_tsv(cfg, out, "inference.tsv")
  save_tsv(freq, out, "states.tsv")
  save_tsv(edges, out, "lr_edges.tsv")
  cols <- c("source_role", "source_state", "target_role", "target_state", "pathway")
  pathways <- edges[FALSE, cols]
  pathways$strength <- numeric()
  if (nrow(edges)) {
    pathways <- aggregate(edges["probability"], edges[cols], sum)
    names(pathways)[ncol(pathways)] <- "strength"
  }
  save_tsv(pathways, out, "pathways.tsv")
  writeLines(capture.output(sessionInfo()), file.path(out, "sessionInfo.txt"))
}
read_run <- function(folder) {
  read_tab <- function(n) read.delim(file.path(folder, n), na.strings = "", check.names = FALSE, stringsAsFactors = FALSE)
  list(config = read_tab("inference.tsv"), states = read_tab("states.tsv"),
       paths = read_tab("pathways.tsv"), edges = read_tab("lr_edges.tsv"))
}
run_summary <- function(a) {
  if (length(a) != 6L) stop("Usage: communication.R summarize mutant1_dir mutant2_dir lesion_dir union|intersection out_dir")
  pooling <- match.arg(a[5], c("union", "intersection"))
  runs <- lapply(a[2:4], read_run)
  cfg <- do.call(rbind, lapply(runs, "[[", "config"))
  if (!identical(as.character(cfg$group), c("PIK","PIK","lesion")) || anyDuplicated(cfg$sample_id)) stop("Supply two distinct mutant organoid samples followed by one lesion.")
  match_cols <- c("database","CellChat","min_cells","alpha","nboot","estimator")
  if (nrow(unique(cfg[match_cols])) != 1L) stop("Use matched database, version and inference settings.")
  state_keys <- c("source_role", "source_state", "target_role", "target_state")
  pair_totals <- function(run) {
    s <- run$states[run$states$eligible, c("role","state")]
    pairs <- merge(s, s, by = NULL, suffixes = c(".src",".tgt"))
    names(pairs) <- state_keys
    pairs <- pairs[pairs$source_role != pairs$target_role, , drop = FALSE]
    for_sum <- run$paths
    pairs$strength <- numeric(nrow(pairs))
    if (nrow(for_sum)) {
      totals <- aggregate(for_sum["strength"], for_sum[state_keys], sum)
      pairs <- merge(pairs[state_keys], totals, by = state_keys, all.x = TRUE)
      pairs$strength[is.na(pairs$strength)] <- 0
    }
    pairs
  }
  totals <- merge(pair_totals(runs[[1]]), pair_totals(runs[[2]]), by = state_keys,
                  all = TRUE, suffixes = c("_prep1", "_prep2"))
  totals$mean_strength <- (totals$strength_prep1 + totals$strength_prep2) / 2
  totals$prep1 <- cfg$sample_id[1]
  totals$prep2 <- cfg$sample_id[2]
  # State labels differ between systems; compare the directional ligand/receptor identities.
  lr_cols <- c("source_role","target_role","ligand","receptor")
  detected <- lapply(runs, function(x) unique(x$edges[lr_cols]))
  mut <- if (pooling == "union") unique(rbind(detected[[1]], detected[[2]])) else merge(detected[[1]], detected[[2]], by = lr_cols)
  shared <- merge(mut, detected[[3]], by = lr_cols)
  out <- a[6]
  ensure_out(out)
  save_tsv(totals, out, "mutant_mean_pathway_strength.tsv")
  save_tsv(shared, out, "shared_directional_lr.tsv")
  save_tsv(data.frame(pooling = pooling, prep1 = cfg$sample_id[1], prep2 = cfg$sample_id[2],
                      lesion = cfg$sample_id[3]), out, "summary_settings.tsv")
}
if (length(args) && args[1] == "infer") {
  run_infer(args)
} else if (length(args) && args[1] == "summarize") {
  run_summary(args)
} else stop("Choose infer or summarize; see COMMUNICATION.md.")
