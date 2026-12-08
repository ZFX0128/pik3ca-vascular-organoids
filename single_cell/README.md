# Single-cell RNA sequencing

This module processes organoid preparations and the human lesion–control pair in **separate runs**. The independent organoid preparation is the unit for genotype comparisons. The two human specimens came from one individual.

The marker function in `ec6_markers.R` and the composition analysis in `stromal_composition.R` come from archived study scripts. Portable command-line wrappers replace the original session-specific calls. The other scripts implement the manuscript methods from filtered count matrices and annotated objects. Exact library versions, stochastic settings, final cell annotations, subclustering resolutions and trajectory settings should be supplied from the original analysis to reproduce figure values. Use the archived annotated objects when available.

## Installation and inputs

Use R with Seurat (v5 recommended), SeuratObject, Matrix and Bioconductor packages. Install into a compatible R/Bioconductor environment. The study software versions were not available in the source script.

```r
install.packages(c("Seurat", "BiocManager"))
BiocManager::install(c("scDblFinder", "SingleCellExperiment", "BiocParallel", "DESeq2", "slingshot"))
```

Provide one filtered 10x Gene Expression matrix directory per independent library, with unnormalized UMI counts and human gene symbols in the second features column. The library manifest is tab-delimited. Resolve relative matrix paths from the manifest directory. The four organoid rows use the following schema.

```tsv
sample_id	group	matrix_dir
WT1	WT	matrices/WT1/filtered_feature_bc_matrix
WT2	WT	matrices/WT2/filtered_feature_bc_matrix
PIK1	PIK	matrices/PIK1/filtered_feature_bc_matrix
PIK2	PIK	matrices/PIK2/filtered_feature_bc_matrix
```

For the human run supply a separate manifest with one `control` and one `lesion` group. Use deidentified sample IDs. The paths and counts are supplied by the analyst. Run commands from the repository root.

## QC, broad annotation and subclustering

```sh
Rscript single_cell/prepare.R organoid organoid.tsv results/organoid 42
Rscript single_cell/prepare.R human human.tsv results/human 42
Rscript single_cell/states.R annotate results/organoid/broad.rds compartment organoid_compartments.tsv results/organoid/broad_annotated
```

For organoids, retain cells with at least 500 detected genes and mitochondrial counts below 25%. For human tissue, retain cells with at least 300 genes and mitochondrial counts at or below 30%. Call doublets with scDblFinder within each library, then merge singlets within the dataset. The script applies log-normalization at 10,000 counts/cell, 3,000 variance-stabilizing variable features, scaling, 30 principal components, graph clustering at resolution 0.4 and UMAP. The last argument controls the random seed (42 is an example). Outputs include per-cell QC decisions, sample attrition, the Seurat object, cell/cluster assignments and package versions.

Supply reviewed `cluster,label` or `cell_id,label` columns in a TSV when annotating. Keys must exactly cover the input clusters or cells. Broad markers reported for organoids include PECAM1/CDH5 (endothelial), COL1A1/PDGFRB (stromal), and MKI67/TOP2A (cycling). Inspect marker expression and use labels from the analysis record. Annotate human specimens within their own dataset. Use the same broad label for each compartment across samples.

```sh
Rscript single_cell/states.R recluster results/organoid/broad_annotated/annotated.rds Endothelial "$EC_RESOLUTION" "$SEED" results/organoid/ec
Rscript single_cell/states.R annotate results/organoid/ec/subclustered.rds state organoid_ec_states.tsv results/organoid/ec_annotated
```

Set `EC_RESOLUTION` and `SEED` from the analysis record. Repeat for stromal cells and human subclusters. State labels must refer to the clusters produced in that run. The study reported 11 endothelial and six stromal states in organoids, and eight endothelial and nine stromal states in human tissue. `fractions.tsv` uses each sample's retained cells at the current level as the denominator.

The archived stromal plotting script exports per-preparation percentages and the original six-state palette. It expects the specific stromal state names and sample IDs listed in the script, an annotated Seurat object, and the R packages ggplot2 and cowplot. The optional font argument defaults to Arial.

```sh
Rscript single_cell/stromal_composition.R results/organoid/stroma_annotated/annotated.rds results/organoid/stromal_composition
```

## Preparation-level pseudobulk

```sh
Rscript single_cell/pseudobulk.R organoid results/organoid/broad_annotated/annotated.rds Endothelial results/organoid/pb_ec
Rscript single_cell/pseudobulk.R human results/human/broad_annotated/annotated.rds Endothelial results/human/pb_ec 1
```

The script sums integer counts over cells from one compartment in each preparation. It records sample labels, contributing cells, library totals and the aggregated count matrix. Organoid analysis uses DESeq2 with genotype as the explanatory variable and returns H1047R relative to WT. This model is documented for endothelium. Applying it to stromal cells is a reconstruction. For the single human pair, output includes counts per million (CPM) for both specimens and a descriptive log2 lesion/control ratio. The final argument selects a pseudocount in CPM units (1 is an example). Verify the historical normalization and offset before comparing numerical fold changes.

## State signatures and pseudotime

```sh
Rscript single_cell/ec6_markers.R results/organoid/ec_annotated/annotated.rds results/organoid/markers results/organoid/broad_annotated/annotated.rds
Rscript single_cell/trajectory.R results/organoid/ec_annotated/annotated.rds selected_states.tsv "$REDUCTION" "$N_DIMS" "$ROOT_STATE" results/organoid/trajectory
```

The recovered marker function expects 11 endothelial states, preparation IDs WT1, WT2, PIK1 and PIK2, and six literal target labels: Venous-like, Transitional, Venous-like remodeling, PTGDS/REN-high, Microvascular-like and Angiogenic/activated. It ranks marker specificity against the strongest alternative state and checks enrichment across evaluable preparations. It exports the selected markers (up to 15 per state), eligible candidates and state-by-preparation counts. The optional broad object identifies expression of selected genes in stromal cells labeled `Stromal`. The wrapper also accepts the original `sample`, `EC_state_plot` and `broad_celltype` metadata fields.

For Slingshot, provide the six labels in a TSV with a `state` header, the name of a stored reduction, dimensionality and starting state based on the analysis record. The reconstructed script fits lineages in that supplied embedding and writes cell-level pseudotimes, curve weights and state order per lineage. Pseudotime estimates an ordering of transcriptional states.

## Ligand–receptor analysis

See [COMMUNICATION.md](COMMUNICATION.md) for CellChat inputs, per-preparation pathway summaries and direction-specific cross-system overlap.
