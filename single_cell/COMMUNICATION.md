# Endothelial–stromal communication

`communication.R` reconstructs the CellChat analysis described in the manuscript. The inference step requires SeuratObject and CellChat (v2 API, human ligand–receptor database). The summary step uses base R. Run the same CellChat release and database for all samples. [CellChat software and tutorials](https://github.com/jinworks/CellChat)

## Inputs

Use two annotated Seurat RDS files per system, one for endothelial cells and one for stromal cells. Each must contain the full set of RNA features as human gene symbols and log-normalized RNA data. The helper matches features by name and selects cells from the requested sample. Metadata columns are `sample_id`, `group`, `compartment` and `state`. Each RDS must represent one compartment in the requested sample. Accepted compartment labels are endothelial or EC, and stromal or stroma, ignoring case. Supply `PIK` for mutant organoid groups and `lesion` for the patient lesion. Preserve the same organoid state labels across preparations. Human state names can differ.

Run from the repository root after replacing the environment variables below with the selected settings and sample ID. `DB` accepts a saved, species-matched CellChat database RDS or `human_all` for the full installed human database. `ESTIMATOR` accepts `triMean` or `median`. Confirm the reference database or subset, estimator, minimum cell count per state, permutation cutoff, bootstrap count, seed, and the cross-preparation rule against the study records. These settings can change the number of shared interactions. The implementation uses unprojected normalized expression, disables population-size weighting, and uses the installed package's defaults for overexpression screening.

```sh
for sample in PIK1 PIK2; do
  Rscript single_cell/communication.R infer organoid/ec/annotated.rds organoid/stroma/annotated.rds \
    "$sample" "communication/$sample" "$MIN_CELLS" "$ALPHA" "$NBOOT" "$SEED" "$DB" "$ESTIMATOR"
done
Rscript single_cell/communication.R infer human/ec/annotated.rds human/stroma/annotated.rds \
  "$LESION_ID" communication/lesion "$MIN_CELLS" "$ALPHA" "$NBOOT" "$SEED" "$DB" "$ESTIMATOR"
Rscript single_cell/communication.R summarize communication/PIK1 communication/PIK2 \
  communication/lesion "$POOLING" communication/summary
```

## Outputs and interpretation

- `states.tsv` records eligible states and cell counts in each sample. States below the specified cell count are removed before inference. `lr_edges.tsv` records positive scores with permutation *P* strictly below the chosen cutoff, including sender, receiver, ligand, receptor, pathway and score. Filter it for the state-specific candidates displayed in Fig. 5B. CellChat estimates expression-compatible interactions.
- `pathways.tsv` sums qualifying ligand–receptor probabilities within each pathway and directed state pair. For Fig. 5A, `mutant_mean_pathway_strength.tsv` sums across pathways within each preparation and gives the two preparations equal weight. An eligible pair with no retained interactions contributes zero. A pair unavailable in one preparation has a missing mean.
- For Fig. 5N set `POOLING` to `union` for detection in either mutant preparation or `intersection` for detection in both. The script intersects the resulting ligand–receptor pairs with those in the lesion, separately for the two signaling directions. `shared_directional_lr.tsv` uses database ligand and receptor identifiers, preserving annotated complexes. These comparisons describe one lesion and two mutant preparations.
- `inference.tsv`, `sessionInfo.txt`, and `summary_settings.tsv` record the run settings and sample IDs. Use distinct output directories for different settings.
