# PIK3CA H1047R vascular organoid analysis

Analysis code for the comparison of isogenic wild-type and PIK3CA H1047R vascular organoids. The workflows cover longitudinal bulk RNA sequencing, single-cell RNA sequencing, CD31 image features and vascular morphometry.

| Analysis | Inputs | Outputs |
| --- | --- | --- |
| [Bulk RNA-seq](bulk/) | Paired FASTQ files or a gene-by-library matrix of raw counts, with a library manifest | Alignment and QC outputs from reads, stage-specific H1047R versus WT differential expression, pathway enrichment |
| [Single-cell RNA-seq](single_cell/) | Library-level count matrices and sample metadata, with cell annotations for state-specific analyses | Quality metrics, cell composition, pseudobulk contrasts, endothelial-state markers, Slingshot trajectories and CellChat interaction summaries |
| [ResNet-18 and PCA](resnet18/) | One single-plane CD31 image per organoid, plus genotype and batch labels | Pooled 512-dimensional feature vectors, PCA coordinates and batch summaries |
| [Vascular morphometry](morphometry/) | Single-plane images and AngioTool exports for network width, or aligned fluorescence images and segmentation masks for vessel walls | Network-wide effective width, mural and collagen IV coverage, and endothelial pS6 measurements |

## Reproducing an analysis

Follow the README in the relevant directory for its dependencies, input schema, commands and outputs. The four analyses can be run separately.

- **Bulk RNA-seq.** Set the collection stage from the experimental sample sheet. The same stage can have several raw sequencing identifiers. A genotype contrast uses libraries from the same stage.
- **Single-cell RNA-seq.** Keep each independently prepared organoid library as a separate biological replicate for pseudobulk analysis. The human lesion and adjacent control represent one matched donor pair.
- **Image features.** Each point in the PCA represents one organoid. The pretrained ResNet-18 is used without study-specific training. Exact patch coordinates affect the feature vectors.
- **Morphometry.** For Fig. 6C, effective vessel width in pixels is segmented vessel area in square pixels divided by total skeleton length in pixels. Local perpendicular vessel diameter in Fig. 1I is a separate measurement. Keep the screening run and historical control batches identifiable.

## Code provenance

This repository combines archived study routines with command-line implementations prepared from the manuscript methods. Each module documents its provenance and required inputs. For analyses that start from reads, images, annotations or a trained segmentation classifier, supply the corresponding study inputs separately.

The PCA implementation was checked on the 1,800 archived patch embeddings from 30 organoids. PC1 and PC2 explained 27.1% and 19.0% of variance. The Fig. 6C width calculation was checked against 88 archived AngioTool records. The figure manifest preserves the recorded inclusion decisions, and the script also reports a sensitivity summary that restores the five marked exclusions. The original patch-sampling seed was unrecorded. This release includes a seed option for new image runs. Full inference from source images and end-to-end RNA-seq reanalysis were not rerun during release preparation.
