# Bulk RNA sequencing

This module takes paired-end FASTQs to an annotated gene-by-library count table. From an existing count table, it tests *PIK3CA* H1047R versus wild type (WT) within each differentiation stage and performs pre-ranked enrichment. The genotype contrast, ranking and enrichment code was adapted from the study analysis script. The FASTQ workflow was reconstructed from the Methods and sequencing quality report. Study inputs and third-party gene sets must be supplied separately.

## Environment and inputs

Run from the repository root on Linux. Create the environment using `conda env create -f bulk/environment.yml`, then `conda activate vo-bulk`. The file specifies a compatible software environment. The sequencing quality report lists GRCh38.p14 with GENCODE v47, fastp 0.20.0, STAR 2.7.3, SAMtools 1.9, featureCounts 2.0.0, RSeQC 4.0.0, preseq 3.2.0 and Snakemake 9.20.0. The public workflow uses a newer featureCounts interface to make read versus fragment counting explicit. Generate the STAR index using the version of STAR used for alignment and the matching primary-assembly FASTA and GTF. Supply a BED12 transcript annotation using the same chromosome names and coordinates.

| Input | Required content |
| --- | --- |
| Library manifest | Tab-delimited `sample`, `genotype`, `stage`. The FASTQ workflow also needs `r1` and `r2` for each library. Optional `batch` is descriptive. |
| Genotype | `WT` for wild type and `PIK` for H1047R. One row per library. |
| Stage | Supply a curated stage such as `ES`, `D5`, `D10` or `D21`. Copy library identifiers exactly. Stage assignments come exclusively from the manifest. Resolve any historical identifier/day differences against experimental records before running. |
| Annotated counts | Tab-separated `Geneid`, `symbol` and one raw-integer column per sample (exact match to manifest). Keep distinct Ensembl gene identifiers, including any original version suffixes. |
| Enrichment sets | One human gene-symbol GMT combining the Hallmark and GO cellular component collections from the same MSigDB release. Gene set names must be unique. Retain the release identifier and obtain the files under the provider's terms. |

The study's organoid-stage comparisons comprise three libraries per genotype at D5, D10 and D21. The example manifest contains six fictional libraries for one stage. Use the same column layout for subsequent stages. Include the undifferentiated libraries when analysing the ES stage. Set the actual stage from the experiment even when the sample name contains a different historical label.

## FASTQs to counts

Copy `bulk/samples.example.tsv` and `bulk/config.example.yaml` into your run directory, edit the library paths, reference paths, output path and manifest path, then set `featurecounts_strand` and `count_unit` from the library or command records. Strandedness is 0, 1 or 2 for unstranded, forward-stranded or reverse-stranded libraries, respectively. The configuration assumes a common protocol across the included libraries. Use separate runs for libraries prepared with different settings and combine their per-library count tables with `merge_counts.py`. All relative paths in the configuration and manifest resolve against the working directory.

```bash
snakemake --snakefile bulk/Snakefile --configfile run.yaml --cores 8 --dry-run
snakemake --snakefile bulk/Snakefile --configfile run.yaml --cores 8
```

The workflow trims paired reads with fastp, runs FastQC on trimmed mates, aligns reads with STAR, and sorts and indexes BAM files with SAMtools. It counts exon features grouped by gene ID with featureCounts. RSeQC reports strandedness, read distribution across annotated genomic features and 5′-to-3′ gene-body coverage, preseq estimates library complexity, and MultiQC collects the reports. The reconstructed commands use software defaults for flags that the available records do not specify. To reanalyse archived FASTQs for exact numerical replication, recover the trimming and alignment commands, STAR index build, strandedness and paired-counting convention from the run records. For a published effect size, the original annotated count table provides the closest starting point.

Outputs include `gene_counts.tsv`, indexed BAMs, per-library featureCounts tables with assignment summaries, STAR final logs, per-library RSeQC gene-body coverage tables and `qc/multiqc_report.html`. To combine existing single-library featureCounts outputs produced with `--extraAttributes gene_name`:

```bash
python bulk/merge_counts.py samples.tsv results/bulk_reads/featurecounts results/merged_counts.tsv
```

## Differential expression and enrichment

Concatenate the two human symbols GMTs, then run the stage-specific model. The stage list is optional and controls stage order. Omitting it uses all stages in first-appearance order. Choose the same stage order and GMT release for repeatable enrichment estimates.

```bash
cat hallmark.symbols.gmt gocc.symbols.gmt > hallmark_gocc.gmt
Rscript bulk/analyze.R results/bulk_reads/gene_counts.tsv samples.tsv results/bulk_de hallmark_gocc.gmt D5,D10,D21
```

At each stage, genes with at least 10 counts in at least three libraries enter a DESeq2 model with design `~ genotype`. The reported log fold change is H1047R versus WT. The Wald test uses `independentFiltering = FALSE` as in the archived enrichment script. The additional vessel-wall display statistic is computed as `log2((mean normalized H1047R + 1) / (mean normalized WT + 1))`. Its significance annotation comes from the within-stage gene-level test. For enrichment, only genes with a symbol, finite signed Wald statistic and finite nominal P value are retained. Duplicate symbols keep the largest DESeq2 base mean, with gene ID breaking ties. The ranked vector enters `fgseaMultilevel` using 15–500 represented genes per set, one process and an initial random seed of 2026. The two collections are tested jointly. A Benjamini–Hochberg adjusted P value below 0.05 is significant within a stage.

| Output under the chosen directory | Content |
| --- | --- |
| `STAGE/differential_expression.tsv` | DESeq2 coefficients, Wald statistics, P values and adjusted P values, normalized group means and vessel-wall display statistic |
| `STAGE/size_factors.tsv`, `STAGE/wald_ranks.tsv` | Per-library normalization factors and symbol-level enrichment input |
| `STAGE/enrichment.tsv` | Results for tested sets, including normalized enrichment score, P value, adjusted P value and leading edge |
| `inputs.tsv`, `session.txt` | Input checksums, stage order, seed and R package versions |

## Lineage-marker panel

The original lineage panel used shrunken stage-versus-undifferentiated-reference estimates for each genotype. The archived plotting script starts from those precomputed estimates. Its executable adaptation takes a TSV with `symbol`, `stage`, `genotype` and `log2FC_shrunk`, covering all 24 markers, both genotypes, and D5, D10 and D21. The estimator and original upstream fitting script for these contrasts were unavailable. The per-stage genotype contrasts from `analyze.R` address a different comparison.

```bash
Rscript bulk/identity_panel.R identity_estimates.tsv identity_markers.pdf
```

## Synthetic checks

```bash
python bulk/smoke_test.py
python bulk/smoke_test.py --r
```

The first command checks merging across six fictional libraries, reordered feature rows, and rejection of incompatible annotations without replacing previous output. The second also fits the genotype model and checks the expected enrichment direction in two synthetic gene sets.

The six-library example was validated by a Snakemake 9.17.3 dry run covering 45 jobs. The standard-library merging checks were run on 500 synthetic genes, and both R scripts were parsed with R 4.6.0. End-to-end sequencing and DESeq2/fgsea execution require the external bioinformatics packages and inputs described above.
