"""Merge one featureCounts gene-level export per library in manifest order."""
import argparse
import csv
import os
import re
import tempfile
from pathlib import Path


def read_manifest(path, require_fastqs=False):
    required = {"sample", "genotype", "stage"}
    if require_fastqs:
        required.update(("r1", "r2"))
    with open(path, encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        if not required.issubset(reader.fieldnames or []):
            raise ValueError(f"Manifest requires columns {sorted(required)}")
        rows = list(reader)
    if not rows:
        raise ValueError("Empty manifest")
    ids = set()
    for row in rows:
        sample = row["sample"]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*", sample) or sample in ids:
            raise ValueError(f"Invalid or duplicate sample ID: {sample!r}")
        ids.add(sample)
        if row["genotype"] not in ("WT", "PIK") or not row["stage"].strip():
            raise ValueError(f"Check stage and genotype (WT or PIK) for {sample}")
        if require_fastqs and (not row["r1"] or not row["r2"] or row["r1"] == row["r2"]):
            raise ValueError(f"Two distinct mate files are required for {sample}")
    if require_fastqs:
        paths = [Path(row[mate]).resolve() for row in rows for mate in ("r1", "r2")]
        if len(paths) != len(set(paths)):
            raise ValueError("FASTQ paths must uniquely identify a library and mate")
    return rows


def read_counts(path):
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.DictReader((line for line in handle if not line.startswith("#")), delimiter="\t")
        fixed = {"Geneid", "Chr", "Start", "End", "Strand", "Length", "gene_name"}
        fields = reader.fieldnames or []
        if not fixed.issubset(fields) or len(fields) != len(fixed) + 1:
            raise ValueError(f"Expected single-library featureCounts output with gene_name: {path}")
        count_col, = set(fields) - fixed
        genes = {}
        for row in reader:
            gene = row["Geneid"]
            count = row[count_col]
            if not gene or gene in genes or not count or not re.fullmatch(r"[0-9]+", count):
                raise ValueError(f"Invalid gene ID or integer count in {path}: {gene}")
            # featureCounts may repeat an exon attribute for the same gene.
            symbols = set(row["gene_name"].split(";")) - {"", "NA"}
            if len(symbols) > 1:
                raise ValueError(f"Conflicting gene_name values for {gene}: {symbols}")
            genes[gene] = (next(iter(symbols), ""), count)
    if not genes:
        raise ValueError(f"No counts in {path}")
    return genes


def merge(manifest, directory, output):
    samples = [row["sample"] for row in read_manifest(manifest)]
    matrix = {}
    for i, sample in enumerate(samples):
        current = read_counts(directory / f"{sample}.tsv")
        if i == 0:
            matrix = {gene: [symbol, count] for gene, (symbol, count) in current.items()}
            continue
        if current.keys() != matrix.keys():
            raise ValueError(f"Gene ID sets differ for {sample}. Check reference annotation")
        for gene, (symbol, count) in current.items():
            if symbol != matrix[gene][0]:
                raise ValueError(f"Gene annotation differs for {gene} in {sample}")
            matrix[gene].append(count)
    output.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(mode="w", dir=output.parent, delete=False,
                                     encoding="utf-8", newline="") as handle:
        try:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["Geneid", "symbol", *samples])
            writer.writerows([gene, *values] for gene, values in matrix.items())
        except BaseException:
            os.unlink(handle.name)
            raise
    os.replace(handle.name, output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("directory", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    merge(args.manifest, args.directory, args.output)
