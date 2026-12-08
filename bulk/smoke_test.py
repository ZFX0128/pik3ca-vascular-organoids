"""Exercise merging, annotation checks and optionally the public R entry point on invented counts."""
import argparse
import csv
import math
import random
import subprocess
import tempfile
from pathlib import Path

from merge_counts import merge, read_manifest

ROOT = Path(__file__).resolve().parent


def read_rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream, delimiter="\t"))


def run(folder, test_r):
    rng = random.Random(27)
    manifest = ROOT / "samples.example.tsv"
    samples = read_manifest(manifest)
    rows = [[] for _ in samples]
    for idx in range(500):
        baseline = rng.uniform(35, 650)
        dispersion = 0.1 + 1 / math.sqrt(baseline)
        for j, sample in enumerate(samples):
            effect = 1
            if sample["genotype"] == "PIK":
                effect = 7 if idx < 32 else 0.15 if idx < 64 else 1
            count = round(rng.gammavariate(1 / dispersion, baseline * effect * dispersion))
            rows[j].append([f"g{idx}", "chrS", "10", "40", "+", "31", f"gene{idx}", count])
    header = ["Geneid", "Chr", "Start", "End", "Strand", "Length", "gene_name", "synthetic.bam"]
    for j, sample in enumerate(samples):
        with (folder / (sample["sample"] + ".tsv")).open("w", newline="") as stream:
            writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
            writer.writerow(header)
            writer.writerows(reversed(rows[j]) if j % 2 else rows[j])
    matrix = folder / "counts.tsv"
    merge(manifest, folder, matrix)
    merged = read_rows(matrix)
    assert len(merged) == len(rows[0])
    for i in (0, 31, 68, 499):
        assert merged[i]["Geneid"] == f"g{i}"
        for j, sample in enumerate(samples):
            assert int(merged[i][sample["sample"]]) == rows[j][i][-1]
    if test_r:
        sets = folder / "test.gmt"
        sets.write_text("".join("\t".join([name, "synthetic", *(f"gene{i}" for i in group)]) + "\n"
                                for name, group in [("TEST_UP", range(32)), ("TEST_DOWN", range(32, 64))]))
        output = folder / "differential"
        subprocess.run(["Rscript", str(ROOT / "analyze.R"), matrix, manifest, output, sets], check=True)
        fg = {x["pathway"]: float(x["NES"]) for x in read_rows(output / "D5" / "enrichment.tsv")}
        assert fg["TEST_UP"] > 0 and fg["TEST_DOWN"] < 0
        ratios = {x["Geneid"]: float(x["log2_ratio_of_means"])
                  for x in read_rows(output / "D5" / "differential_expression.tsv")}
        assert ratios["g0"] > 0 and ratios["g40"] < 0
    original = matrix.read_bytes()
    bad = folder / (samples[-1]["sample"] + ".tsv")
    bad.write_text(bad.read_text().replace("gene33\t", "different_symbol\t"))
    try:
        merge(manifest, folder, matrix)
    except ValueError as err:
        assert "annotation differs" in str(err)
    else:
        raise AssertionError("Accepted inconsistent annotation")
    assert matrix.read_bytes() == original
    print("Synthetic featureCounts merge and rejection checks passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--r", action="store_true", help="also exercise DESeq2 and fgsea")
    with tempfile.TemporaryDirectory() as tmp:
        run(Path(tmp), parser.parse_args().r)
