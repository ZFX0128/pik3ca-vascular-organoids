"""Calculate effective width per whole organoid and summarize a specified screen panel."""
import argparse
import csv
import math
from collections import defaultdict
from pathlib import Path
from statistics import mean, stdev


def read_table(path, fields):
    with path.open(encoding="utf-8-sig", newline="") as handle:
        reader = csv.DictReader(handle)
        missing = set(fields) - set(reader.fieldnames or [])
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        rows = list(reader)
    if not rows:
        raise ValueError(f"{path}: empty table")
    return rows


def image_key(row):
    name = row["image"].strip().replace("\\", "/")
    if not name:
        raise ValueError("Empty image name")
    return name


def number(value, field):
    result = float(value)
    if not math.isfinite(result) or result < 0:
        raise ValueError(f"Invalid {field}: {value}")
    return result


def index_rows(rows):
    indexed = {}
    for row in rows:
        key = image_key(row)
        if key in indexed:
            raise ValueError(f"Duplicate image: {key}")
        indexed[key] = row
    return indexed


def write_table(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)


def calculate(widths, manifest, out_dir, screen_run=None):
    base = ["image", "vessel_area_px2", "total_length_px"]
    meta = ["organoid_id", "run", "genotype", "treatment", "dose_uM", "disposition", "reason"]
    source = index_rows(read_table(widths, base))
    annotations = index_rows(read_table(manifest, ["image", *meta])) if manifest else {}
    if manifest and source.keys() != annotations.keys():
        absent = sorted(source.keys() - annotations.keys())
        extra = sorted(annotations.keys() - source.keys())
        raise ValueError(f"Manifest and export must match. Missing annotations: {absent}. Extra annotations: {extra}.")
    if screen_run and screen_run not in {row["run"].strip() for row in annotations.values()}:
        raise ValueError(f"Unknown screen run: {screen_run}")

    output = []
    grouped = defaultdict(list)
    organoids = set()
    for image, row in source.items():
        area = number(row["vessel_area_px2"], f"{image} area")
        length = number(row["total_length_px"], f"{image} length")
        width = area / length if length else None
        result = dict(image=image, vessel_area_px2=area, total_length_px=length, effective_width_px=width)
        output.append(result)
        if not manifest:
            continue
        annotation = {key: (annotations[image][key] or "").strip() for key in meta}
        if not all(annotation[key] for key in meta if key != "reason"):
            raise ValueError(f"{image}: incomplete manifest entry")
        organoid = annotation["organoid_id"]
        if organoid in organoids:
            raise ValueError(f"More than one image for organoid {organoid}")
        organoids.add(organoid)
        dose = number(annotation["dose_uM"], f"{image} dose")
        disposition = annotation["disposition"]
        if disposition not in {"include", "marked_exclusion", "out_of_scope"}:
            raise ValueError(f"{image}: unknown disposition {disposition}")
        if disposition != "include" and not annotation["reason"]:
            raise ValueError(f"{image}: supply the recorded exclusion or selection reason")
        result.update(annotation)
        if disposition == "out_of_scope":
            continue
        key = (annotation["genotype"], annotation["treatment"], dose)
        grouped[("restore_marked", *key)].append(width)
        if disposition == "include":
            grouped[("primary", *key)].append(width)
            if screen_run and annotation["run"] == screen_run:
                grouped[("screen_run_only", *key)].append(width)

    summaries = []
    for key, values in sorted(grouped.items()):
        measured = [v for v in values if v is not None]
        cohort, genotype, treatment, dose = key
        summaries.append(dict(cohort=cohort, genotype=genotype, treatment=treatment, dose_uM=dose,
                              n_organoids=len(values), n_measured=len(measured),
                              mean_width_px=mean(measured) if measured else None,
                              sd_width_px=stdev(measured) if len(measured) > 1 else None))
    out_dir.mkdir(parents=True, exist_ok=True)
    write_table(out_dir / "organoid_widths.csv", [*base, "effective_width_px", *(meta if manifest else [])], output)
    if manifest:
        write_table(out_dir / "group_widths.csv", ["cohort", "genotype", "treatment", "dose_uM",
                                                  "n_organoids", "n_measured", "mean_width_px", "sd_width_px"], summaries)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("widths", type=Path, help="AngioTool effective_width_px.csv")
    parser.add_argument("output", type=Path, help="New or empty output directory")
    parser.add_argument("--manifest", type=Path, help="One row per input organoid, including those outside the figure")
    parser.add_argument("--screen-run", help="Generate a screen-run-only sensitivity summary (e.g. B2)")
    args = parser.parse_args()
    if args.output.exists() and any(args.output.iterdir()):
        parser.error("Choose a new or empty output directory")
    if args.screen_run and not args.manifest:
        parser.error("--screen-run requires --manifest")
    try:
        calculate(args.widths, args.manifest, args.output, args.screen_run)
    except (ValueError, OSError) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    main()
