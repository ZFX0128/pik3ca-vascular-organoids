"""Measure vessel-wall coverage and endothelial pS6 in coregistered, single-plane fields."""
import argparse
import csv
from pathlib import Path

import numpy as np
from PIL import Image


MARKERS = ("pdgfrb", "collagen_iv")
OUTPUT_FIELDS = ["sample_id", "field_id", "skeleton_pixels"]
for marker in MARKERS:
    OUTPUT_FIELDS += [f"{marker}_overlap_pixels", f"{marker}_fraction", f"{marker}_percent"]
OUTPUT_FIELDS += ["cd31_area_pixels", "ps6_signal_mean", "ps6_background", "ps6_corrected_mean"]


def read_plane(path, binary=False):
    with Image.open(path) as im:
        if getattr(im, "n_frames", 1) != 1 or im.mode in {"P", "PA"}:
            raise ValueError(f"{path}: expected a single grayscale plane")
        array = np.array(im)
    if array.ndim != 2 or not np.isfinite(array).all():
        raise ValueError(f"{path}: expected a finite grayscale plane")
    if binary:
        levels = np.unique(array)
        if len(levels[levels != 0]) > 1 or levels.min() < 0:
            raise ValueError(f"{path}: expected a binary mask with background zero")
        return array != 0
    return array


def paired(array, mask, name):
    if array.shape != mask.shape:
        raise ValueError(f"{name}: image dimensions differ ({array.shape} and {mask.shape})")


def measure(record, directory):
    out = {key: record[key] for key in ("sample_id", "field_id")}
    skeleton_path = record.get("cd31_skeleton")
    marker_names = [m for m in MARKERS if record.get(f"{m}_dilated")]
    ps6_path = record.get("ps6_image")
    if bool(skeleton_path) != bool(marker_names):
        raise ValueError("Coverage requires a CD31 skeleton and at least one dilated coverage-marker mask")
    if not marker_names and not ps6_path:
        raise ValueError("No coverage or pS6 inputs")
    if marker_names:
        skeleton = read_plane(directory / skeleton_path, binary=True)
        count = int(skeleton.sum())
        out["skeleton_pixels"] = count
        for marker in marker_names:
            mask = read_plane(directory / record[f"{marker}_dilated"], binary=True)
            paired(skeleton, mask, marker)
            hits = int((skeleton & mask).sum())
            out[f"{marker}_overlap_pixels"] = hits
            if count:
                out[f"{marker}_fraction"] = hits / count
                out[f"{marker}_percent"] = hits * 100 / count
    if not ps6_path:
        if any(record.get(k) for k in ("ps6_background", "ps6_background_mask", "cd31_mask")):
            raise ValueError("pS6 metadata supplied without ps6_image")
        return out

    if not record.get("cd31_mask"):
        raise ValueError("pS6 measurement requires the CD31 area mask")
    intensity = read_plane(directory / ps6_path)
    cd31 = read_plane(directory / record["cd31_mask"], binary=True)
    paired(intensity, cd31, "pS6")
    scalar, roi = record.get("ps6_background"), record.get("ps6_background_mask")
    if bool(scalar) == bool(roi):
        raise ValueError("Provide exactly one of ps6_background or ps6_background_mask")
    if roi:
        background = read_plane(directory / roi, binary=True)
        paired(intensity, background, "background")
        if not background.any():
            raise ValueError("Empty pS6 background region")
        baseline = intensity[background].mean(dtype=np.float64)
    else:
        baseline = float(scalar)
        if not np.isfinite(baseline):
            raise ValueError("Non-finite pS6 background")
    out["cd31_area_pixels"] = int(cd31.sum())
    out["ps6_background"] = baseline
    if cd31.any():
        avg = intensity[cd31].mean(dtype=np.float64)
        out["ps6_signal_mean"] = avg
        out["ps6_corrected_mean"] = avg - baseline
    return out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("output", type=Path, help="New per-field CSV")
    args = parser.parse_args()
    try:
        seen = set()
        rows = []
        with args.manifest.open(encoding="utf-8-sig", newline="") as handle:
            for i, record in enumerate(csv.DictReader(handle), 2):
                row = {key: (val or "").strip() for key, val in record.items() if key}
                pair = (row.get("sample_id"), row.get("field_id"))
                if not all(pair) or pair in seen:
                    raise ValueError(f"Row {i}: missing or duplicate sample_id/field_id")
                seen.add(pair)
                try:
                    rows.append(measure(row, args.manifest.parent))
                except (ValueError, OSError) as exc:
                    raise ValueError(f"Row {i}, field {pair}: {exc}") from exc
        if not rows:
            raise ValueError("Manifest has no fields")
        with args.output.open("x", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=OUTPUT_FIELDS)
            writer.writeheader()
            writer.writerows(rows)
    except (ValueError, OSError) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    main()
