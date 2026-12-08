"""Exercise both Python analysis commands on small synthetic inputs."""
import csv
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image


HERE = Path(__file__).resolve().parent


def read_table(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def run(script, *args, success=True):
    result = subprocess.run([sys.executable, str(HERE / script), *map(str, args)],
                            text=True, capture_output=True)
    if (result.returncode == 0) != success:
        raise RuntimeError(f"{script} unexpected exit {result.returncode}: {result.stderr}")


def check_widths(folder):
    widths = folder / "widths.csv"
    widths.write_text("image,vessel_area_px2,total_length_px\na,40,10\nb,36,6\nc,21,3\nd,0,0\ne,90,10\n")
    manifest = folder / "screen.csv"
    manifest.write_text("image,organoid_id,run,genotype,treatment,dose_uM,disposition,reason\n"
                        "a,A,B1,WT,vehicle,0,include,\nb,B,B2,WT,vehicle,0,include,\n"
                        "c,C,B1,WT,vehicle,0,marked_exclusion,flagged in synthetic ledger\n"
                        "d,D,B2,WT,vehicle,0,include,\ne,E,B2,WT,other,3,out_of_scope,other compound\n")
    out = folder / "width_results"
    run("screen_widths.py", widths, out, "--manifest", manifest, "--screen-run", "B2")
    groups = {r["cohort"]: r for r in read_table(out / "group_widths.csv")}
    assert int(groups["primary"]["n_organoids"]) == 3 and int(groups["primary"]["n_measured"]) == 2
    assert float(groups["primary"]["mean_width_px"]) == 5.0
    assert float(groups["screen_run_only"]["mean_width_px"]) == 6.0
    assert float(groups["restore_marked"]["mean_width_px"]) == (4+6+7)/3
    assert read_table(out / "organoid_widths.csv")[3]["effective_width_px"] == ""
    with widths.open("a") as handle:
        handle.write("a,40,10\n")
    run("screen_widths.py", widths, folder / "invalid_widths", success=False)


def check_wall(folder):
    skeleton = np.zeros((4, 4), dtype=np.uint8)
    skeleton[1, :] = 255
    marker = np.zeros_like(skeleton)
    marker[:, :2] = 255
    signal = np.full_like(skeleton, 2, dtype=np.uint16)
    signal[1, :] = [8, 10, 12, 14]
    background = np.zeros_like(skeleton)
    background[0, :] = 255
    for name, array in dict(s=skeleton, m=marker, p=signal, empty=np.zeros_like(skeleton), bg=background).items():
        Image.fromarray(array).save(folder / f"{name}.tif")
    manifest = folder / "wall.csv"
    header = ("sample_id,field_id,cd31_skeleton,pdgfrb_dilated,collagen_iv_dilated,cd31_mask,"
              "ps6_image,ps6_background,ps6_background_mask\n")
    manifest.write_text(header + "s,f1,s.tif,m.tif,empty.tif,s.tif,p.tif,,bg.tif\n"
                        + "s,f2,empty.tif,m.tif,,empty.tif,p.tif,2,\n")
    target = folder / "wall_results.csv"
    run("wall_fields.py", manifest, target)
    a, b = read_table(target)
    assert (a["skeleton_pixels"], a["pdgfrb_overlap_pixels"]) == ("4", "2")
    assert float(a["pdgfrb_fraction"]) == .5 and float(a["pdgfrb_percent"]) == 50.0
    assert float(a["collagen_iv_fraction"]) == 0 and float(a["ps6_corrected_mean"]) == 9.0
    assert b["pdgfrb_fraction"] == "" and b["ps6_corrected_mean"] == ""
    Image.fromarray(skeleton[:2]).save(folder / "m.tif")
    run("wall_fields.py", manifest, folder / "invalid_wall.csv", success=False)


if __name__ == "__main__":
    with TemporaryDirectory() as temp:
        check_widths(Path(temp))
        check_wall(Path(temp))
    print("Synthetic width, cohort and wall checks passed.")
