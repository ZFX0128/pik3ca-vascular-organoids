# Vascular morphometry

## Whole-organoid CD31 images (Fig. 6C and F)

The two Fiji scripts are the archived study files. The Python summary script is a reimplementation of the reported per-organoid calculation. Each input TIFF must contain one optical plane of the CD31 channel spanning one whole organoid. Use the original pixel grid and a consistent acquisition scale when comparing measurements in pixels.

1. In Fiji (ImageJ 1.53 or later), run `TWS_batch_8bit_normalize01.ijm` using **Plugins → Macros → Run**. Select separate input and output folders. The macro converts each image to 8-bit grayscale and runs **Enhance Contrast** with **Normalize** and 0.1% saturated pixels. It preserves pixel dimensions. For RGB-encoded single-channel images, keep the original Fiji grayscale conversion setting. It rejects C/Z/T stacks. Check its preprocessing log for skipped TIFFs.
2. Open `AngioTool_Batch.groovy` in the Fiji Script Editor with the Groovy language selected. Install the compatible AngioTool2 JAR in Fiji's plugins folder and restart Fiji before running. Use only normalized images in the input tree. The archived script uses a filter scale of 4 pixels, thresholds of 8–255, small-particle removal at 10 and a cap of 25 skeletonization iterations. Additional shape and skeleton options are specified in the script. Spatial calibration and resizing are disabled. Use the run's overlays for image-level inspection. Keep the spreadsheet, logs, and CSV together, and check any `failed_images.txt` against the input list.
3. Calculate effective width (pixels) by dividing segmented vessel area (pixels²) by total skeleton length (pixels) **within each organoid**. A zero length yields a missing width. Relative paths identify the images. Python uses only the standard library for this step.

From the repository root:

```bash
python morphometry/screen_widths.py path/to/effective_width_px.csv results/widths
```

To reproduce the grouping of Fig. 6C with the study's 88-row export:

```bash
python morphometry/screen_widths.py path/to/effective_width_px.csv results/fig6c \
  --manifest morphometry/fig6c_manifest.csv --screen-run B2
```

Choose a fresh output directory on each run. Supply an export containing `image,vessel_area_px2,total_length_px`. `organoid_widths.csv` contains all input organoids, including undefined widths. With a manifest, `group_widths.csv` gives the number of organoids, the number with a defined width, the arithmetic mean of individual widths and the sample SD for each genotype, drug and dose. Each genotype has one zero-dose vehicle reference shared by the plotted treatment series. A distinct local measure used elsewhere in the study was obtained in Fiji by drawing a line perpendicular to the vessel axis. Junction density came from the AngioTool results workbook.

### Panel membership

`fig6c_manifest.csv` records the study image IDs, genotype, screening run or differentiation batch, compound, concentration and panel membership. It reconstructs the group assignments from the archived AngioTool export and manuscript. The five `marked_exclusion` IDs come from the archived exclusion ledger, which lists IDs and values and supplies no reason for exclusion. No cutoff on measured width is applied. Compounds absent from Fig. 6C are labeled `out_of_scope`. If using different images, provide a matching manifest with these columns and a unique organoid ID per image.

| Cohort in output | Organoids included |
| --- | --- |
| `primary` | Fig. 6C panel selection. All drug-treated organoids are from B2. Zero-dose groups pool the B2 controls and previously collected controls. The archived five marked controls are omitted. |
| `screen_run_only` | Primary cohort restricted to the run given by `--screen-run`. This optional sensitivity summary uses contemporaneous controls. |
| `restore_marked` | The panel selection with the five marked controls restored. Compounds outside the panel remain outside this summary. |

The original export contains 88 organoids. The reconstructed widths matched all 88 archived width values exactly. For the primary zero-dose groups the displayed counts were 10 WT and 12 H1047R, with mean widths of 9.5283 and 13.9689 pixels, respectively. The original images and the exact Fiji/AngioTool2 installation are required to verify segmentation from raw pixels.

## Mural and basement membrane coverage and endothelial pS6 (Figs. 2, 3 and 6H)

`wall_fields.py` reimplements the reported measurements on registered, single-plane fields. Use the study's channel-specific Trainable Weka Segmentation masks for CD31, PDGFRβ and collagen IV. In Fiji, skeletonize the CD31 mask and dilate each coverage-marker mask using the original study settings. Export the resulting masks with background 0 and a single foreground value. If starting from raw images, the original classifier files and the dilation parameters are needed. They are unavailable in this release. The script accepts the resulting masks directly.

Create a CSV with paths relative to the manifest, for example:

```csv
sample_id,field_id,cd31_skeleton,pdgfrb_dilated,collagen_iv_dilated,cd31_mask,ps6_image,ps6_background,ps6_background_mask
sample1,coverage,skel.tif,pdgfrb_dil.tif,collagen_dil.tif,,,,
sample1,ps6,,,,cd31_area.tif,ps6.tif,,background_roi.tif
```

```bash
python -m pip install -r morphometry/requirements.txt
python morphometry/wall_fields.py path/to/fields.csv field_measurements.csv
python morphometry/check_synthetic.py
```

Supply the markers available in each field. For each marker, the script counts pixels in the intersection between the dilated marker mask and the CD31 skeleton and divides by the number of CD31 skeleton pixels. Both fractions (Figs. 2 and 3) and percentages (Fig. 6H) are exported. For pS6, supply the original quantitative intensity plane, the CD31 **area** mask, and either a recorded background value or a background-region mask. If the plane has already undergone the study's background correction, set `ps6_background` to zero. Confirm fluorescence settings across samples. The script subtracts the offset from the mean intensity within CD31 and preserves negative corrected means. The specimen and field IDs are retained separately for downstream analyses. An empty CD31 denominator yields an empty measurement.

The synthetic check exercises a known 50% overlap, an empty mask, background correction, group averaging, the exclusion ledger logic and invalid inputs. Study images and original wall masks are outside this code release.

Software information: [Fiji](https://fiji.sc/), [Trainable Weka Segmentation](https://imagej.net/plugins/tws/), [AngioTool2 batch distribution](https://github.com/jbendtsen/AngioTool-Batch/releases).
