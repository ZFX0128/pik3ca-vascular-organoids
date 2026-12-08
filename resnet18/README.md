# Fixed-weight ResNet-18 features and organoid-level PCA

Fig. 1K compares one whole-organoid CD31 optical plane per organoid. The unit in the PCA is one organoid. The study used 30 organoids from five differentiation batches (13 WT and 17 H1047R).

## Inputs and use

From the repository root, install the Python dependencies in an isolated Python 3.12 environment. The listed versions describe this release environment and a compatible PyTorch/torchvision pair. For platform-specific PyTorch wheels, use the [official installation matrix](https://pytorch.org/get-started/previous-versions/).

```sh
python -m pip install -r resnet18/requirements.txt
python resnet18/extract_features.py manifest.csv results/patch_features.npz --seed 0
python resnet18/pca.py results/patch_features.npz results/figure1k
```

Supply one row per organoid. Paths are relative to the manifest. The following rows illustrate the CSV format. Use the complete cohort in an analysis.

```csv
sample_id,group,batch,path
organoid_001,WT,B1,images/organoid_001.tif
organoid_002,H1047R,B1,images/organoid_002.tif
```

Use single-plane intensity TIFFs. With RGB exports, channel 0 must contain only CD31; annotated images, color overlays, scale bars and images from other channels are unsuitable inputs. Use the same genotype spelling throughout the manifest. The PCA also accepts the historical patch archive schema: numeric arrays `feat` and `img_index`, and per-patch string arrays `sample_id`, `batch`, and `group`. The historical mutant group was encoded as `MUT`.

## Analysis

1. Clip each image at its first and 99th intensity percentiles and scale to [0, 1]. For images smaller than 224 pixels on either axis, the historical sampler resizes the short dimension(s) after 8-bit conversion.
2. Draw candidate centers with replacement from pixels at or above the 98.5th intensity percentile. Shift crops that reach the image boundary inward. Keep 60 crops of 224 × 224 pixels with mean normalized intensity of at least 0.01. The historical sampler uses all pixels as candidates if fewer than 50 qualify, and fills missing crops from uniformly sampled valid windows after 5,000 attempts. Constant input planes should be checked during image QC.
3. Convert each accepted patch to uint8, repeat into three channels, divide by 255, and apply ImageNet channel means and standard deviations. A fixed ResNet-18 in evaluation mode returns 512 global average-pooling features per patch. The classifier is removed. The default first run downloads torchvision's ImageNet-1K V1 weights. For offline execution supply `--weights /path/to/resnet18-f37072fd.pth`. Inference uses CUDA when available; `--device cpu` explicitly selects the CPU.
4. Average the 60 vectors for each organoid, standardize each feature across organoids with scikit-learn's StandardScaler, and compute two principal components. The scatter plot shows two-standard-deviation covariance ellipses for groups with at least three observations. The paired panel connects genotype-specific mean PC1 scores within each batch.

## Outputs and provenance

- `patch_features.npz` contains 512-dimensional patch embeddings, sample/group/batch IDs, image indices, the sampling seed, and the top-left (row, column) of each crop in the processed image.
- `organoid_features.npz` contains pooled feature vectors per organoid, their sample IDs, and the fraction of variance explained by PC1 and PC2. `organoid_scores.csv` and `batch_means.csv` contain the plotted coordinates. `pca.pdf` contains the two panels.

The code adapts the study's original `make_patches.py`, `extract_resnet18_features.py` and PCA routine from `analyze_umap_and_cv.py` to a command-line workflow. The archived patch-sampling script did not specify a seed. This release records a seed for new sampling runs; newly drawn patches can change PCA coordinates. PCA on the archived 1,800 patch embeddings reproduced 27.1% and 19.0% explained variance for PC1 and PC2. Eigenvector signs can differ across numerical implementations. To analyze a new cohort, supply its source images and manifest. The code archive contains only analysis software.
