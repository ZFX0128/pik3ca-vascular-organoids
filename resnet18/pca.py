"""Aggregate patch embeddings and plot organoid-level PCA and matched batch means."""

import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Ellipse
import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler


def organoid_features(input_file):
    with np.load(input_file, allow_pickle=False) as archive:
        feat = archive["feat"]
        ids = archive["img_index"]
        meta = {key: archive[key] for key in ("sample_id", "group", "batch")}
    if feat.ndim != 2 or feat.shape[1] != 512 or not np.isfinite(feat).all():
        raise ValueError("Expected a finite patches × 512 embedding matrix.")
    if ids.shape != (len(feat),) or ids.dtype.kind not in "iu":
        raise ValueError("Expected a one-dimensional integer img_index for each patch.")
    if any(a.shape != ids.shape or a.dtype.kind not in "US" for a in meta.values()):
        raise ValueError("Patch metadata must be one text value per patch.")
    rows, vectors = [], []
    for image_id in np.unique(ids):
        mask = ids == image_id
        if mask.sum() != 60:
            raise ValueError(f"Image {image_id} has {mask.sum()} patches; expected 60.")
        row = {}
        for name, values in meta.items():
            labels = np.unique(values[mask].astype(str))
            if len(labels) != 1 or not labels[0].strip():
                raise ValueError(f"Inconsistent {name} for image {image_id}.")
            row[name] = labels[0]
        rows.append(row)
        vectors.append(feat[mask].mean(axis=0, dtype=np.float32))
    records = pd.DataFrame(rows, columns=["sample_id", "group", "batch"])
    if records.sample_id.duplicated().any():
        raise ValueError("Sample IDs must be unique across organoids.")
    if len(rows) < 3:
        raise ValueError("At least three organoids are needed for two-component PCA.")
    return records, np.stack(vectors)


def plot_scores(scores, means, variance, output):
    groups = list(scores.group.drop_duplicates())
    if "WT" in groups:
        groups.insert(0, groups.pop(groups.index("WT")))
    fig, (pc, paired) = plt.subplots(1, 2, figsize=(6.4, 3.2), layout="constrained")
    for i, group in enumerate(groups):
        color = "tab:blue" if i == 0 else "tab:red"
        xy = scores.loc[scores.group == group, ["PC1", "PC2"]].to_numpy()
        pc.scatter(*xy.T, color=color, s=18, label=group)
        if len(xy) >= 3:
            eigenvalues, eigenvectors = np.linalg.eigh(np.cov(xy.T))
            major = eigenvectors[:, 1]
            diameters = 4 * np.sqrt(np.maximum(eigenvalues[::-1], 0))
            angle = np.degrees(np.arctan2(major[1], major[0]))
            pc.add_patch(Ellipse(xy.mean(0), *diameters, angle=angle,
                                 facecolor="none", edgecolor=color, linewidth=0.9))
    pc.autoscale_view()
    pc.set_xlabel(f"PC1 ({variance[0]*100:.1f}%)")
    pc.set_ylabel(f"PC2 ({variance[1]*100:.1f}%)")
    pc.legend(frameon=False)
    wide = means.pivot(index="batch", columns="group", values="PC1").reindex(columns=groups)
    for batch, series in wide.iterrows():
        paired.plot(range(len(groups)), series.to_numpy(), marker="o", label=batch)
    paired.set_xticks(range(len(groups)), groups)
    paired.set_ylabel("Mean organoid PC1 within batch")
    paired.legend(frameon=False, fontsize="small", title="Batch")
    for axis in (pc, paired):
        axis.spines[["top", "right"]].set_visible(False)
    fig.savefig(output)
    plt.close(fig)


def run(input_file, output_dir):
    records, x = organoid_features(input_file)
    if records.group.nunique() != 2:
        raise ValueError("Expected two genotype groups for the paired batch panel.")
    if not np.any(np.ptp(x, axis=0) > 0):
        raise ValueError("All organoid embeddings are identical.")
    scaled = StandardScaler().fit_transform(x)
    model = PCA(n_components=2, random_state=0)
    scores = records.copy()
    scores[["PC1", "PC2"]] = model.fit_transform(scaled)
    means = (scores.groupby(["batch", "group"], as_index=False)
             .agg(PC1=("PC1", "mean"), n_organoids=("sample_id", "size")))
    output_dir.mkdir(parents=True, exist_ok=True)
    scores.to_csv(output_dir / "organoid_scores.csv", index=False)
    means.to_csv(output_dir / "batch_means.csv", index=False)
    np.savez_compressed(output_dir / "organoid_features.npz", features=x,
                        sample_id=records.sample_id.to_numpy(dtype=str),
                        explained_variance_ratio=model.explained_variance_ratio_)
    plot_scores(scores, means, model.explained_variance_ratio_, output_dir / "pca.pdf")
    print("PC1 and PC2 explained variance (%):", 100 * model.explained_variance_ratio_)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("features", type=Path)
    parser.add_argument("output_dir", type=Path)
    args = parser.parse_args()
    run(args.features, args.output_dir)
