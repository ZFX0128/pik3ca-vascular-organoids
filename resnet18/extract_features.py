"""Extract fixed ImageNet ResNet-18 embeddings from CD31 organoid image patches."""

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

PATCH_SIZE = 224
PATCH_COUNT = 60


def read_manifest(path):
    records = pd.read_csv(path, dtype=str, keep_default_na=False)
    required = ["sample_id", "group", "batch", "path"]
    if not set(required).issubset(records.columns) or records.empty:
        raise ValueError(f"Manifest must contain at least one row and columns {required}.")
    records = records[required].apply(lambda col: col.str.strip())
    if records.eq("").any().any() or records["sample_id"].duplicated().any():
        raise ValueError("Metadata must be nonempty, with one unique sample_id per organoid.")
    records["path"] = records["path"].map(lambda s: (path.parent / s).resolve())
    if records["path"].duplicated().any():
        raise ValueError("An image path occurs more than once.")
    for image in records["path"]:
        if not image.is_file():
            raise FileNotFoundError(image)
    return records


def load_plane(path):
    with Image.open(path) as image:
        if getattr(image, "n_frames", 1) != 1:
            raise ValueError(f"Export one CD31 optical plane before analysis: {path}")
        if image.mode in ("RGB", "RGBA"):
            # Historical input convention: the CD31 signal is in channel 0.
            image = image.getchannel("R")
        if image.mode == "P":
            raise ValueError(f"Export grayscale intensities instead of a color-indexed image: {path}")
        plane = np.array(image, dtype=np.float32)
    if plane.ndim != 2 or not np.isfinite(plane).all():
        raise ValueError(f"Expected a finite two-dimensional intensity image: {path}")
    low = np.percentile(plane, 1)
    high = np.percentile(plane, 99)
    if high <= low:
        return np.zeros_like(plane)
    return np.clip((plane - low) / (high - low), 0, 1).astype(np.float32)


def sample_patches(plane, rng):
    height, width = plane.shape
    if min(height, width) < PATCH_SIZE:
        image = Image.fromarray((plane * 255).astype(np.uint8))
        image = image.resize((max(width, PATCH_SIZE), max(height, PATCH_SIZE)),
                             resample=Image.Resampling.BICUBIC)
        plane = np.asarray(image, dtype=np.float32) / 255
        height, width = plane.shape

    threshold = np.percentile(plane, 98.5)
    ys, xs = np.where(plane >= threshold)
    if xs.size < 50:
        ys, xs = np.indices(plane.shape)
        ys, xs = ys.ravel(), xs.ravel()

    positions = []
    # If no possible patch can pass the mean threshold, the historical fallback
    # produces uniform-position patches. Still draw 5,000 candidates to keep the RNG stream.
    impossible = float(plane.max()) < 0.01
    for _ in range(5000):
        i = rng.randint(xs.size)
        if impossible:
            continue
        top = int(np.clip(ys[i] - PATCH_SIZE // 2, 0, height - PATCH_SIZE))
        left = int(np.clip(xs[i] - PATCH_SIZE // 2, 0, width - PATCH_SIZE))
        patch = plane[top:top + PATCH_SIZE, left:left + PATCH_SIZE]
        if float(patch.mean()) >= 0.01:
            positions.append((top, left))
            if len(positions) == PATCH_COUNT:
                break

    while len(positions) < PATCH_COUNT:
        positions.append((rng.randint(height - PATCH_SIZE + 1), rng.randint(width - PATCH_SIZE + 1)))

    patches = np.stack([plane[y:y + PATCH_SIZE, x:x + PATCH_SIZE] for y, x in positions])
    return (patches * 255).clip(0, 255).astype(np.uint8), np.asarray(positions, dtype=np.int64)


def extract(manifest, output, seed, batch_size, device_name, weights_path):
    import torch
    from torchvision.models import ResNet18_Weights, resnet18

    if batch_size < 1:
        raise ValueError("Inference batch size must be positive.")
    if output.suffix.lower() != ".npz":
        raise ValueError("Choose an output filename ending in .npz.")
    records = read_manifest(manifest)
    rng = np.random.RandomState(seed)
    device = torch.device(device_name or ("cuda" if torch.cuda.is_available() else "cpu"))
    if weights_path is None:
        model = resnet18(weights=ResNet18_Weights.IMAGENET1K_V1)
    else:
        # Only accept the official ImageNet checkpoint used by this model.
        import hashlib
        with weights_path.open("rb") as handle:
            checksum = hashlib.sha256(handle.read()).hexdigest()
        if not checksum.startswith("f37072fd"):
            raise ValueError("Expected the torchvision resnet18-f37072fd.pth ImageNet V1 checkpoint.")
        model = resnet18(weights=None)
        model.load_state_dict(torch.load(weights_path, map_location="cpu", weights_only=True))
    model.fc = torch.nn.Identity()
    model.eval().to(device)
    mean = torch.tensor([0.485, 0.456, 0.406], device=device)[None, :, None, None]
    std = torch.tensor([0.229, 0.224, 0.225], device=device)[None, :, None, None]

    features, positions = [], []
    with torch.inference_mode():
        for record in records.itertuples(index=False):
            patches, coords = sample_patches(load_plane(record.path), rng)
            positions.append(coords)
            for start in range(0, PATCH_COUNT, batch_size):
                t = torch.from_numpy(patches[start:start + batch_size]).to(device).float()
                t = t[:, None].expand(-1, 3, -1, -1) / 255.0
                features.append(model((t - mean) / std).cpu().numpy())
    output.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(output, feat=np.concatenate(features), img_index=np.repeat(np.arange(len(records)), PATCH_COUNT),
                        sample_id=np.repeat(records.sample_id.to_numpy(dtype=str), PATCH_COUNT),
                        group=np.repeat(records.group.to_numpy(dtype=str), PATCH_COUNT),
                        batch=np.repeat(records.batch.to_numpy(dtype=str), PATCH_COUNT),
                        patch_yx=np.concatenate(positions), sampling_seed=seed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--seed", type=int, default=0, help="Patch sampling seed for this run.")
    parser.add_argument("--batch-size", type=int, default=60, help="Maximum patches per model call.")
    parser.add_argument("--device", help="PyTorch device, e.g. cpu or cuda:0 (default: CUDA if available).")
    parser.add_argument("--weights", type=Path, help="Optional local torchvision ImageNet V1 checkpoint.")
    args = parser.parse_args()
    extract(args.manifest, args.output, args.seed, args.batch_size, args.device, args.weights)
