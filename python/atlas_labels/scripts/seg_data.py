"""
Training data for a layer-segmentation network on the combined corpus (2026-11-27).

    python3 scripts/seg_data.py        # -> outputs/seg/data/<id>.npz

Every section on a 4 um (true) grid:
  X (7, H, W) float16
    0 nuclear stain vs section median   IF: DAPI log(a / median), 4 um smoothing (igl_detect feature 4)
                                        Allen: Nissl optical density, same transform
    1 nuclear stain vs local 150 um     (feature 2; Allen the same transform)
    2 NeuN vs section median            (feature 11; 0 for Allen)
    3 p27 vs section median             (feature 17; 0 for Allen)
    4 tissue mask
    5 1 where NeuN / p27 are present (IF), else 0
    6 1 for Nissl (Allen), 0 for IF
  Y (H, W) uint8: 0 background, 1 EGL, 2 ML, 3 IGL, 4 white matter (+ deep region), 255 not scored
    IF: flat_fix v9 final labels (unassigned and anomaly -> 255); Allen: allen_flatten v10 labels.
IF 10x grids are built at 0.65 um/px (cell = 6.30 um true) and are resampled x1.575 to 4 um true.
"""
import json
import sys
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/seg/data"
IF_SECTIONS = ["s1_2", "s1_4", "s1_5", "s2_2", "s2_4", "s2_5", "s3_2", "s3_5", "s4_A", "s4_C", "s4_F", "s5_A",
               "s5_B", "s5_C", "s5_E", "s5_F", "s5_G", "s6_C", "s6_G"]
ZOOM_10X = 1.0239 / 0.65
IF_MAP = {0: 0, 1: 255, 2: 1, 3: 2, 4: 3, 5: 4, 6: 255}
ALLEN_MAP = {0: 0, 3: 1, 5: 2, 4: 3, 6: 4, 8: 4, 1: 255}


def remap(lab, mp):
    out = np.full(lab.shape, 255, np.uint8)
    for a, b in mp.items():
        out[lab == a] = b
    return out


def norm_blur(a, mask, sigma):
    num = ndi.gaussian_filter(a * mask, sigma)
    den = ndi.gaussian_filter(mask.astype(np.float32), sigma)
    return num / np.maximum(den, 1e-3)


def stain_channels(a, tissue, px_um=4.0):
    """log(a / section median) and log(a / local 150 um mean), smoothed 4 um, zero outside tissue."""
    T = tissue.astype(np.float32)
    a = np.maximum(a.astype(np.float32), 1e-3)
    med = float(np.median(a[tissue]))
    c0 = ndi.gaussian_filter(np.log(a / med) * T, 4.0 / px_um / 2)
    B = norm_blur(a, T, 150.0 / px_um)
    c1 = ndi.gaussian_filter(np.log(a / np.maximum(B, 1e-3)) * T, 4.0 / px_um / 2)
    return c0 * T, c1 * T


def if_one(s):
    import quant_layers as QL
    Z = np.load(ROOT / f"outputs/igl_detect/features/{s}.npz")
    F = Z["F"].astype(np.float32)
    lab = tifffile.imread(ROOT / f"outputs/flat_fix/final/{s}_labels.tif")
    tissue = (lab > 0) | Z["tissue"]
    X = np.stack([F[4], F[2], F[11], F[17], tissue.astype(np.float32), np.ones_like(F[4]), np.zeros_like(F[4])])
    X[:4] *= tissue
    Y = remap(lab, IF_MAP)
    Y[~tissue] = 0
    mag = QL.genotype(s)[2]
    if mag == "10x":
        X = np.stack([ndi.zoom(x, ZOOM_10X, order=1) for x in X])
        X[4] = X[4] >= 0.5
        Y = ndi.zoom(Y, ZOOM_10X, order=0)
    animal, g, _ = QL.genotype(s)
    return X, Y, dict(id=s, source=f"IF {mag}", animal=animal, genotype=g)


def allen_one(sec):
    import csv
    rgb = tifffile.imread(ROOT / f"outputs/allen_p7/sections/sec{sec}_crop.tif").astype(np.float32)
    lab = tifffile.imread(ROOT / f"outputs/allen_flatten/sec{sec}_labels.tif")
    tissue = ndi.binary_fill_holes(lab > 0) & ~((lab == 0) & ndi.binary_dilation(lab > 0, iterations=1) & False)
    tissue = lab > 0
    grey = rgb.mean(2)
    od = -np.log((grey + 1.0) / 256.0)
    c0, c1 = stain_channels(od, tissue, 3.96)
    z = np.zeros_like(c0)
    X = np.stack([c0, c1, z, z, tissue.astype(np.float32), z, np.ones_like(c0)])
    Y = remap(lab, ALLEN_MAP)
    Y[~tissue] = 0
    row = next(r for r in csv.DictReader(open(ROOT / "outputs/allen_flatten/summary.csv")) if int(r["sec"]) == sec)
    return X, Y, dict(id=f"A{sec}", source="Allen P7", animal="allen", offset_um=float(row["offset_um"]))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    meta = []
    for s in IF_SECTIONS:
        X, Y, m = if_one(s)
        np.savez_compressed(OUT / f"{m['id']}.npz", X=X.astype(np.float16), Y=Y)
        m["shape"] = list(Y.shape)
        meta.append(m)
        print(m["id"], Y.shape, np.bincount(Y[Y < 255], minlength=5))
    secs = sorted(int(p.stem[3:].split("_")[0]) for p in (ROOT / "outputs/allen_flatten").glob("sec*_labels.tif"))
    for sec in secs:
        X, Y, m = allen_one(sec)
        np.savez_compressed(OUT / f"{m['id']}.npz", X=X.astype(np.float16), Y=Y)
        m["shape"] = list(Y.shape)
        meta.append(m)
    (OUT / "meta.json").write_text(json.dumps(meta, indent=0))
    print(len(meta), "sections")
    # channel statistics for a sanity check
    for src in ("IF 20x", "IF 10x", "Allen P7"):
        ids = [m["id"] for m in meta if m["source"] == src][:5]
        v = []
        for i in ids:
            Z = np.load(OUT / f"{i}.npz")
            X, Y = Z["X"].astype(np.float32), Z["Y"]
            v.append([np.median(X[0][Y == c]) if (Y == c).any() else np.nan for c in (1, 2, 3, 4)])
        print(src, "channel 0 median by class EGL/ML/IGL/WM:", np.nanmedian(np.array(v), 0).round(2))


if __name__ == "__main__":
    main()
