"""
Network inputs for IF sections that have no labels (2026-11-27): the 20x slide positions 1 and 3 (and s3_4) from
~/Dropbox/images/edu_repeat/p27/<name>/<name>_fused_crop.tif (pages p27, NeuN, DAPI; 0.5119 um/px).

    python3 scripts/seg_new.py check            # s1_2 through this path vs the training channels
    python3 scripts/seg_new.py build            # -> outputs/seg/new/<id>.npz (X only)

Tissue: DAPI at 4 um, log, Otsu threshold, holes filled, pieces < 2 % of the largest dropped, 2-cell closing.
Channels as seg_data.py: stains at 1 um, log(a / median) and log(a / local 150 um mean), 4 um smoothing, then the
4 um grid (the same steps as igl_detect.features).
"""
import json
import sys
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage as ndi

ROOT = Path(__file__).resolve().parents[1]
RAW = Path.home() / "Dropbox/images/edu_repeat/p27"
OUT = ROOT / "outputs/seg/new"
PX = 0.5119
UM = 1.0
G = 4.0
NEW = ["2018_05_22_s1_3_p27-0019", "2018_05_22_s2_1_p27-0023", "2018_05_22_s2_3_p27-0025", "2018_05_22_s3_1_p27-0002",
       "2018_05_22_s3_3_p27-0005", "2018_05_22_s3_4_p27-0004"]


def norm_blur(a, mask, sigma):
    num = ndi.gaussian_filter(a * mask, sigma)
    den = ndi.gaussian_filter(mask.astype(np.float32), sigma)
    return num / np.maximum(den, 1e-3)


def tissue_mask(dapi_g):
    from skimage.filters import threshold_otsu
    v = np.log1p(dapi_g)
    t = threshold_otsu(v[v > np.percentile(v, 1)])
    m = ndi.binary_closing(v > t, iterations=2)
    m = ndi.binary_fill_holes(m)
    lab, n = ndi.label(m)
    if n > 1:
        sz = np.bincount(lab.ravel())[1:]
        m = np.isin(lab, 1 + np.flatnonzero(sz >= 0.02 * sz.max()))
    return m


def channels(raw, grid_shape=None):
    """raw (3, H, W) pages p27, NeuN, DAPI at 0.5119 um/px -> X (7, h, w) on the 4 um grid."""
    z1 = PX / UM
    S = dict(nuclei=raw[2], neun=raw[1], p27=raw[0])
    a1 = {k: ndi.zoom(ndi.gaussian_filter(v.astype(np.float32), 0.5 / PX), z1, order=1) for k, v in S.items()}
    h1, w1 = a1["nuclei"].shape
    gshape = grid_shape or (int(round(h1 / G)), int(round(w1 / G)))
    to_grid = lambda a: ndi.zoom(ndi.gaussian_filter(a, G / UM / 2.0), (gshape[0] / a.shape[0], gshape[1] / a.shape[1]), order=1)
    tg = tissue_mask(to_grid(a1["nuclei"]))
    T1 = ndi.zoom(tg.astype(np.float32), (h1 / gshape[0], w1 / gshape[1]), order=1)[:h1, :w1]
    T1 = np.pad(T1, ((0, max(0, h1 - T1.shape[0])), (0, max(0, w1 - T1.shape[1]))))
    T1 = (T1 >= 0.5).astype(np.float32)
    out = {}
    for k, a in a1.items():
        a = np.maximum(a, 1.0)
        med = float(np.median(a[T1 > 0]))
        out[k + "_med"] = to_grid(ndi.gaussian_filter(np.log(a / med) * T1, 4.0 / UM))
        if k == "nuclei":
            B = norm_blur(a, T1, 150.0 / UM)
            out[k + "_loc"] = to_grid(ndi.gaussian_filter(np.log(a / np.maximum(B, 1.0)) * T1, 4.0 / UM))
    t = tg.astype(np.float32)
    X = np.stack([out["nuclei_med"], out["nuclei_loc"], out["neun_med"], out["p27_med"], t, np.ones_like(t), np.zeros_like(t)])
    X[:4] *= t
    return X.astype(np.float32), tg


def check():
    raw = tifffile.imread(RAW / "2018_05_22_s1_2_p27-0021/2018_05_22_s1_2_p27-0021_fused_crop.tif")
    Z = np.load(ROOT / "outputs/seg/data/s1_2.npz")
    Xt = Z["X"].astype(np.float32)
    X, tg = channels(raw, Xt.shape[1:])
    both = (Xt[4] > 0.5) & tg
    print("tissue Dice", 2 * both.sum() / (tg.sum() + (Xt[4] > 0.5).sum()))
    for c in range(4):
        print("channel", c, "corr", np.corrcoef(X[c][both], Xt[c][both])[0, 1].round(3),
              "mean", X[c][both].mean().round(3), Xt[c][both].mean().round(3), "sd", X[c][both].std().round(3), Xt[c][both].std().round(3))


def build():
    OUT.mkdir(parents=True, exist_ok=True)
    meta = []
    for name in NEW:
        raw = tifffile.imread(RAW / name / f"{name}_fused_crop.tif")
        X, tg = channels(raw)
        short = name.replace("2018_05_22_", "").split("_p27")[0]
        np.savez_compressed(OUT / f"{short}.npz", X=X.astype(np.float16))
        meta.append(dict(id=short, name=name, shape=list(tg.shape), tissue_mm2=round(float(tg.sum() * 16 / 1e6), 2)))
        print(meta[-1], flush=True)
    (OUT / "meta.json").write_text(json.dumps(meta, indent=0))


if __name__ == "__main__":
    {"check": check, "build": build}[sys.argv[1]]()
