"""
EdU slides of the 2018_05_22 experiment (2026-11-27; the user: "start with the edu slides").

12 stitched 20x sections, ~/Dropbox/images/edu_repeat/edu/<dir>/<name>_fused_crop.tif, 3 pages at 0.5119 um/px:
page 0 = EdU (sparse bright nuclei), page 1 = p27 (488; first taken as NeuN, the user checked the images on 2026-11-28:
"it is P27 not neun"), page 2 = DAPI (checked with `channels` below). Inputs below still put page 1 in the NeuN slot; the
layers that are used (L_dapi) leave it out.

    python3 scripts/seg_edu.py channels          # which page is DAPI: network confidence under each assignment
    python3 scripts/seg_edu.py build             # network inputs + 4-model predictions -> outputs/seg/edu/
    python3 scripts/seg_edu.py count             # EdU+ nuclei per layer -> outputs/seg/edu/edu_counts.csv
"""
import csv
import json
import sys
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import seg_new as SN  # noqa: E402
import seg_unet as U  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RAW = Path.home() / "Dropbox/images/edu_repeat/edu"
OUT = ROOT / "outputs/seg/edu"
PX = 0.5119


def sections():
    out = []
    for d in sorted(RAW.glob("2018_05_22_*")):
        f = list(d.glob("*_fused_crop.tif"))
        if f:
            name = f[0].name.replace("_fused_crop.tif", "")
            short = name.replace("2018_05_22_", "").split("_EDU")[0].lower()
            out.append(dict(id="edu_" + short, name=name, path=str(f[0]), slide=int(short[1]), pos=int(short[3])))
    return out


def inputs(raw, dapi=2, neun=1, use_neun=True):
    """network inputs on the 4 um grid from an EdU slide: nuclei = DAPI page, NeuN page (optional), p27 = 0."""
    fake = np.stack([np.zeros_like(raw[0]), raw[neun], raw[dapi]])          # seg_new expects pages p27, NeuN, DAPI
    X, tg = SN.channels(fake)
    X[3] = 0.0                                                               # no p27 on these slides
    if not use_neun:
        X[2] = 0.0
        X[5] = 0.0
    return X, tg


_NETS = None


def nets():
    global _NETS
    if _NETS is None:
        _NETS = [U.load_net(ROOT / f"outputs/seg/models/fold{f}.pt") for f in range(4)]
    return _NETS


def ensemble(X):
    return sum(U.predict(n, X) for n in nets()) / len(nets())


def channels():
    """for a few sections: mean max class probability in tissue, layer fractions and agreement, per assignment."""
    for s in sections()[:4]:
        raw = tifffile.imread(s["path"])
        res = {}
        for tag, kw in (("dapi=2 neun=1", dict(dapi=2, neun=1)), ("dapi=1 neun=2", dict(dapi=1, neun=2)),
                        ("dapi=2 only", dict(dapi=2, neun=1, use_neun=False)), ("dapi=1 only", dict(dapi=1, neun=2, use_neun=False))):
            X, tg = inputs(raw, **kw)
            P = ensemble(X)
            L = np.argmax(P, 0)
            res[tag] = (L, tg)
            fr = [np.mean(L[tg] == c) for c in (1, 2, 3, 4)]
            print(s["id"], f"{tag:14s} conf {np.mean(P.max(0)[tg]):.3f}  EGL {fr[0]:.2f} ML {fr[1]:.2f} IGL {fr[2]:.2f} WM {fr[3]:.2f}", flush=True)
        a = res["dapi=2 neun=1"][0] == res["dapi=2 only"][0]
        b = res["dapi=1 neun=2"][0] == res["dapi=1 only"][0]
        tg = res["dapi=2 neun=1"][1]
        print(f"   agreement with / without the second stain: dapi=2 {a[tg].mean():.3f}   dapi=1 {b[tg].mean():.3f}", flush=True)


def edu_peaks(e1):
    """EdU+ candidates on the 1 um grid: local maxima (3 um apart) of the EdU page smoothed 1.5 um, height above a
    15 um background. Returns (rows, cols, heights)."""
    from skimage.feature import peak_local_max
    sm = ndi.gaussian_filter(e1, 1.5)
    d = sm - ndi.gaussian_filter(e1, 15)
    pk = peak_local_max(sm, min_distance=3)
    return pk[:, 0], pk[:, 1], d[pk[:, 0], pk[:, 1]], d


def threshold(h):
    """Otsu on log10 peak height (peaks above 3 units): the valley between background peaks and EdU+ nuclei."""
    from skimage.filters import threshold_otsu
    lh = np.log10(h[h > 3])
    return float(10 ** threshold_otsu(lh))


def build():
    OUT.mkdir(parents=True, exist_ok=True)
    meta = []
    for s in sections():
        raw = tifffile.imread(s["path"])
        X, tg = inputs(raw, dapi=2, neun=1)
        P = ensemble(X)
        L = np.argmax(P, 0).astype(np.uint8)
        L[~tg] = 0
        Xn = X.copy()
        Xn[2] = 0
        Xn[5] = 0
        L2 = np.argmax(ensemble(Xn), 0).astype(np.uint8)
        L2[~tg] = 0
        e1 = ndi.zoom(ndi.gaussian_filter(raw[0].astype(np.float32), 0.5 / PX), PX, order=1)
        r, c, h, d = edu_peaks(e1)
        sy, sx = L.shape[0] / e1.shape[0], L.shape[1] / e1.shape[1]
        gi = np.clip((r * sy).astype(int), 0, L.shape[0] - 1)
        gj = np.clip((c * sx).astype(int), 0, L.shape[1] - 1)
        T = threshold(h)
        # EdU+ area at 1 um mapped to the 4 um grid: fraction of each grid cell above T
        pos_area = ndi.zoom((d > T).astype(np.float32), (L.shape[0] / d.shape[0], L.shape[1] / d.shape[1]), order=1)
        edu_g = ndi.zoom(ndi.gaussian_filter(e1, 2.0), (L.shape[0] / e1.shape[0], L.shape[1] / e1.shape[1]), order=1)
        np.savez_compressed(OUT / f"{s['id']}.npz", X=X.astype(np.float16), L=L, L2=L2, conf=P.max(0).astype(np.float16),
                            pk=np.c_[gi, gj].astype(np.int32), pk_h=h.astype(np.float32), pk_um=np.c_[r, c].astype(np.int32),
                            pos_area=pos_area.astype(np.float16), edu_g=edu_g.astype(np.float16), T=T)
        agree = float(np.mean(L[tg] == L2[tg]))
        neun = [float(np.median(X[2][L == k])) if (L == k).any() else None for k in (1, 2, 3, 4)]
        m = dict(s, shape=list(L.shape), T=round(T, 1), n_peaks=int(len(h)), n_pos=int((h > T).sum()), agree_nuclei_only=round(agree, 3),
                 conf=round(float(np.mean(P.max(0)[tg])), 3), neun_by_class=[round(v, 2) if v is not None else None for v in neun])
        meta.append(m)
        print(json.dumps({k: m[k] for k in ("id", "T", "n_pos", "agree_nuclei_only", "conf", "neun_by_class")}), flush=True)
    (OUT / "meta.json").write_text(json.dumps(meta, indent=0))


# genotype by slide position: the lab notebook (p27_NeuN_Ezh2_cko_2024_1_09.Rmd, IF_AST) cut the block from the EdU-labelled
# animals 1-5; the same name_mapping as the p27 slides. The H3K27me3 slides agree for all five positions (h3k27_layers.py).
POS_GENOTYPE = {1: "cKO", 2: "cKO", 3: "WT", 4: "cKO", 5: "cKO"}


def count(scale=1.0):
    meta = json.loads((OUT / "meta.json").read_text())
    rows = []
    for m in meta:
        Z = np.load(OUT / f"{m['id']}.npz")
        L, pk, h, pa = Z["L"], Z["pk"], Z["pk_h"], Z["pos_area"].astype(np.float32)
        T = float(Z["T"]) * scale
        lab = L[pk[:, 0], pk[:, 1]]
        pos = (h > T) & (lab > 0)
        row = dict(id=m["id"], slide=m["slide"], pos=m["pos"], genotype_assumed=POS_GENOTYPE[m["pos"]], threshold=round(T, 1),
                   edu_total=int(pos.sum()), agree_nuclei_only=m["agree_nuclei_only"])
        tissue_mm2 = (L > 0).sum() * 16 / 1e6
        row["tissue_mm2"] = round(tissue_mm2, 3)
        for k, nm in ((1, "egl"), (2, "ml"), (3, "igl"), (4, "wm")):
            a = (L == k).sum() * 16 / 1e6
            n = int((pos & (lab == k)).sum())
            row[f"{nm}_mm2"] = round(a, 3)
            row[f"{nm}_edu"] = n
            row[f"{nm}_edu_per_mm2"] = round(n / a, 0) if a > 0 else None
            row[f"{nm}_edu_frac"] = round(n / max(pos.sum(), 1), 3)
            row[f"{nm}_pos_area"] = round(float(pa[L == k].mean()), 4) if a > 0 else None
        rows.append(row)
    with open(OUT / f"edu_counts{'' if scale == 1.0 else f'_x{scale}'}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)
    return rows


if __name__ == "__main__":
    if sys.argv[1] == "count":
        for sc in (1.0, 0.5, 2.0):
            rows = count(sc)
        rows = count(1.0)
        for r in rows:
            print({k: r[k] for k in ("id", "genotype_assumed", "edu_total", "egl_edu_frac", "egl_edu_per_mm2", "igl_edu_per_mm2", "egl_mm2")})
    else:
        {"channels": channels, "build": build}[sys.argv[1]]()
