"""
Layers on the H3K27me3 slides from DAPI alone (2026-11-28; the user: "there are also H3K27me3 stained sections in that folder
can you check those and see if you can segment on the dapi").

Sections (pages H3K27me3 = 647, NeuN = 488 (the user checked the images, 2026-11-28), DAPI; 20x, 0.5119 um/px):
  ~/Dropbox/images/edu_repeat/2018_05_22_h3k27me3_ezh2ko/<name>/<name>_fused_crop.tif   positions 1-5 (4 and 5 were 0-byte
      files until the user pulled them on 2026-11-28)
  ~/Dropbox/images/IF_AST_h3k27me3/s1, s2: whole sagittal sections stitched in Fiji (img_t1_z1_c1..3 = H3K27me3, 488,
      DAPI) = positions 1 and 2 uncropped (IGL Dice 0.97): a repeat check. Cut down to the cerebellum (cerebellum_mask). Position and genotype unknown.

    python3 scripts/h3k27_layers.py build     # -> outputs/seg/h3k27/<id>.npz, summary.json

Layers: the 4-fold network ensemble on DAPI only (seg_edu.inputs, use_neun=False), and on DAPI + NeuN, then edu_flatten.trim (debris, ML
outside the EGL = pia/meninges, crumbs). H3K27me3 per nucleus (DAPI maxima, 2.5 um disk, minus a floor = 5th percentile
in tissue): log(H3K27me3 / DAPI), median per layer minus the white-matter median.
"""
import json
import sys
from pathlib import Path

import numpy as np
import tifffile
import torch
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import seg_edu as SE  # noqa: E402
import edu_flatten as EF  # noqa: E402
import edu_layers_p27 as ELP  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/seg/h3k27"
RAW1 = Path.home() / "Dropbox/images/edu_repeat/2018_05_22_h3k27me3_ezh2ko"
RAW2 = Path.home() / "Dropbox/images/IF_AST_h3k27me3"
PX = 0.5119
GENO = {1: "cKO", 2: "cKO", 3: "WT", 4: "cKO", 5: "cKO"}
NAMES = {1: "EGL", 2: "ML", 3: "IGL", 4: "WM", 5: "rim"}


def sections():
    out = []
    for p in (1, 2, 3, 4, 5):
        f = sorted(RAW1.glob(f"2018_05_22_h3k27me3_{p}-*/*_fused_crop.tif"))
        if f and f[0].stat().st_size > 0:
            out.append(dict(id=f"h3_pos{p}", name=f[0].name.replace("_fused_crop.tif", ""), src=str(f[0]), pos=p, genotype=GENO[p], crop=False))
    for s in ("s1", "s2"):
        d = RAW2 / s
        if (d / "img_t1_z1_c3").exists():
            out.append(dict(id=f"h3_IF_AST_{s}", name=f"IF_AST_h3k27me3/{s}", src=str(d), pos=None, genotype=None, crop=True))
    return out


def load(s):
    if s["crop"]:
        return np.stack([tifffile.imread(Path(s["src"]) / f"img_t1_z1_c{c}") for c in (1, 2, 3)])
    return tifffile.imread(s["src"])


def segment(raw, neun=False):
    """the 4-fold ensemble on DAPI alone, or (neun=True) on DAPI + the NeuN page (p27 absent: a case the network was
    trained with)."""
    X, tg = SE.inputs(raw, dapi=2, neun=1, use_neun=neun)
    with torch.no_grad():
        P = SE.ensemble(X)
    L = np.argmax(P, 0).astype(np.uint8)
    L[~tg] = 0
    return X, tg, P, L


def cerebellum_mask(raw, link_um=200.0, grow_um=150.0, margin_um=50.0):
    """a whole sagittal section -> the cerebellum: on a first pass of the network, IGL pieces >= 0.005 mm2 grouped by
    single linkage (pieces within link_um of each other; the IGL of neighbouring folia is ~200-250 um apart), the group
    with the most IGL, its convex hull grown by grow_um (EGL, ML, meninges), on tissue. Returns the crop box (raw
    pixels), the mask on the raw crop and a report. Brainstem inside the hull (by the fourth ventricle) stays in. At
    250 um IF_AST s1 also takes in a glow above the section that the network reads as IGL."""
    from skimage.morphology import convex_hull_image
    X, tg, P, L = segment(raw)
    lab, n = ndi.label(L == 3)
    sz = np.bincount(lab.ravel()) * 16e-6
    sz[0] = 0
    keep = np.isin(lab, np.flatnonzero(sz >= 0.005))
    cl, m_ = ndi.label(ndi.binary_dilation(keep, iterations=int(link_um / 2 / 4.0)))
    area = np.bincount(cl[keep], minlength=m_ + 1)
    best = int(np.argmax(area))
    pieces = keep & (cl == best)
    hull = convex_hull_image(pieces)
    cb = ndi.binary_dilation(hull, iterations=int(grow_um / 4.0)) & tg
    cb = ndi.binary_fill_holes(cb)
    keep_n = len(np.unique(lab[pieces]))
    rows, cols = np.flatnonzero(cb.any(1)), np.flatnonzero(cb.any(0))
    gy, gx = (raw.shape[1] - 1) / (L.shape[0] - 1), (raw.shape[2] - 1) / (L.shape[1] - 1)
    m = int(margin_um / PX)
    box = [max(0, int(rows[0] * gy) - m), min(raw.shape[1], int(rows[-1] * gy) + m),
           max(0, int(cols[0] * gx) - m), min(raw.shape[2], int(cols[-1] * gx) + m)]
    yy = np.clip(np.round(np.arange(box[0], box[1]) / gy).astype(int), 0, L.shape[0] - 1)
    xx = np.clip(np.round(np.arange(box[2], box[3]) / gx).astype(int), 0, L.shape[1] - 1)
    return box, cb[np.ix_(yy, xx)], dict(igl_pieces=keep_n, igl_mm2=round(float(pieces.sum()) * 16e-6, 3), first_pass_mm2=round(float(tg.sum()) * 16e-6, 2), cerebellum_mm2=round(float(cb.sum()) * 16e-6, 2))


def h3_by_layer(raw, lab, tg, n_nuc=20000, seed=0):
    from skimage.feature import peak_local_max
    rng = np.random.default_rng(seed)
    pg = [ndi.gaussian_filter(raw[k].astype(np.float32), 0.5 / PX) for k in range(3)]
    T = ndi.zoom(tg.astype(np.float32), (raw.shape[1] / tg.shape[0], raw.shape[2] / tg.shape[1]), order=0)[:raw.shape[1], :raw.shape[2]] > 0.5
    floor = [float(np.percentile(p[::4, ::4][T[::4, ::4]], 5)) for p in pg]
    dp = peak_local_max(ndi.gaussian_filter(raw[2].astype(np.float32), 1.5 / PX), min_distance=int(3 / PX), threshold_rel=0.05)
    dp = dp[rng.permutation(len(dp))[:n_nuc]]
    R = int(np.ceil(2.5 / PX))
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
    disk = np.argwhere(np.hypot(yy, xx) * PX <= 2.5) - R
    dp = dp[(dp[:, 0] >= R) & (dp[:, 0] < raw.shape[1] - R) & (dp[:, 1] >= R) & (dp[:, 1] < raw.shape[2] - R)]
    m = [np.mean(p[dp[:, 0, None] + disk[None, :, 0], dp[:, 1, None] + disk[None, :, 1]], 1) - f for p, f in zip(pg, floor)]
    gy, gx = (lab.shape[0] - 1) / (raw.shape[1] - 1), (lab.shape[1] - 1) / (raw.shape[2] - 1)
    li = lab[np.clip(np.round(dp[:, 0] * gy).astype(int), 0, lab.shape[0] - 1), np.clip(np.round(dp[:, 1] * gx).astype(int), 0, lab.shape[1] - 1)]
    good = m[2] > 0.25 * np.median(m[2])
    out = {}
    for page, tag in ((0, "h3k27me3"), (1, "c488")):
        r = np.log(np.maximum(m[page], 1.0) / np.maximum(m[2], 1.0))
        ref = float(np.median(r[good & (li == 4)]))
        out[tag] = {NAMES[k]: round(float(np.median(r[good & (li == k)])) - ref, 2) for k in NAMES if (good & (li == k)).sum() >= 30}
        out[tag + "_low"] = {NAMES[k]: round(float(np.mean(r[good & (li == k)] - ref < np.log(0.25))), 3) for k in NAMES if (good & (li == k)).sum() >= 30}
    out["n"] = {NAMES[k]: int((good & (li == k)).sum()) for k in NAMES}
    return out


def build(only=None):
    OUT.mkdir(parents=True, exist_ok=True)
    old = {r["id"]: r for r in json.loads((OUT / "summary.json").read_text())} if only and (OUT / "summary.json").exists() else {}
    res = []
    for s in sections():
        if only and s["id"] not in only:
            if s["id"] in old:
                res.append(old[s["id"]])
            continue
        raw = load(s)
        box, cmask, m = None, None, None
        if s["crop"]:
            box, m, cmask = cerebellum_mask(raw)
            raw = raw[:, box[0]:box[1], box[2]:box[3]] * m[None].astype(raw.dtype)   # off the cerebellum = background
        X, tg, P, L = segment(raw)
        _, tis, rm = EF.trim(L)
        kept = tis & (L > 0)
        Lc = np.where(kept, L, 0).astype(np.uint8)
        lab = Lc.copy()
        lab[rm["outer_ml"]] = 5
        # page means by layer on the 4 um grid (log vs section median), for the 488 stain's identity
        Xs = [SE.SN.channels(np.stack([raw[k] * 0, raw[1] * 0 + 1, raw[k]]), L.shape)[0][0] for k in (0, 1)]
        pat = {tag: {NAMES[c]: round(float(np.median(x[Lc == c])), 2) for c in (1, 2, 3, 4)} for tag, x in zip(("h3k27me3", "c488"), Xs)}
        h3 = h3_by_layer(raw, lab, tg)
        # DAPI + NeuN (the 488 page is NeuN: the user, 2026-11-28), trimmed the same way
        Xn, tgn, Pn, Ln = segment(raw, neun=True)
        Ln = ELP.sparse_egl(Ln, Xn[1])             # with NeuN (as with p27) sparse meninges come out "EGL"
        _, tisn, rmn = EF.trim(Ln)
        keptn = tisn & (Ln > 0)
        Lcn = np.where(keptn, Ln, 0).astype(np.uint8)
        labn = Lcn.copy()
        labn[rmn["outer_ml"]] = 5
        h3n = h3_by_layer(raw, labn, tgn)
        nn = np.bincount(Lcn[keptn].ravel(), minlength=5)[1:5].astype(float)
        both = kept & keptn
        sparse = X[1] < -1.0                       # nuclei under exp(-1) of the local density: meninges, not EGL
        neun_rec = dict(conf=round(float(Pn.max(0)[tgn].mean()), 3), tissue_mm2=round(float(keptn.sum()) * 16e-6, 3),
                        rim_mm2=round(float(rmn["outer_ml"].sum()) * 16e-6, 3), agree_dapi=round(float(np.mean(Lcn[both] == Lc[both])), 3),
                        sparse_egl_mm2=round(float(((Lcn == 1) & sparse).sum()) * 16e-6, 4), sparse_egl_mm2_dapi=round(float(((Lc == 1) & sparse).sum()) * 16e-6, 4),
                        sparse_wm_mm2=round(float(((Lcn == 4) & sparse).sum()) * 16e-6, 4), sparse_wm_mm2_dapi=round(float(((Lc == 4) & sparse).sum()) * 16e-6, 4),
                        **{f"{k}_mm2": round(nn[i] * 16e-6, 3) for i, k in enumerate(("egl", "ml", "igl", "wm"))},
                        **{f"{k}_frac": round(nn[i] / nn.sum(), 3) for i, k in enumerate(("egl", "ml", "igl", "wm"))},
                        h3k27me3=h3n["h3k27me3"], h3k27me3_low=h3n["h3k27me3_low"])
        n = np.bincount(Lc[kept].ravel(), minlength=5)[1:5].astype(float)
        r = dict(s, box=box, crop_info=cmask, shape=list(L.shape), raw_shape=list(raw.shape[1:]), conf=round(float(P.max(0)[tg].mean()), 3),
                 tissue_mm2=round(float(kept.sum()) * 16e-6, 3), rim_mm2=round(float(rm["outer_ml"].sum()) * 16e-6, 3),
                 **{f"{k}_mm2": round(n[i] * 16e-6, 3) for i, k in enumerate(("egl", "ml", "igl", "wm"))},
                 **{f"{k}_frac": round(n[i] / n.sum(), 3) for i, k in enumerate(("egl", "ml", "igl", "wm"))},
                 layer_pattern=pat, **h3, neun=neun_rec)
        np.savez_compressed(OUT / f"{s['id']}.npz", X=X.astype(np.float16), L=L, Lc=Lc, lab=lab, P=P.astype(np.float16),
                            L_neun=Ln, Lc_neun=Lcn, lab_neun=labn, P_neun=Pn.astype(np.float16),
                            conf=P.max(0).astype(np.float16), box=np.array(box if box else [0, raw.shape[1], 0, raw.shape[2]]),
                            cmask=m if m is not None else np.zeros(0, bool))
        res.append(r)
        print(json.dumps({k: r[k] for k in ("id", "box", "conf", "tissue_mm2", "rim_mm2", "egl_frac", "ml_frac", "igl_frac", "wm_frac", "h3k27me3", "h3k27me3_low", "c488", "neun")}), flush=True)
    (OUT / "summary.json").write_text(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    if sys.argv[1] == "build":
        build(sys.argv[2:] or None)
