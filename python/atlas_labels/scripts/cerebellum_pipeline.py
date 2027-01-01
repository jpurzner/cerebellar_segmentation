"""
Cerebellar layer segmentation and measurement, end to end in Python (2026-12-11; the user: "can you just attempt to
re-write the entire process into a single piece of code using python ... this is going to be hard to justify in the
methods, it would be easier to fix it").

One automatic pass per section, from the stitched panorama to the per-mouse statistics. No MATLAB, and no hand edits
to any section that is measured. The only curated data are the network's training labels.

  1. read      the stitched panorama (p27, NeuN and DAPI pages in the order the manifest gives), minus the camera
               offset (75 counts on the 12-bit 10x panoramas, x16 on the two stored stretched to 16 bit; 0 at 20x)
  2. inputs    the network's 7 channels on a 4 um grid (true um at both magnifications): DAPI against the section
               median and against its local 150 um mean, NeuN and p27 against the section median (log, 4 um
               smoothing), a tissue mask (Otsu on log DAPI, holes filled, pieces < 2 % of the largest dropped) and the
               stain-set flags (seg_new.channels, with the pixel size as a parameter)
  3. layers    the U-Net (seg_unet). A section whose mouse is in the training set is segmented by the network of the
               cross-validation fold that held that mouse out (out-of-fold), so no section is measured with a network
               that saw its mouse; any other section by the average of the four fold networks. Flip test-time
               augmentation; class = the most probable.
  4. clean     "EGL" with sparse nuclei (DAPI below e^-1 of its local 150 um mean) -> ML (edu_layers_p27.sparse_egl);
               specks of tissue < 0.05 mm2; "ML" outside the EGL (meninges: no straight ray within 100 um meets IGL
               or white matter before EGL or background), except pieces enclosed by tissue that border the ML (thick
               ML under the EGL, enclosed_ml_band); crumbs < 0.02 mm2 (edu_flatten.trim)
  5. flatten   edu_flatten.flatten_core: fissure cuts down the fused EGL, placed on the pia at the DAPI minimum
               between the two EGLs; one clockwise line along the outer face of the EGL in 2 um steps; columns at
               right angles (streamlines of the smoothed signed distance), 2 um apart, sampled every 2 um to 300 um;
               find-repair-repeat on the strip's error signs (loops, EGL far too deep, abnormal ML, columns that never
               reach the IGL, closed patches, fused bands, extra pieces), up to 4 rounds, the least-error pass kept
  6. strips    the raw stains sampled on the columns (1 um smoothing)
  7. measure   per column with EGL at the top and labels EGL -> ML -> IGL, reaching the IGL top, >= 50 um from a
               flattening error sign (quant_layers.column_layers: <= 40 um of leading unassigned skipped, gaps <= 4 um
               in the EGL and <= 8 um in the IGL closed; the IGL's lower edge is not required, 2026-12-12): EGL and
               ML thickness; mean stain per layer, the EGL also as its outer and inner half, the IGL to its bottom or
               the column's end; the p27+ inner EGL (p27, smoothed 2 um in depth, past half way from the section's ML
               level to its IGL level; 0.4 and 0.6 as checks; superseded by step 7b); section value = 10 % trimmed mean over columns (and
               median); layer areas on the cleaned 4 um grid; IGL size = IGL area / surface length (IGL_area_per_mm)
  7b. split    outer and inner EGL (egl_split, 2026-12-21): one p27 boundary per column, solved along the surface, on the
               local p27 scale from the ML (0) to the IGL (1); written back to the 4 um label map (grid7: 2 outer, 6 inner
               EGL); thickness, area per surface length and area share of each
  8. stats     per-mouse means; cKO - WT by least squares with genotype and litter as factors (figstyle.tests)

    python3 scripts/cerebellum_pipeline.py check                # network inputs from the raw vs the training inputs
    python3 scripts/cerebellum_pipeline.py run [id ...]         # -> outputs/pipeline/<id>.npz, sections.csv
    python3 scripts/cerebellum_pipeline.py run --reuse-net      # steps 4-8 only, on the saved network output
    python3 scripts/cerebellum_pipeline.py split                # step 7b alone -> outputs/pipeline/egl_split
    python3 scripts/cerebellum_pipeline.py stats                # -> outputs/pipeline/stats.csv
    python3 scripts/cerebellum_pipeline.py compare              # against the curated-label results (outputs/quant)
    python3 scripts/cerebellum_pipeline.py quant                # figure inputs -> outputs/pipeline/quant (profiles, columns)
    python3 scripts/cerebellum_pipeline.py nuclei               # ML nuclei on the pipeline labels -> outputs/pipeline/quant
    QUANT_SRC=pipeline python3 scripts/quant_figures.py         # the quant figures from the pipeline -> figures/quant_pipeline
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from scipy.stats import trim_mean

sys.path.insert(0, str(Path(__file__).parent))
import edu_flatten as EF  # noqa: E402
import quant_layers as QL  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
# PIPELINE_TAG: a separate output folder (outputs/pipeline_<tag>), for tests; PIPELINE_TTA=0: no flip averaging in
# the network (a small perturbation for the stability test); PIPELINE_V1=1: the first version (no outside-the-
# cerebellum removal, no error-column exclusion), for the before / after comparison
TAG = os.environ.get("PIPELINE_TAG", "")
TTA = os.environ.get("PIPELINE_TTA", "1") != "0"
V1 = os.environ.get("PIPELINE_V1", "0") == "1"
# PIPELINE_NET=ensemble: every section by the average of the four fold networks (a check on network-specific bias;
# sections whose mouse was in training are then segmented partly in-sample)
ENSEMBLE = os.environ.get("PIPELINE_NET", "") == "ensemble"
OUT = ROOT / ("outputs/pipeline" + (f"_{TAG}" if TAG else ""))
NET = OUT / "net"
ERR_PAD_UM = 50.0                            # columns this close to a flattening error sign are not measured
IGL_WIN_UM = 40.0                            # the IGL part of the layer-coordinate profiles: its first 40 um
GRID = 4.0                                   # um per network grid cell (true)
STEP = EF.STEP                               # um between columns and between strip samples (true)
RAW20 = Path.home() / "Dropbox/images/edu_repeat/p27"
RAW10 = Path.home() / "Dropbox/images/2017_05_18_p27_p7_ezh2_cko"
SB10 = Path.home() / "Dropbox/imaging_analysis/cerebellar_segmentation/python/matlab_anomaly_10x/sandbox"
PIEGL = (0.5, 0.4, 0.6)

# edu_flatten reads the network layers through these (set at import, so pool workers get them too)
EF.EDU = NET
EF.OUT = OUT
EF.layers = lambda id_: np.load(NET / f"{id_}.npz")["L"]
EF.prob = lambda id_: np.load(NET / f"{id_}.npz")["P"].astype(np.float32)


def enclosed_ml_band(g, tis, out, min_ml=0.25):
    """pieces of the meninges trim (edu_flatten.outer_ml) that are ML, not meninges: enclosed by the tissue that is
    kept and bordering the kept ML (>= min_ml of the cells around them). Where the ML is thicker than the trim's
    100 um reach (the 10x sections, ~85 um and more), the ML just under the EGL has no straight ray to the IGL within
    100 um and was cut out as a band between EGL and ML (the user saw it as debris there, 2026-12-11). Real meninges
    touch the outside, or lie between two EGLs in a fissure (bordering EGL, not ML). A 200 um reach also removed the
    band but kept meninges next to gaps in the EGL and made the 20x flattening worse (s1_4 error 4.0 -> 11.7 mm)."""
    holes = ndi.binary_fill_holes(tis) & out
    lab, n = ndi.label(holes)
    if not n:
        return np.zeros_like(out)
    ring = ndi.binary_dilation(holes, iterations=1) & ~holes
    nb = ndi.grey_dilation(lab, size=(3, 3)) * ring
    tot = np.bincount(nb.ravel(), minlength=n + 1).astype(float)
    ml = np.bincount(nb[g == 3].ravel(), minlength=n + 1).astype(float)
    share = ml / np.maximum(tot, 1)
    share[0] = 0
    return np.isin(lab, np.flatnonzero(share >= min_ml))


_TRIM = EF.trim


def outside_cerebellum(g, tis, barrier_cells=2, min_igl_frac=0.02):
    """tissue cut off from the inside of the cerebellum by the EGL (2026-12-11; the user: "the tissue above outside
    of the cerebellum that is labeled as ML or deep white matter"): flood the tissue from the IGL without crossing
    the EGL (grown by barrier_cells, 8 um, to close small gaps); tissue the flood does not reach, apart from the EGL
    itself, is outside. Inside = the pieces holding >= min_igl_frac of the IGL; the strip of barrier cells takes the
    side of its nearest tissue."""
    egl = g == 2
    bar = ndi.binary_dilation(egl, iterations=barrier_cells)
    region = tis & ~bar
    lab, n = ndi.label(region)
    if not n:
        return np.zeros_like(tis)
    igl = np.bincount(lab[(g == 4) & region].ravel(), minlength=n + 1).astype(float)
    igl[0] = 0
    inside = np.flatnonzero(igl >= min_igl_frac * igl.sum())
    idx = ndi.distance_transform_edt(lab == 0, return_distances=False, return_indices=True)
    near = lab[idx[0], idx[1]]
    return tis & ~egl & (near > 0) & ~np.isin(near, inside)


def trim(L):
    """edu_flatten.trim, then the enclosed ML band put back as ML (enclosed_ml_band), then the tissue outside the
    cerebellum taken out (outside_cerebellum)."""
    g, tis, rm = _TRIM(L)
    k = enclosed_ml_band(g, tis, rm["outer_ml"])
    g = g.copy()
    g[k] = 3
    tis = tis | k
    o = outside_cerebellum(g, tis) if not V1 else np.zeros_like(tis)
    g[o] = 0
    return g, tis & ~o, dict(rm, outer_ml=rm["outer_ml"] & ~k, ml_band=k, outside=o)


EF.trim = trim                               # edu_flatten.grids calls trim(); every trim here goes through this


# ------------------------------------------------------------------------------------------------------ manifest
def _20x(short, folder):
    return dict(id=short, path=str(RAW20 / folder / f"{folder}_fused_crop.tif"), pages=dict(p27=0, neun=1, dapi=2), px=0.5119)


def _10x(short, path):
    return dict(id=short, path=str(path), pages=dict(p27=0, dapi=1, neun=2), px=1.0239)


SECTIONS = [
    # 2018 litter, 20x: slide s1-s3, position 1-5 = mouse (1, 2, 4, 5 cKO; 3 WT)
    _20x("s1_2", "2018_05_22_s1_2_p27-0021"), _20x("s1_3", "2018_05_22_s1_3_p27-0019"), _20x("s1_4", "2018_05_22_s1_4_p27-0020"),
    _20x("s1_5", "2018_05_22_s1_5_p27-0018"), _20x("s2_1", "2018_05_22_s2_1_p27-0023"), _20x("s2_2", "2018_05_22_s2_2_p27"),
    _20x("s2_3", "2018_05_22_s2_3_p27-0025"), _20x("s2_4", "2018_05_22_s2_4_p27-0024"), _20x("s2_5", "2018_05_22_s2_5_p27-0026"),
    _20x("s3_1", "2018_05_22_s3_1_p27-0002"), _20x("s3_2", "2018_05_22_s3_2_p27-0001"), _20x("s3_3", "2018_05_22_s3_3_p27-0005"),
    _20x("s3_4", "2018_05_22_s3_4_p27-0004"), _20x("s3_5", "2018_05_22_s3_5_p27-0006"),
    # 2017 litter, 10x: the letter = the mouse (A, B, E cKO; C, F, G WT). s4_A and s4_C: the copies the MATLAB step
    # read (their stitched originals in images/2017_06_06 are empty files in this Dropbox)
    _10x("s4_A", SB10 / "s4_A_p27_native.tif"), _10x("s4_C", SB10 / "s4_C_p27_native.tif"),
    _10x("s4_F", RAW10 / "s4_F_p27_merge_crop.tif"), _10x("s5_A", RAW10 / "s5_A_p27_cor_merge_crop.tif"),
    _10x("s5_B", RAW10 / "s5_B_p27_cor_merge_crop.tif"), _10x("s5_C", RAW10 / "s5_C_p27_cor_merge_crop.tif"),
    _10x("s5_E", RAW10 / "s5_E_p27_cor_merge_crop.tif"), _10x("s5_F", RAW10 / "s5_F_p27_cor_merge_crop.tif"),
    _10x("s5_G", RAW10 / "s5_G_p27_cor_merge_crop.tif"), _10x("s6_C", RAW10 / "s6_CC_p27_merge_crop.tif"),
    _10x("s6_G", RAW10 / "s6_G_p27_merge_crop.tif"),
]
CURATED = ["s1_2", "s1_4", "s1_5", "s2_2", "s2_4", "s2_5", "s3_2", "s3_5", "s4_A", "s4_C", "s4_F", "s5_A", "s5_B", "s5_C",
           "s5_E", "s5_F", "s5_G", "s6_C", "s6_G"]
for _s in SECTIONS:
    _s["animal"], _s["genotype"], _s["imaging"] = QL.genotype(_s["id"])
    _s["curated"] = _s["id"] in CURATED


def meta(id_):
    return next(s for s in SECTIONS if s["id"] == id_)


# ------------------------------------------------------------------------------------------------------ 1-2 read, inputs
def image_shape(s):
    """(H, W) of a section's image, read from the TIFF header only."""
    with tifffile.TiffFile(s["path"]) as t:
        sh = t.series[0].shape
    return int(sh[-2]), int(sh[-1])


def read(s):
    """(p27, NeuN, DAPI) as float32, camera offset subtracted."""
    raw = tifffile.imread(s["path"])
    A = np.stack([raw[s["pages"][k]] for k in ("p27", "neun", "dapi")]).astype(np.float32)
    off = 0.0
    if s["imaging"] == "10x":
        off = 75.0 * (16 if A.max() > 20000 else 1)
    return np.maximum(A - off, 0.0), off


def _norm_blur(a, mask, sigma):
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


def inputs(A, px, grid_shape=None):
    """A = (p27, NeuN, DAPI) at px um/px -> X (7, h, w) on the 4 um grid and the tissue mask (seg_new.channels)."""
    z1 = px / 1.0
    S = dict(nuclei=A[2], neun=A[1], p27=A[0])
    a1 = {k: ndi.zoom(ndi.gaussian_filter(v, 0.5 / px), z1, order=1) for k, v in S.items()}
    h1, w1 = a1["nuclei"].shape
    gshape = grid_shape or (int(round(h1 / GRID)), int(round(w1 / GRID)))
    to_grid = lambda a: ndi.zoom(ndi.gaussian_filter(a, GRID / 2.0), (gshape[0] / a.shape[0], gshape[1] / a.shape[1]), order=1)
    tg = tissue_mask(to_grid(a1["nuclei"]))
    T1 = ndi.zoom(tg.astype(np.float32), (h1 / gshape[0], w1 / gshape[1]), order=1)[:h1, :w1]
    T1 = np.pad(T1, ((0, max(0, h1 - T1.shape[0])), (0, max(0, w1 - T1.shape[1]))))
    T1 = (T1 >= 0.5).astype(np.float32)
    out = {}
    for k, a in a1.items():
        a = np.maximum(a, 1.0)
        med = float(np.median(a[T1 > 0]))
        out[k + "_med"] = to_grid(ndi.gaussian_filter(np.log(a / med) * T1, 4.0))
        if k == "nuclei":
            B = _norm_blur(a, T1, 150.0)
            out[k + "_loc"] = to_grid(ndi.gaussian_filter(np.log(a / np.maximum(B, 1.0)) * T1, 4.0))
    t = tg.astype(np.float32)
    X = np.stack([out["nuclei_med"], out["nuclei_loc"], out["neun_med"], out["p27_med"], t, np.ones_like(t), np.zeros_like(t)])
    X[:4] *= t
    return X.astype(np.float32), tg


# ------------------------------------------------------------------------------------------------------ 3-4 layers, clean
_NETS = {}


def net(f):
    import seg_unet as U
    if f not in _NETS:
        _NETS[f] = U.load_net(ROOT / f"outputs/seg/models/fold{f}.pt")
    return _NETS[f]


def held_out_fold(animal):
    import seg_unet as U
    return next((f for f, (animals, _) in U.FOLDS.items() if animal in animals), None)


def layers(X, animal):
    """class probabilities: the fold network that held the mouse out, else the four averaged; and which was used."""
    import seg_unet as U
    f = None if ENSEMBLE else held_out_fold(animal)
    if f is not None:
        return U.predict(net(f), X, tta=TTA), f"fold {f} (mouse held out)"
    how = "4 folds averaged" + (" (all sections)" if ENSEMBLE else " (mouse not in training)")
    return sum(U.predict(net(k), X, tta=TTA) for k in range(4)) / 4, how


def segment(id_):
    """steps 1-4 for one section -> outputs/pipeline/net/<id>.npz (X, L = argmax with the sparse-EGL rule, P, tissue)."""
    import edu_layers_p27 as ELP
    s = meta(id_)
    A, off = read(s)
    X, tg = inputs(A, s["px"])
    P, how = layers(X, s["animal"])
    L = np.argmax(P, 0).astype(np.uint8)
    L[~tg] = 0
    L = ELP.sparse_egl(L, X[1])
    NET.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(NET / f"{id_}.npz", X=X.astype(np.float16), L=L, P=P.astype(np.float16), tissue=tg)
    return dict(id=id_, network=how, offset=off, grid=list(L.shape), conf=round(float(P.max(0)[tg].mean()), 3))


# ------------------------------------------------------------------------------------------------------ 5-7 flatten, measure
def measure(id_, P, S, g, extras=False):
    """section values from the strip labels P["L"] and stains S.
    Measured columns (cnt): on the outer surface (not a cut face: allen_flatten.cut_surface), EGL at the top, then ML, reaching the IGL top, and not
    within 50 um of a flattening error sign. The IGL's lower edge is not required: it lies past the column's end (300 um
    or the folium midline) wherever the IGL is thickest, mostly at folium tips, and requiring it dropped 49 % of the WT
    surface but 35 % of the cKO (2026-12-12), measuring the WT IGL only where it is thin. So EGL and ML thickness are
    10 % trimmed means over the measured columns, and the IGL's size is its area per mm of surface (IGL_area_per_mm:
    IGL area / surface length = mean IGL thickness seen from the surface). The IGL band of a column runs from the IGL top
    to its bottom or the column's end. IGL thickness over the columns where the IGL also ends (the earlier rule,
    quant_layers.section) is kept as IGL_thick_complete_tm_um, a check only.
    extras=True also returns the figure inputs (depth and layer profiles, per-column values) and adds the label checks
    (stain-only boundaries, ML-to-IGL scaled stains)."""
    s = meta(id_)
    L, valid = P["L"], P["valid"]
    C = QL.column_layers(L, valid, STEP)
    errc = np.zeros(len(L), bool)
    for v in P["err"].values():
        errc |= np.asarray(v, bool)
    reach = (C["lead"] >= 0) & (C["it"] > C["eb"])          # EGL at the top, IGL top reached
    if not V1:                                             # columns near a flattening error sign are not measured
        errc = ndi.binary_dilation(errc, iterations=int(ERR_PAD_UM / STEP))
        cnt = P["req"] & reach & ~errc
    else:                                                  # the first version: complete columns, no error exclusion
        cnt = P["req"] & C["complete"]
    full = cnt & C["complete"]                             # ... and the IGL ends inside the column (earlier rule)
    N, Dn = L.shape
    k = np.arange(Dn)[None, :]
    lead, eb, it, ib = (C[x][:, None] for x in ("lead", "eb", "it", "ib"))
    mid = (lead + eb) // 2
    bands = {"oEGL": (k >= lead) & (k < mid), "iEGL": (k >= mid) & (k < eb), "EGL": (k >= lead) & (k < eb),
             "ML": (k >= eb) & (k < it), "IGL": (k >= it) & (k < ib)}
    th = {"EGL": (C["eb"] - C["lead"]) * STEP, "ML": (C["it"] - C["eb"]) * STEP, "IGL": (C["ib"] - C["it"]) * STEP}
    req = P["req"]
    nreq = max(req.sum(), 1)
    row = dict(section=id_, animal=s["animal"], genotype=s["genotype"], imaging=s["imaging"], curated=s["curated"],
               line_mm=round(N * STEP / 1000, 2), covered_mm=round(req.sum() * STEP / 1000, 2),
               counted_mm=round(cnt.sum() * STEP / 1000, 2), counted_frac=round(float(cnt.sum() / nreq), 3),
               err_cols_frac=round(float((errc & req).sum() / nreq), 3),
               # why surface is not measured, and how much of it the earlier rule kept
               nocount_no_egl_frac=round(float((req & (C["lead"] < 0)).sum() / nreq), 3),
               nocount_no_igl_frac=round(float((req & (C["lead"] >= 0) & ~(C["it"] > C["eb"])).sum() / nreq), 3),
               nocount_near_error_frac=round(float((req & reach & errc).sum() / nreq), 3),
               complete_frac=round(float(full.sum() / nreq), 3),
               igl_bottom_unseen_frac=round(float((cnt & ~C["complete"]).sum() / nreq), 3))
    for ly in ("EGL", "ML"):
        row[f"{ly}_thick_um"] = round(float(np.median(th[ly][cnt])), 1)
        row[f"{ly}_thick_tm_um"] = round(float(trim_mean(th[ly][cnt], 0.1)), 2)
    row["IGL_thick_complete_um"] = round(float(np.median(th["IGL"][full])), 1) if full.any() else np.nan
    row["IGL_thick_complete_tm_um"] = round(float(trim_mean(th["IGL"][full], 0.1)), 2) if full.any() else np.nan
    for st, A in S.items():
        A = np.nan_to_num(A)
        for ly, m in bands.items():
            mm = m & valid & cnt[:, None]
            v = np.where(mm, A, 0).sum(1) / np.maximum(mm.sum(1), 1)
            row[f"{st}_{ly}"] = round(float(np.nanmedian(np.where(mm.any(1), v, np.nan))), 1)
        for ly in ("oEGL", "iEGL", "EGL", "ML", "IGL"):
            row[f"{st}_{ly}_rel_ML"] = round(row[f"{st}_{ly}"] / max(row[f"{st}_ML"], 1e-6), 3)
    p27n = (ndi.gaussian_filter1d(np.nan_to_num(S["p27"]), 2.0 / STEP, axis=1) - row["p27_ML"]) / max(row["p27_IGL"] - row["p27_ML"], 1e-6)
    egl = bands["EGL"] & valid & cnt[:, None]
    piegl = {}
    for thr in PIEGL:
        pos = (egl & (p27n >= thr)).sum(1) * STEP
        piegl[thr] = pos
        tag = "" if thr == PIEGL[0] else f"_{int(thr * 100)}"
        row[f"iEGLp27{tag}_thick_um"] = round(float(np.median(pos[cnt])), 1)
        row[f"oEGLp27{tag}_thick_um"] = round(float(np.median((th["EGL"] - pos)[cnt])), 1)
        row[f"iEGLp27{tag}_frac"] = round(float(np.median((pos / np.maximum(th["EGL"], STEP))[cnt])), 3)
        if thr == PIEGL[0]:
            row["iEGLp27_thick_tm_um"] = round(float(trim_mean(pos[cnt], 0.1)), 2)
            row["oEGLp27_thick_tm_um"] = round(float(trim_mean((th["EGL"] - pos)[cnt], 0.1)), 2)
    for code, ly in ((2, "EGL"), (3, "ML"), (4, "IGL"), (5, "WM")):
        row[f"{ly}_area_mm2"] = round(float((g == code).sum() * GRID ** 2 / 1e6), 4)
    tot = sum(row[f"{ly}_area_mm2"] for ly in ("EGL", "ML", "IGL", "WM"))
    row["layers_area_mm2"] = round(tot, 4)
    for ly in ("EGL", "ML", "IGL", "WM"):
        row[f"{ly}_area_frac"] = round(row[f"{ly}_area_mm2"] / max(tot, 1e-9), 4)
        row[f"{ly}_area_per_mm"] = round(row[f"{ly}_area_mm2"] / max(row["covered_mm"], 1e-9) * 1000, 1)   # um
    if not extras:
        return row
    return _extras(row, C, cnt, full, S, bands, th, piegl, valid)


def _extras(row, C, cnt, full, S, bands, th, piegl, valid):
    """the rest of quant_layers.section on the pipeline's strips: profiles, per-column values, label checks."""
    N, Dn = valid.shape
    for st in S:
        for ly in ("oEGL", "iEGL", "EGL", "ML", "IGL"):
            row[f"{st}_{ly}_ml_igl"] = round((row[f"{st}_{ly}"] - row[f"{st}_ML"]) / max(row[f"{st}_IGL"] - row[f"{st}_ML"], 1e-6), 3)
    colmean = {}
    for st, A in S.items():
        A0 = np.nan_to_num(A)
        for ly, m in bands.items():
            mm = m & valid & cnt[:, None]
            v = np.where(mm, A0, 0).sum(1) / np.maximum(mm.sum(1), 1)
            colmean[(st, ly)] = np.where(mm.any(1), v, np.nan).astype(np.float32)
    # depth profiles from the surface and in layer coordinates, median over the measured columns: NBIN bins across the
    # EGL and across the ML (each scaled to its thickness in the column), then the IGL's first IGL_WIN_UM below its top
    # in NBIN bins (its lower edge is often past the column's end; samples past an IGL bottom are left out)
    nd = int(QL.DMAX_UM / STEP)
    nb = QL.NBIN
    win = IGL_WIN_UM / STEP
    prof = {}
    rows_c = np.flatnonzero(cnt)
    for st, A in S.items():
        Pd = np.full((len(rows_c), nd), np.nan, np.float32)
        Q = np.full((len(rows_c), 3 * nb), np.nan, np.float32)
        for j, i in enumerate(rows_c):
            a = C["lead"][i]
            seg = A[i, a:min(a + nd, C["end"][i])]
            Pd[j, :len(seg)] = seg
            for q, (lo, hi) in enumerate(((C["lead"][i], C["eb"][i]), (C["eb"][i], C["it"][i]))):
                if hi - lo < 2:
                    continue
                u = (np.arange(nb) + 0.5) / nb * (hi - lo) + lo
                Q[j, q * nb:(q + 1) * nb] = np.interp(u, np.arange(lo, hi) + 0.5, A[i, lo:hi])
            lo, hi = C["it"][i], C["ib"][i]
            u = (np.arange(nb) + 0.5) / nb * win + lo
            inside = u < hi
            if hi - lo >= 2 and inside.any():
                Q[j, 2 * nb:][inside] = np.interp(u[inside], np.arange(lo, hi) + 0.5, A[i, lo:hi])
        enough = np.isfinite(Pd).sum(0) >= max(20, 0.2 * len(rows_c))
        prof[f"depth_{st}"] = np.where(enough, np.nanmedian(Pd, 0), np.nan).astype(np.float32)
        prof[f"layer_{st}"] = np.nanmedian(Q, 0).astype(np.float32)
    # stain-only boundaries (a check on the labels): EGL bottom where DAPI falls past half way from the section's EGL
    # level to its ML level, IGL top where NeuN rises past half way from ML to IGL, each held >= 4 um
    sm = lambda a: ndi.gaussian_filter1d(np.nan_to_num(a), 2.0 / STEP, axis=1)
    dn = (sm(S["DAPI"]) - row["DAPI_ML"]) / max(row["DAPI_EGL"] - row["DAPI_ML"], 1e-6)
    nn = (sm(S["NeuN"]) - row["NeuN_ML"]) / max(row["NeuN_IGL"] - row["NeuN_ML"], 1e-6)
    hold = max(1, round(4 / STEP))
    low = ndi.minimum_filter1d((dn < 0.5).astype(np.uint8), hold, axis=1, origin=-(hold // 2)) > 0
    high = ndi.minimum_filter1d((nn > 0.5).astype(np.uint8), hold, axis=1, origin=-(hold // 2)) > 0
    ebs, its = np.full(N, -1), np.full(N, -1)
    for i in rows_c:
        a, e = C["lead"][i], C["end"][i]
        w = np.flatnonzero(low[i, a:e])
        if len(w):
            ebs[i] = a + w[0]
            v = np.flatnonzero(high[i, ebs[i]:e])
            if len(v):
                its[i] = ebs[i] + v[0]
    okst = cnt & (ebs >= 0) & (its > ebs)
    row["stain_counted_frac"] = round(float(okst.sum() / max(cnt.sum(), 1)), 3)
    row["EGL_stain_thick_tm_um"] = round(float(trim_mean(((ebs - C["lead"]) * STEP)[okst], 0.1)), 2)
    row["ML_stain_thick_tm_um"] = round(float(trim_mean(((its - ebs) * STEP)[okst], 0.1)), 2)
    row["IGLtop_depth_tm_um"] = round(float(trim_mean(((C["it"] - C["lead"]) * STEP)[cnt], 0.1)), 2)
    row["IGLtop_stain_depth_tm_um"] = round(float(trim_mean(((its - C["lead"]) * STEP)[okst], 0.1)), 2)
    row["EGL_stain_label_r"] = round(float(np.corrcoef(((ebs - C["lead"]) * STEP)[okst], th["EGL"][okst])[0, 1]), 3)
    row["ML_stain_label_r"] = round(float(np.corrcoef(((its - ebs) * STEP)[okst], th["ML"][okst])[0, 1]), 3)
    cols = dict(thick_EGL=th["EGL"], thick_ML=th["ML"], thick_IGL=th["IGL"], counted=cnt, complete=full, thick_iEGLp27=piegl[PIEGL[0]],
                **{f"{st}_{ly}": v for (st, ly), v in colmean.items()})
    return row, prof, cols


def flatten_measure(id_):
    """steps 5-7 for one section (after segment)."""
    t0 = time.time()
    res, P = EF.flatten_core(id_)
    s = meta(id_)
    A, _ = read(s)
    gshape = P["g"].shape
    H, W = A.shape[1:]
    sy, sx = (H - 1) / (gshape[0] - 1), (W - 1) / (gshape[1] - 1)
    N, Dn = P["valid"].shape
    pts = np.stack([P["X"][..., 0].ravel() * sy, P["X"][..., 1].ravel() * sx])
    S = {}
    for k_, p in (("p27", 0), ("NeuN", 1), ("DAPI", 2)):
        a = ndi.gaussian_filter(A[p], 1.0 / s["px"])
        S[k_] = np.where(P["valid"], ndi.map_coordinates(a, pts, order=1, mode="nearest").reshape(N, Dn), np.nan).astype(np.float32)
        del a
    del A
    g, tis, rm = EF.trim(np.load(NET / f"{id_}.npz")["L"])
    row, prof, cols = measure(id_, P, S, g, extras=True)
    (OUT / "quant" / "parts").mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT / "quant" / "parts" / f"{id_}.npz", **{f"prof__{k}": v for k, v in prof.items()},
                        **{f"col__{k}": v for k, v in cols.items()})
    row.update(err_um=res["err_um_final"], egl_continuous=res["egl_continuous"], igl_present=res["igl_present"],
               rim_mm2=round(float(rm["outer_ml"].sum() * GRID ** 2 / 1e6), 3), outside_mm2=round(float(rm["outside"].sum() * GRID ** 2 / 1e6), 3),
               seconds=round(time.time() - t0, 1))
    np.savez_compressed(OUT / f"{id_}.npz", Q=P["Q"].astype(np.float32), n=P["n"].astype(np.float32), piece=P["piece"],
                        X=P["X"].astype(np.float32), valid=P["valid"], ok=P["req"], cs=P["cs"], L=P["L"], g=P["g"], mid=P["mid"],
                        cut=P["cut"], **{f"err_{k}": v for k, v in P["err"].items()}, grid_labels=g,
                        **{f"S_{k}": v.astype(np.float16) for k, v in S.items()})
    print(json.dumps({k: row[k] for k in ("section", "genotype", "imaging", "err_um", "counted_frac", "EGL_thick_tm_um", "ML_thick_tm_um",
                                          "IGL_area_per_mm", "iEGLp27_thick_tm_um", "seconds")}), flush=True)
    return row


def run(ids=None, procs=int(os.environ.get("PIPELINE_PROCS", "9")), reuse=False):
    from multiprocessing import Pool
    ids = ids or [s["id"] for s in SECTIONS]
    OUT.mkdir(parents=True, exist_ok=True)
    seg = []
    prev = pd.read_csv(OUT / "sections.csv").set_index("section") if reuse and (OUT / "sections.csv").exists() else None
    for id_ in ids:                                        # the network on the GPU, one section at a time
        if prev is not None and id_ in prev.index and (NET / f"{id_}.npz").exists():
            r = prev.loc[id_]
            seg.append(dict(id=id_, network=r["network"], offset=float(r["offset"]), grid=r["grid"], conf=float(r["conf"])))
            continue
        seg.append(segment(id_))
        print(json.dumps(seg[-1]), flush=True)
    with Pool(min(procs, len(ids))) as pool:
        rows = pool.map(flatten_measure, ids, chunksize=1)
    df = pd.DataFrame(rows).merge(pd.DataFrame(seg).rename(columns={"id": "section"}), on="section")
    f = OUT / "sections.csv"
    if f.exists() and len(ids) < len(SECTIONS):           # partial run: replace those rows
        old = pd.read_csv(f)
        df = pd.concat([old[~old.section.isin(ids)], df], ignore_index=True)
    df.sort_values("section").to_csv(f, index=False)
    if not TAG:                                            # step 7b on all sections
        import egl_split
        egl_split.run()
        df = pd.read_csv(f)
    return df


# ------------------------------------------------------------------------------------------------------ 8 stats
# main: EGL_thick_tm_um, ML_thick_tm_um, IGL_area_per_mm; the rest are parts, areas, stains and checks
MEASURES = ["EGL_thick_tm_um", "oEGL_thick_tm_um", "iEGL_thick_tm_um", "ML_thick_tm_um", "IGL_area_per_mm", "iEGL_frac",
            "oEGL_area_per_mm", "iEGL_area_per_mm", "oEGL_area_frac", "iEGL_area_frac", "iEGLp27_thick_tm_um", "oEGLp27_thick_tm_um", "iEGLp27_frac",
            "EGL_area_mm2", "ML_area_mm2", "IGL_area_mm2", "WM_area_mm2", "EGL_area_frac", "ML_area_frac", "IGL_area_frac", "WM_area_frac",
            "p27_iEGL_rel_ML", "p27_oEGL_rel_ML", "p27_IGL_rel_ML", "NeuN_IGL_rel_ML", "DAPI_EGL_rel_ML", "DAPI_iEGL_rel_ML", "DAPI_IGL_rel_ML",
            "EGL_thick_um", "ML_thick_um", "EGL_area_per_mm", "ML_area_per_mm", "IGL_thick_complete_tm_um",
            "counted_frac", "complete_frac", "igl_bottom_unseen_frac"]


def stats(df=None, tag=""):
    import figstyle as FS
    df = df if df is not None else pd.read_csv(OUT / "sections.csv")
    if (QOUT / "sections.csv").exists():                   # the column checks live in the assembled table
        q = pd.read_csv(QOUT / "sections.csv")
        df = df.merge(q[["section"] + [c for c in q.columns if c not in df.columns]], on="section", how="left")
    rows = []
    for c in [m for m in MEASURES if m in df.columns]:
        am = df.groupby(["animal", "genotype", "imaging"], as_index=False)[c].mean()
        r = FS.tests(am, c)
        wt, ko = am[am.genotype == "WT"][c], am[am.genotype == "cKO"][c]
        rows.append(dict(measure=c, WT_mean=round(wt.mean(), 3), cKO_mean=round(ko.mean(), 3), **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}))
    out = pd.DataFrame(rows)
    out.to_csv(OUT / f"stats{tag}.csv", index=False)
    return out


# ------------------------------------------------------------------------------------------------------ 9 figure inputs
QOUT = OUT / "quant"


def quant(ids=None):
    """outputs/pipeline/quant: sections.csv, profiles.npz and columns_<id>.npz in the layout quant_figures.py reads,
    assembled from what run() wrote (sections.csv and quant/parts/<id>.npz); nothing is recomputed."""
    ids = ids or [s["id"] for s in SECTIONS]
    QOUT.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(OUT / "sections.csv")
    df = df[df.section.isin(ids)].copy()
    df["px_um"] = [meta(i)["px"] for i in df.section]
    profs = {}
    for id_ in df.section:
        Z = np.load(QOUT / "parts" / f"{id_}.npz")
        profs.update({f"{id_}__{k[6:]}": Z[k] for k in Z.files if k.startswith("prof__")})
        np.savez_compressed(QOUT / f"columns_{id_}.npz", **{k[5:]: Z[k] for k in Z.files if k.startswith("col__")})
    df.to_csv(QOUT / "sections.csv", index=False)
    np.savez_compressed(QOUT / "profiles.npz", **profs, depth_um=np.arange(int(QL.DMAX_UM / STEP)) * STEP, nbin=QL.NBIN)
    if (OUT / "egl_split" / "sections.csv").exists():      # step 7b's outer / inner EGL into the tables and layer profiles
        import egl_split
        egl_split.merge()
        df = pd.read_csv(QOUT / "sections.csv")
    print(f"{len(df)} sections -> {QOUT}")
    return df


def nuclei(ids=None):
    """ML nuclei on the raw stains with the pipeline's cleaned labels -> outputs/pipeline/quant/ml_nuclei_<id>.csv.gz,
    ml_nuclei_sections.csv. 20x (2026-12-14): Cellpose-SAM objects on DAPI (scripts/cellpose_ml.py, run it first),
    each cut to the DAPI foreground, filters and NeuN call ml_nuclei.PRM_CP2 (NeuN / local background >= 1.44 over 30% of
    the nucleus; distances to the EGL / IGL from the label edge); the threshold + watershed (ml_nuclei.PRM) cut single
    elongated nuclei into pieces and threw out curved ones. 10x: threshold + watershed as before (nuclear shape is not
    used at 10x). Labels are read with the grid's corner-aligned mapping (corner=True, 2026-12-15). Earlier tables:
    outputs/pipeline/backup_v1_threshold_2026-12-14, backup_neun_global_otsu_2026-12-15, backup_v6_before_registration_fix_2026-12-15."""
    import cellpose_ml as CPL
    import ml_nuclei as MN
    ids = ids or [s["id"] for s in SECTIONS]
    QOUT.mkdir(parents=True, exist_ok=True)
    infos = []
    for id_ in ids:
        t0 = time.time()
        s = meta(id_)
        A, _ = read(s)
        St = dict(p27=A[0], neun=A[1], nuclei=A[2])
        del A
        lab = np.load(OUT / f"{id_}.npz")["grid_labels"]
        cp = s["imaging"] == "20x"
        if cp:
            assert CPL.mask_path(id_, "dapi").exists(), f"no Cellpose masks for {id_}: run scripts/cellpose_ml.py"
        df, keep, extra = MN.segment_arrays(St, s["px"], lab, MN.PRM_CP2 if cp else MN.PRM, 1.0,
                                            inst=CPL.load(id_, "dapi") if cp else None, corner=True)
        info = dict(section=id_, animal=s["animal"], genotype=s["genotype"], imaging=s["imaging"], px_um=s["px"], down=False,
                    seg="cellpose_dapi" if cp else "threshold_watershed", neun_call="local_bg_1.44" if cp else "otsu_global",
                    ml_area_mm2=extra["ml_area_mm2"], objects=int(len(df)), kept=int(keep.sum()), neun_thr=extra["neun_thr"])
        df = df[keep].drop(columns=["area", "axis_major_length", "axis_minor_length", "in_ml"]).assign(
            section=id_, animal=s["animal"], genotype=s["genotype"], imaging=s["imaging"])
        df.to_csv(QOUT / f"ml_nuclei_{id_}.csv.gz", index=False)
        pos = df[df.neun_positive]
        info.update(neun_pos_frac=round(float(df.neun_positive.mean()), 3), density_per_mm2=round(len(df) / max(info["ml_area_mm2"], 1e-9), 1),
                    area_med=round(float(df.area_um2.median()), 1), ecc_pos=round(float(pos.eccentricity.mean()), 3),
                    angle_igl_pos=round(float(pos.angle_igl_deg.mean()), 1), radial30_pos=round(float((pos.angle_igl_deg < 30).mean()), 3),
                    seconds=round(time.time() - t0, 1))
        infos.append(info)
        print(json.dumps(info), flush=True)
    pd.DataFrame(infos).to_csv(QOUT / "ml_nuclei_sections.csv", index=False)


# ------------------------------------------------------------------------------------------------------ checks
def check(ids=("s1_2", "s5_A", "s4_C")):
    """network inputs from the raw against the training inputs (outputs/seg/data), and the out-of-fold layers against
    the curated labels on the same grid."""
    for id_ in ids:
        s = meta(id_)
        Z = np.load(ROOT / f"outputs/seg/data/{id_}.npz")
        Xt, Y = Z["X"].astype(np.float32), Z["Y"]
        A, off = read(s)
        X, tg = inputs(A, s["px"], Xt.shape[1:])
        both = (Xt[4] > 0.5) & tg
        r = [round(float(np.corrcoef(X[c][both], Xt[c][both])[0, 1]), 3) for c in range(4)]
        P, how = layers(X, s["animal"])
        L = np.argmax(P, 0)
        Pt, _ = layers(Xt, s["animal"])
        Lt = np.argmax(Pt, 0)
        sc = (Y > 0) & (Y < 255)
        print(id_, s["imaging"], "offset", off, "tissue Dice", round(2 * both.sum() / (tg.sum() + (Xt[4] > 0.5).sum()), 3),
              "channel r", r, how, "| agreement with curated: raw inputs", round(float(np.mean(L[sc] == Y[sc])), 3),
              "training inputs", round(float(np.mean(Lt[sc] == Y[sc])), 3), flush=True)


def label_agreement():
    """the pipeline's cleaned layers against the curated labels, on the 4 um grid, curated sections only."""
    rows = []
    for id_ in CURATED:
        Y = np.load(ROOT / f"outputs/seg/data/{id_}.npz")["Y"]
        Zn = np.load(NET / f"{id_}.npz")
        g, tis, _ = EF.trim(Zn["L"])
        net_cls = np.select([g == 2, g == 3, g == 4, g == 5], [1, 2, 3, 4], 0)
        h, w = min(Y.shape[0], g.shape[0]), min(Y.shape[1], g.shape[1])
        Yc, Nc = Y[:h, :w], net_cls[:h, :w]
        sc = (Yc > 0) & (Yc < 255) & (Nc > 0)
        r = dict(section=id_, agree=round(float(np.mean(Yc[sc] == Nc[sc])), 3))
        for c, nm in ((1, "EGL"), (2, "ML"), (3, "IGL"), (4, "WM")):
            a, b = (Yc == c) & (Yc < 255), Nc == c
            r[f"dice_{nm}"] = round(float(2 * (a & b).sum() / max(a.sum() + b.sum(), 1)), 3)
        rows.append(r)
    return pd.DataFrame(rows)


def compare():
    """the pipeline against the curated-label measurements (outputs/quant/sections.csv, stats.csv): per-section
    agreement on the curated sections, and the genotype tests from the curated sections alone and with the
    unlabelled sections added."""
    pl = pd.read_csv(OUT / "sections.csv")
    cu = pd.read_csv(ROOT / "outputs/quant/sections.csv")
    la = label_agreement()
    la.to_csv(OUT / "label_agreement.csv", index=False)
    print(la.to_string(index=False))
    m = pl.merge(cu, on="section", suffixes=("", "_cur"))
    rows = []
    for c in MEASURES:
        if c + "_cur" not in m:
            continue
        a, b = m[c + "_cur"].astype(float), m[c].astype(float)
        rows.append(dict(measure=c, r=round(float(np.corrcoef(a, b)[0, 1]), 3), median_diff=round(float(np.median(b - a)), 3),
                         median_curated=round(float(np.median(a)), 3)))
    sec = pd.DataFrame(rows)
    sec.to_csv(OUT / "compare_sections.csv", index=False)
    print(sec.to_string(index=False))
    st_cur = stats(pl[pl.curated], "_curated_sections")
    st_all = stats(pl, "_all_sections")
    cs = pd.read_csv(ROOT / "outputs/quant/stats.csv")
    keep = ["measure", "diff", "lo", "hi", "p", "na", "nb"]
    out = st_cur[keep].merge(st_all[keep], on="measure", suffixes=("_pipeline", "_pipeline_all")).merge(
        cs[[c for c in keep if c in cs]].rename(columns={c: c + "_curated" for c in keep[1:]}), on="measure", how="left")
    out.to_csv(OUT / "compare_stats.csv", index=False)
    print(out[["measure", "diff_curated", "p_curated", "diff_pipeline", "p_pipeline", "diff_pipeline_all", "p_pipeline_all", "na_pipeline_all", "nb_pipeline_all"]].to_string(index=False))
    return la, sec, out


def stability():
    """how much the results move when the network output changes slightly (flip averaging off): per-section
    differences and the genotype tests, for the first version (V1) and the current one."""
    base = ROOT / "outputs"
    runs = {"v1, flips averaged": base / "pipeline/sections_v1_band.csv", "v1, no flip averaging": base / "pipeline_tta0_v1/sections.csv",
            "now, flips averaged": base / "pipeline/sections.csv", "now, no flip averaging": base / "pipeline_tta0/sections.csv"}
    D = {k: pd.read_csv(v).set_index("section") for k, v in runs.items()}
    cols = ["err_um", "EGL_thick_um", "ML_thick_um", "IGL_thick_um", "EGL_thick_tm_um", "ML_thick_tm_um", "IGL_thick_tm_um",
            "iEGLp27_thick_tm_um", "oEGLp27_thick_tm_um", "EGL_area_mm2", "ML_area_mm2", "IGL_area_mm2", "counted_frac"]
    rows = []
    for tag, (a, b) in {"v1": ("v1, flips averaged", "v1, no flip averaging"), "now": ("now, flips averaged", "now, no flip averaging")}.items():
        A, B = D[a], D[b].loc[D[a].index]
        for c in [c for c in cols if c in A.columns and c in B.columns]:
            d = (B[c] - A[c]).abs()
            rows.append(dict(version=tag, measure=c, median_abs_diff=round(float(d.median()), 3), p90_abs_diff=round(float(d.quantile(0.9)), 3),
                             max_abs_diff=round(float(d.max()), 3), worst=str(d.idxmax())))
    sec = pd.DataFrame(rows)
    sec.to_csv(OUT / "stability_sections.csv", index=False)
    st = []
    for k, df in D.items():
        r = stats(df.reset_index(), "_" + k.replace(", ", "_").replace(" ", "_"))
        r.insert(0, "run", k)
        st.append(r[["run", "measure", "diff", "p"]])
    st = pd.concat(st).pivot(index="measure", columns="run", values=["diff", "p"]).round(4)
    st.to_csv(OUT / "stability_stats.csv")
    print(sec.to_string(index=False))
    print(st.to_string())
    return sec, st


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    if cmd == "check":
        check(tuple(sys.argv[2:]) or ("s1_2", "s5_A", "s4_C"))
    elif cmd == "run":
        args = [a for a in sys.argv[2:] if not a.startswith("--")]
        run(args or None, reuse="--reuse-net" in sys.argv)
    elif cmd == "split":
        import egl_split
        egl_split.run()
        egl_split.stats()
    elif cmd == "stats":
        print(stats().to_string(index=False))
    elif cmd == "compare":
        compare()
    elif cmd == "stability":
        stability()
    elif cmd == "quant":
        quant()
    elif cmd == "nuclei":
        nuclei([a for a in sys.argv[2:]] or None)
