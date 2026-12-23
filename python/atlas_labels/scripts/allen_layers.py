"""
Layer labels for the Allen Developing Mouse Brain P7 Nissl series from the Nissl alone (2026-11-25), using what
the immunofluorescence (IF) sections taught. The old Allen labels (allen_nissl_template.py) call each pixel by its
grey level (4-class multi-Otsu: darkest EGL, then IGL, WM, palest ML); the user graded their white matter unusable.

What carries over from the IF work:
  * the layers are bands at regular depths below the surface, in the order EGL -> ML -> IGL -> white matter
    (flatten.py / flat_fix.py): each section is unrolled into columns at right angles to the surface and every
    column is segmented as a whole, so a dark band deep in the column is IGL and one at the surface is EGL even
    though the two look alike, and pale tissue below the IGL is white matter even though it looks like ML;
  * how thick the layers are at P7: log-normal priors from the IF columns (outputs/quant/columns_*.npz, the
    wild types of the 2017 litter scaled to Allen size x0.79; per-column medians EGL 33, ML 65, IGL 90 um);
  * each section learns its own stain model (flat_fix's per-section QDA): here a Gaussian per layer on the
    Nissl density at two smoothings, re-fitted by hard EM on the section's own segmentation;
  * boundaries change slowly along the surface: a second pass pulls each column's boundaries toward the running
    median of its neighbours' (smooth_um);
  * anatomy rules from the IF repairs: EGL lies on the pial surface, white matter lies inside the IGL, and small
    detached islands of a layer are the layer around them.

Steps per section:
 1. Density: Allen Nissl = optical density of the red + green channels; IF proxy = log DAPI. Scaled 0-1 within
    the tissue (2nd-98th percentile).
 2. Columns: from every boundary point of the tissue mask (1 px apart, the outline already carved along the
    fissures by allen_nissl_template.py), traced inward along the gradient of the smoothed distance to the
    boundary until it reaches the medial ridge (where columns from the opposite surface take over) or
    max_depth_um. Features sampled every pixel along each column.
 3. Segmentation: an explicit-duration (semi-Markov) model per column, EGL -> ML -> IGL -> WM. A column may end
    inside any layer (a narrow folium ends in its IGL; its continuation belongs to the opposite column), and a
    column may be white matter throughout (the base cut, the peduncles; log prior p_noncortex).
 4. Painted back by vote; pixels no column reached take the nearest label; the anatomy rules.

    python scripts/allen_layers.py eval [shorts]   # IF sections as Allen-like proxies, scored against their labels
    python scripts/allen_layers.py allen [secs]    # Allen P7 sections -> outputs/allen_layers/
Outputs (outputs/allen_layers/): secNNN_labels.tif (0 BG, 3 EGL, 5 ML, 4 IGL, 6 WM, as allen_nissl_template),
secNNN_columns.npz, allen_summary.csv, if_eval.csv.
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from scipy.stats import norm
from skimage import measure

ROOT = Path(__file__).resolve().parents[1]
ALLEN = ROOT / "outputs/allen_p7"
OUT = ROOT / "outputs/allen_layers"
PX = 3.96
CODE = dict(BG=0, EGL=3, IGL=4, ML=5, WM=6, DEEP=8)   # DEEP: deep nuclei + deep white matter (v4)
STATES = ("EGL", "ML", "IGL", "WM")
PRM = dict(
    dur=dict(EGL=(33.0, 0.44), ML=(65.0, 0.33), IGL=(90.0, 0.62)),   # median um, log SD (IF WT 2017 x0.79)
    dur_sd_scale=1.0,              # the IF columns' own spread (1.25-2 widened scored worse on the IF proxies)
    max_depth_um=480.0,
    sm1_um=4.0, sm2_um=12.0,       # feature smoothings
    p_noncortex=-12.0,              # log prior of an all-white-matter column
    em_iter=12,
    dur_n0=2000,                    # duration EM: prior weight in columns (shrinks the section's own medians)
    smooth_um=80.0, smooth_sd_um=14.0,   # second pass: neighbours' running median, Gaussian pull
    min_island_um2=1200.0,
    # cut edges (v2, 2026-11-25): where the tissue edge is a cut (the base, where the cerebellum was taken off the
    # brainstem) and not pia, there is no EGL; such columns run IGL -> WM or WM only
    cut_surf_um=24.0,              # surface depth whose stain decides "EGL-covered pia or not"
    cut_smooth_um=60.0,            # running mean of that score along the edge
    cut_min_um=100.0,              # shorter non-EGL stretches stay pia
    cut_env_close_um=100.0,        # envelope over the fissures: closing radius
    cut_env_um=40.0,               # cut edges lie within this of the envelope (DAPI fissure walls look pale too)
    cut_mode="pale",               # "pale": the surface is ML/WM-like; "egl": not EGL-like (flags DAPI fissure walls)
    cut_igl=True,                  # cut columns may start in the IGL (cortex cut through) before the WM
    rejoin_frac=0.0,               # >0: re-join small cut-off pieces across their cut. Off: the pieces are EGL
                                   # strips inside fissures, and joining them closes the fissure (splits the core)
    # white matter is one tree: islands enclosed by IGL join the main WM along the medial course
    wm_bridge_max_um=500.0,
    wm_bridge_um=12.0,             # bridge width
    wm_min_um2=3000.0,             # unjoined islands below this become IGL
    igl_seal_um=12.0,              # WM within this of the ML becomes IGL (0: off)
    # Nissl fissures (v3, 2026-11-26): the old outline missed many fused-EGL fissures ("missed furrows") and cut
    # off some ventral folia ("missing last folia"). After a first labelling, the outline is grown into EGL-dark
    # bands just outside it and cut along EGL-dark ribbons inside it, then the section is labelled again.
    nissl_fissures=True,
    fis_sigma_px=2.0,              # smoothing of the Nissl density for the EGL-dark test
    fis_min_dep_um=24.0,           # skeleton below one surface EGL band
    fis_max_half_um=70.0,          # ribbon half-width at the line: at most two thick EGLs
    fis_min_half_um=16.0,          # mean half-width along a piece: two EGLs, not a dark IGL streak (<= 14 um)
    fis_min_len_um=100.0,
    fis_reach_um=90.0,             # a piece must reach this deep
    fis_enclosed_um=25.0,          # tissue on both sides: the outside is further than the ribbon's own edge
    fis_flank_px=6,                # flank band beside the ribbon...
    fis_flank_q=25,                # ...its palest quarter must be ML-pale:
    fis_flank_margin=0.06,         # <= midpoint(ML, IGL) + margin (fissures 0.29-0.39, IGL streaks >= 0.40)
    fis_dark_margin=0.02,          # line darkness >= surface EGL median - margin (fissures >= 0.685, streaks <= 0.64)
    fis_mouth_um=80.0,             # a piece starting this close to the surface is joined to it
    grow_reach_um=200.0,           # outline growth: EGL-dark tissue within this of the outline...
    grow_min_um2=1000.0,
    grow_rim_px=2,                 # ...thicker than a rim (the old outline sits a pixel or two inside the EGL)
    grow_chan_px=3,                # v4: never grow into the thin channels of existing fissure cuts (it sealed them)
    # deep region (v4, 2026-11-26, "deep white matter / nuclei not filled"): pale tissue inside the cerebellum's
    # convex hull but outside the cortex outline, touching the cortex mostly at WM/IGL. Labelled DEEP (nuclei and
    # deep white matter together: at 4 um/px the large-cell density does not separate them). Columns starting on
    # its edge are cut columns (no EGL there).
    deep_on=True,
    deep_min_um2=20000.0,
    deep_open_px=3,
    deep_tissue=0.08,              # smoothed density above this is tissue, not glass
    deep_core_frac=0.4,            # share of the contact with the cortex that must be WM or IGL (false: <= 0.28)
    # v4: in Nissl a fissure wall is EGL-dark, so a pale edge anywhere (tears in damaged sections, old-outline cuts
    # along pale lines) is a cut, not pia. The IF (DAPI) proxies keep the outer-outline limit.
    nissl_cut_all_edges=True,
)


# --------------------------------------------------------------------------- #
# inputs
# --------------------------------------------------------------------------- #
def norm01(D, M):
    lo, hi = np.percentile(D[M], [2, 98])
    return np.clip((D - lo) / max(hi - lo, 1e-6), -0.2, 1.2).astype(np.float32)


def allen_input(sec):
    rgb = tifffile.imread(ALLEN / "sections" / f"sec{sec}_crop.tif").astype(np.float32)
    old = tifffile.imread(ALLEN / "sections" / f"sec{sec}_labels.tif")
    M = old > 0
    bgv = np.percentile(rgb[~ndi.binary_dilation(M, iterations=8)], 75, axis=0)
    od = -np.log10(np.clip(rgb, 1, 255) / np.maximum(bgv, 1))
    D = od[..., :2].mean(-1)
    M = rejoin(M)
    return dict(D=norm01(D, M), M=M, old=old, px=PX, name=f"sec{sec}")


def if_input(short, carving="auto"):
    """an IF section as an Allen-like proxy: DAPI density and the final labels at 3.96 um/px (true scale).
    carving: "auto" = the Allen outline step on the density; "oracle" = fissures cut along the medial line of the
    labelled EGL where it lies deeper than one EGL (fused pairs), to test the layer step on its own."""
    import ml_nuclei as MN
    import quant_layers as QL
    St, pxb = MN.D.stains(MN.sid_of(short))
    ks = QL.um_scale(short)
    px = pxb * ks
    z = px / PX
    dapi = St["nuclei"].astype(np.float32)
    off = 75.0 * (16 if dapi.max() > 20000 else 1) if QL.genotype(short)[2] == "10x" else 0.0
    D = ndi.zoom(ndi.gaussian_filter(np.log(np.maximum(dapi - off, 1.0)), 0.5 / z), z, order=1)
    lab = tifffile.imread(MN.FINAL / f"{short}_labels.tif")
    zl = MN.G * ks / PX
    T = ndi.zoom(lab, zl, order=0)
    H, W = min(D.shape[0], T.shape[0]), min(D.shape[1], T.shape[1])
    D, T = D[:H, :W], T[:H, :W]
    M = T > 0
    M = ndi.binary_opening(M, iterations=1)
    Dn = norm01(D, M)
    if carving == "oracle":
        M = oracle_carve(T == 2, M)
    else:
        M = rejoin(carve(Dn, M, carving if carving in ("old", "band", "both") else "old"))
    truth = np.select([T == 2, T == 3, T == 4, T == 5], [CODE["EGL"], CODE["ML"], CODE["IGL"], CODE["WM"]], 0).astype(np.uint8)
    return dict(D=Dn, M=M, truth=truth, px=PX, name=short)


def oracle_carve(E, M, deep_um=30.0):
    """fissure lines from labelled EGL: its skeleton where it lies deeper than deep_um below the envelope, joined
    to the surface, cut 1 px wide."""
    from skimage import morphology
    dep = ndi.distance_transform_edt(M) * PX
    sk = morphology.skeletonize(ndi.binary_closing(E, iterations=1) & M)
    line = sk & (dep > deep_um)
    lb = measure.label(line, connectivity=2)
    surf_r, surf_c = np.nonzero(M & ~ndi.binary_erosion(M))
    out = np.zeros_like(M)
    for p in measure.regionprops(lb):
        rr, cc = p.coords[:, 0], p.coords[:, 1]
        if dep[rr, cc].max() < deep_um + 20 or p.area < 5:
            continue
        out[rr, cc] = True
        k = int(np.argmin(dep[rr, cc]))
        j = int(np.argmin((surf_r - rr[k]) ** 2 + (surf_c - cc[k]) ** 2))
        n = int(max(abs(surf_r[j] - rr[k]), abs(surf_c[j] - cc[k]))) + 1
        out[np.linspace(rr[k], surf_r[j], n).round().astype(int), np.linspace(cc[k], surf_c[j], n).round().astype(int)] = True
    return M & ~ndi.binary_dilation(out, structure=np.ones((3, 3)))


def rejoin(M, frac=None, gap_px=2):
    """undo cuts that slice small pieces off the tissue (the fissure step running inside the surface EGL): pieces
    below frac of the largest are re-joined to it across the cut (gaps up to ~2*gap_px wide)."""
    frac = PRM["rejoin_frac"] if frac is None else frac
    hl, nh = ndi.label(ndi.binary_fill_holes(M) & ~M)       # pin-holes left along the cut lines
    if nh:
        hs = np.bincount(hl.ravel()) * PX ** 2
        hs[0] = np.inf
        M = M | (hs[hl] < 100.0)
    lm, n = ndi.label(M)
    if n < 2 or frac <= 0:
        return M
    sz = np.bincount(lm.ravel())
    sz[0] = 0
    big = sz.max()
    small = np.isin(lm, np.flatnonzero((sz > 0) & (sz < frac * big)))
    if not small.any():
        return M
    pad = 2 * gap_px + 2
    cl = ndi.binary_closing(np.pad(M, pad), structure=np.ones((3, 3)), iterations=gap_px)[pad:-pad, pad:-pad]
    return M | (cl & ~M & ndi.binary_dilation(small, structure=np.ones((3, 3)), iterations=gap_px + 1))


def _fis_stats(D, M, lab, prm):
    Ds = ndi.gaussian_filter(D, prm["fis_sigma_px"])
    dep = ndi.distance_transform_edt(M) * PX
    egl_med = float(np.median(Ds[(lab == CODE["EGL"]) & (dep < 25)]))
    med = {k: float(np.median(Ds[lab == CODE[k]])) for k in ("ML", "IGL")}
    return Ds, dep, egl_med, 0.5 * (egl_med + med["IGL"]), 0.5 * (med["ML"] + med["IGL"])


def egl_grow(D, M, lab, prm=PRM):
    """add EGL-dark bands just outside the outline (a folium the old outline cut off): dark components thicker than
    a rim, touching the outline, within grow_reach_um of it, plus the thin gap between them and the outline."""
    from skimage import morphology
    Ds, _, _, t, _ = _fis_stats(D, M, lab, prm)
    rim = prm["grow_rim_px"]
    dark = ~M & (Ds > t) & (ndi.distance_transform_edt(~M) * PX <= prm["grow_reach_um"])
    dark &= ~_close_r(M, prm.get("grow_chan_px", 3))          # not inside the thin channel of a fissure cut
    dark = ndi.binary_opening(dark, structure=morphology.disk(rim))
    dark = morphology.remove_small_objects(dark, max_size=int(prm["grow_min_um2"] / PX ** 2))
    lb, _ = ndi.label(dark)
    touch = np.unique(lb[ndi.binary_dilation(M, iterations=rim + 2) & dark])
    add = np.isin(lb, touch[touch > 0])
    if not add.any():
        return M, 0.0
    M2 = M | add
    cl = ndi.binary_closing(np.pad(M2, 8), structure=np.ones((3, 3)), iterations=2)[8:-8, 8:-8]
    gap = cl & ~M2 & ndi.binary_dilation(add, iterations=3)
    M2 = M2 | gap
    # growth must not seal a hole (it would close a fissure: columns then start round the hole): undo those pieces
    hole = ndi.binary_fill_holes(M2) & ~M2 & ~ndi.binary_fill_holes(M)
    if hole.any():
        lb2, _ = ndi.label((add | gap) & ~M)
        bad = np.unique(lb2[ndi.binary_dilation(hole, iterations=2)])
        M2 = M2 & ~np.isin(lb2, bad[bad > 0])
        M2 = M2 & ~(ndi.binary_fill_holes(M2) & ~M2)    # (no-op guard)
    return M2, float((M2 & ~M).sum() * PX ** 2)


def _close_r(M, r):
    """binary closing with a disk of radius r px (via distance transforms; fast for large r)."""
    pad = r + 2
    Mp = np.pad(M, pad)
    dil = ndi.distance_transform_edt(~Mp) <= r
    return (ndi.distance_transform_edt(dil) > r)[pad:-pad, pad:-pad]


def deep_region(D, M, lab, prm=PRM):
    """deep nuclei + deep white matter: pale tissue inside the convex hull of the cortex outline but outside it, in
    sizeable pieces whose contact with the cortex is mostly WM/IGL (tissue in front of the anterior surface touches
    EGL instead). Small pale holes inside are filled."""
    from skimage import morphology
    from skimage.morphology import convex_hull_image
    hull = convex_hull_image(M)
    Ds = ndi.gaussian_filter(D, 2.0)
    Dc = ndi.gaussian_filter(D, 6.0)
    t_dark = np.percentile(Dc[lab == CODE["IGL"]], 10)
    cand = hull & ~M & (Dc < t_dark) & ((Ds > prm["deep_tissue"]) | (Dc > prm["deep_tissue"]))
    cand = ndi.binary_opening(cand, structure=morphology.disk(prm["deep_open_px"]))
    cand = morphology.remove_small_objects(cand, max_size=int(prm["deep_min_um2"] / PX ** 2))
    lb, n = ndi.label(cand)
    out = np.zeros_like(M)
    for i in range(1, n + 1):
        c = lb == i
        ring = ndi.binary_dilation(c, iterations=3) & M
        if ring.any() and np.isin(lab[ring], [CODE["WM"], CODE["IGL"]]).mean() >= prm["deep_core_frac"]:
            out |= c
    return ndi.binary_fill_holes(out) & ~M


def deep_fill_holes(lab, D, prm=PRM):
    """tissue left enclosed between the deep region and the cortex (darker than the deep test) joins the deep
    region; enclosed glass (a ventricle or fissure space the outline closes) stays unlabelled."""
    h, n = ndi.label(ndi.binary_fill_holes(lab > 0) & (lab == 0))
    if n == 0:
        return lab
    e = ndi.distance_transform_edt(h > 0)
    for i in range(1, n + 1):
        m = h == i
        if e[m].max() <= 4 or np.median(D[m]) <= prm["deep_tissue"]:
            continue                                   # a cut line, or glass
        ring = ndi.binary_dilation(m, iterations=2) & ~m
        if (lab[ring] == CODE["DEEP"]).mean() >= 0.3:
            lab[m] = CODE["DEEP"]
    return lab


def egl_carve(D, M, lab, prm=PRM):
    """fissure cuts along the medial line of EGL-dark ribbons inside the outline (fused EGL pairs). A skeleton piece
    is cut if it is long, reaches deep, is as wide as two EGLs, has tissue on both sides, is as dark as the surface
    EGL, and the tissue beside it is ML-pale (a dark IGL streak has IGL beside it). Returns the carved mask and the
    cut lines."""
    from skimage import morphology
    Ds, dep, egl_med, t, t_flank = _fis_stats(D, M, lab, prm)
    egl = morphology.remove_small_objects(ndi.binary_opening(M & (Ds > t)), max_size=int(1500 / PX ** 2))
    half = ndi.distance_transform_edt(egl) * PX
    sk = morphology.skeletonize(ndi.binary_closing(egl, iterations=1) & M)
    line = sk & (dep > prm["fis_min_dep_um"]) & (half <= prm["fis_max_half_um"]) & (dep > half + prm["fis_enclosed_um"])
    out = np.zeros_like(M)
    surf_r, surf_c = np.nonzero(M & ~ndi.binary_erosion(M))
    for p in measure.regionprops(measure.label(line, connectivity=2)):
        rr, cc = p.coords[:, 0], p.coords[:, 1]
        if p.area * PX < prm["fis_min_len_um"] or dep[rr, cc].max() < prm["fis_reach_um"]:
            continue
        if half[rr, cc].mean() < prm["fis_min_half_um"] or Ds[rr, cc].mean() < egl_med - prm["fis_dark_margin"]:
            continue
        sl = tuple(slice(max(0, a - 30), b + 30) for a, b in zip(p.bbox[:2], p.bbox[2:]))
        pc = np.zeros(M[sl].shape, bool)
        pc[rr - sl[0].start, cc - sl[1].start] = True
        R = ndi.binary_dilation(pc, iterations=int(np.ceil(half[rr, cc].max() / PX)) + 1) & egl[sl]
        F = ndi.binary_dilation(R, iterations=prm["fis_flank_px"]) & ~egl[sl] & M[sl]
        if not F.any() or np.percentile(Ds[sl][F], prm["fis_flank_q"]) > t_flank + prm["fis_flank_margin"]:
            continue
        out[rr, cc] = True
        k = int(np.argmin(dep[rr, cc]))
        if dep[rr[k], cc[k]] <= prm["fis_mouth_um"]:          # opens to the surface: join it
            j = int(np.argmin((surf_r - rr[k]) ** 2 + (surf_c - cc[k]) ** 2))
            n = int(max(abs(surf_r[j] - rr[k]), abs(surf_c[j] - cc[k]))) + 1
            out[np.linspace(rr[k], surf_r[j], n).round().astype(int), np.linspace(cc[k], surf_c[j], n).round().astype(int)] = True
    return M & ~ndi.binary_dilation(out, structure=np.ones((3, 3))), out


def carve(D, M, how="old"):
    """fissure cuts. "old": the Allen outline's fissure step (allen_nissl_template.segment_layers: medial line of
    the darkest class deeper than 50 um); "band": band_carve; "both": the union of the two cuts."""
    out = M.copy()
    if how in ("old", "both"):
        import allen_nissl_template as AT
        AT.configure("P7")
        g1 = ndi.gaussian_filter(np.clip(255 * (1 - D), 0, 255), 0.7)
        g1[~M] = 230
        out &= AT.segment_layers(g1, M)[0]
    if how in ("band", "both"):
        out &= band_carve(D, M)
    return out


def band_carve(D, M, pale_q=0.35, max_half_um=50.0, min_depth_um=40.0, egl_um=33.0):
    """fissures as thin non-pale bands: the skeleton of the tissue above the pale_q density quantile where its
    half-width (distance to pale tissue or outside) is <= max_half_um (a fused EGL pair is ~2 x 33 um; the IGL with
    the white matter behind it is wider), deeper than half an EGL, connected to the surface, reaching
    min_depth_um past one EGL."""
    from skimage import morphology
    Ds = ndi.gaussian_filter(D, 1.0)
    pale = (Ds < np.quantile(Ds[M], pale_q)) | ~M
    dark = morphology.remove_small_objects(M & ~pale, max_size=30)
    dp = ndi.distance_transform_edt(dark) * PX
    dep = ndi.distance_transform_edt(M) * PX
    band = morphology.skeletonize(dark) & (dp <= max_half_um)
    lb = measure.label(band, connectivity=2)
    ids = np.unique(lb[band & (dep <= egl_um * 1.2)])
    fis = np.isin(lb, ids[ids > 0]) & (dep > 0.5 * egl_um)
    lb2 = measure.label(fis, connectivity=2)
    out = np.zeros_like(M)
    surf_r, surf_c = np.nonzero(M & ~ndi.binary_erosion(M))
    for p in measure.regionprops(lb2):
        rr, cc = p.coords[:, 0], p.coords[:, 1]
        if dep[rr, cc].max() < min_depth_um + egl_um:
            continue
        out[rr, cc] = True
        k = int(np.argmin(dep[rr, cc]))
        j = int(np.argmin((surf_r - rr[k]) ** 2 + (surf_c - cc[k]) ** 2))
        n = int(max(abs(surf_r[j] - rr[k]), abs(surf_c[j] - cc[k]))) + 1
        out[np.linspace(rr[k], surf_r[j], n).round().astype(int), np.linspace(cc[k], surf_c[j], n).round().astype(int)] = True
    return M & ~ndi.binary_dilation(out, structure=np.ones((3, 3)))


# --------------------------------------------------------------------------- #
# columns
# --------------------------------------------------------------------------- #
def _interp(a, P, order=1):
    return ndi.map_coordinates(a, [P[..., 0], P[..., 1]], order=order, mode="nearest")


def columns(M, max_px):
    """columns from the boundary of M inward along the smoothed distance gradient. Returns sample positions
    (N, K, 2), valid (N, K), contour id and order (N,)."""
    depth = ndi.distance_transform_edt(M).astype(np.float32)
    ds = ndi.gaussian_filter(depth, 1.2)
    gr, gc = np.gradient(ds)
    starts, cid, order = [], [], []
    for i, c in enumerate(measure.find_contours(np.pad(M, 1).astype(np.float32), 0.5)):
        c = c - 1.0
        seg = np.r_[0, np.cumsum(np.hypot(*np.diff(c, axis=0).T))]
        if seg[-1] < 20:
            continue
        s = np.arange(0, seg[-1], 1.0)
        pts = np.stack([np.interp(s, seg, c[:, 0]), np.interp(s, seg, c[:, 1])], 1)
        starts.append(pts)
        cid.append(np.full(len(pts), i))
        order.append(np.arange(len(pts)))
    S = np.concatenate(starts)
    cid, order = np.concatenate(cid), np.concatenate(order)
    N, K = len(S), int(max_px)
    P = np.zeros((N, K, 2), np.float32)
    valid = np.zeros((N, K), bool)
    g = np.stack([_interp(gr, S), _interp(gc, S)], 1)
    d0 = g / np.maximum(np.linalg.norm(g, axis=1, keepdims=True), 1e-6)
    pos = S + 0.5 * d0
    prev = d0
    alive = np.ones(N, bool)
    dcur = _interp(depth, pos)
    Mi = M.astype(np.float32)
    for k in range(K):
        inside = _interp(Mi, pos, order=0) > 0.5
        alive &= inside
        P[:, k] = pos
        valid[:, k] = alive
        if not alive.any():
            break
        g = np.stack([_interp(gr, pos), _interp(gc, pos)], 1)
        n = np.linalg.norm(g, axis=1, keepdims=True)
        dvec = np.where(n > 1e-3, g / np.maximum(n, 1e-6), prev)
        dvec = 0.6 * dvec + 0.4 * prev
        dvec /= np.maximum(np.linalg.norm(dvec, axis=1, keepdims=True), 1e-6)
        npos = pos + dvec
        dn = _interp(depth, npos)
        alive &= dn > dcur - 0.3                     # past the medial ridge: the opposite column takes over
        pos, prev, dcur = npos, dvec, np.maximum(dn, dcur)
    return P, valid, cid, order


# --------------------------------------------------------------------------- #
# explicit-duration model per column
# --------------------------------------------------------------------------- #
def dur_tables(T, h, prm=PRM):
    """log pmf and log survival of each layer's thickness in samples (1..T)."""
    out = {}
    d = np.arange(T + 1, dtype=float)
    for s, (m, sd) in prm["dur"].items():
        sd = sd * prm["dur_sd_scale"]
        lo = norm.cdf((np.log(np.maximum((d - 0.5) * h, 1e-6)) - np.log(m)) / sd)
        hi = norm.cdf((np.log(np.maximum((d + 0.5) * h, 1e-6)) - np.log(m)) / sd)
        pmf = np.log(np.maximum(hi - lo, 1e-12))
        surv = np.log(np.maximum(1 - lo, 1e-12))
        pmf[0] = surv[0] = -np.inf
        out[s] = (pmf, surv)
    return out


def segment_columns(E, Tn, h, prm=PRM, pen=None, cut=None):
    """E (N, T, 4) log-likelihoods (EGL, ML, IGL, WM); Tn (N,) valid lengths; pen optional (3, N, T+1) boundary
    log-penalties; cut optional (N,) columns starting on a cut edge (no EGL/ML). Returns boundaries (N, 3) in
    samples (EGL end, ML end, IGL end; = Tn when the column ends inside that layer) and a noncortex flag."""
    N, T, _ = E.shape
    C = np.concatenate([np.zeros((N, 1, 4), np.float32), np.cumsum(E, 1)], 1)        # (N, T+1, 4)
    dt = dur_tables(T, h, prm)
    neg = -1e18
    pen = pen if pen is not None else np.zeros((3, N, T + 1), np.float32)
    # stage 1: EGL ends at b
    pE, sE = dt["EGL"]
    A1 = C[:, :, 0] + pE[None, :] + pen[0]
    A1[:, 0] = neg

    def stage(Aprev, s_idx, pmf):
        A = np.full((N, T + 1), neg)
        B = np.zeros((N, T + 1), np.int32)
        for d in range(1, T + 1):
            cand = Aprev[:, :T + 1 - d] + C[:, d:, s_idx] - C[:, :T + 1 - d, s_idx] + pmf[d]
            better = cand > A[:, d:]
            A[:, d:] = np.where(better, cand, A[:, d:])
            B[:, d:] = np.where(better, d, B[:, d:])
        return A, B
    A2, B2 = stage(A1, 1, dt["ML"][0])
    A2 = A2 + pen[1]
    A3, B3 = stage(A2, 2, dt["IGL"][0])
    A3 = A3 + pen[2]
    idx = np.arange(N)
    Cn = C[idx, Tn]                                                                     # (N, 4)
    tt = np.arange(T + 1)[None, :]
    okb = tt <= Tn[:, None]
    # end in WM after the IGL ends at b3 <= Tn
    eW = np.where(okb, A3 + (Cn[:, 3][:, None] - C[:, :, 3]), neg)
    b3w = eW.argmax(1)
    vW = eW[idx, b3w]
    # end inside the IGL (censored), IGL started at b2 < Tn
    sI = dt["IGL"][1]
    eI = np.where(tt < Tn[:, None], A2 + (Cn[:, 2][:, None] - C[:, :, 2]) + sI[np.clip(Tn[:, None] - tt, 0, T)], neg)
    b2i = eI.argmax(1)
    vI = eI[idx, b2i]
    sM = dt["ML"][1]
    eM = np.where(tt < Tn[:, None], A1 + (Cn[:, 1][:, None] - C[:, :, 1]) + sM[np.clip(Tn[:, None] - tt, 0, T)], neg)
    b1m = eM.argmax(1)
    vM = eM[idx, b1m]
    vE = Cn[:, 0] + sE[Tn]
    vN = Cn[:, 3] + prm["p_noncortex"]
    V = np.stack([vW, vI, vM, vE, vN], 1)
    best = V.argmax(1)
    b = np.zeros((N, 3), np.int64)
    # cut columns: no EGL or ML; IGL for t samples, then WM (t = 0: WM throughout)
    if cut is not None and cut.any():
        eC = np.where(okb, C[:, :, 2] + (Cn[:, 3][:, None] - C[:, :, 3]), neg)
        if not prm.get("cut_igl", True):
            eC[:, 1:] = neg
        tC = eC.argmax(1)
        best[cut] = 5
    for n in range(N):
        k = best[n]
        if k == 5:
            b[n] = (0, 0, tC[n])
        elif k == 0:
            b3 = b3w[n]
            b2 = b3 - B3[n, b3]
            b1 = b2 - B2[n, b2]
            b[n] = (b1, b2, b3)
        elif k == 1:
            b2 = b2i[n]
            b1 = b2 - B2[n, b2]
            b[n] = (b1, b2, Tn[n])
        elif k == 2:
            b[n] = (b1m[n], Tn[n], Tn[n])
        elif k == 3:
            b[n] = (Tn[n], Tn[n], Tn[n])
    return b, best == 4


def states_from(b, nc, T):
    t = np.arange(T)[None, :]
    S = np.where(t < b[:, :1], 0, np.where(t < b[:, 1:2], 1, np.where(t < b[:, 2:3], 2, 3)))
    S[nc] = 3
    return S


def gauss_fit(X, S, valid, w_min=50):
    """per-state Gaussian (mean, cov) on the samples assigned to it."""
    out = []
    for s in range(4):
        m = (S == s) & valid
        x = X[m]
        if len(x) < w_min:
            x = X[valid]
        mu = x.mean(0)
        cv = np.cov(x.T) + np.eye(X.shape[-1]) * 1e-3
        out.append((mu, cv))
    return out


def loglik(X, G):
    L = []
    for mu, cv in G:
        ci = np.linalg.inv(cv)
        dx = X - mu
        L.append(-0.5 * np.einsum("...i,ij,...j->...", dx, ci, dx) - 0.5 * np.log(np.linalg.det(cv)))
    return np.stack(L, -1).astype(np.float32)


def running_median(v, cid, order, w):
    """running median of v along each contour (circular), NaN ignored, excluding the column itself."""
    out = np.full(len(v), np.nan)
    for c in np.unique(cid):
        ii = np.flatnonzero(cid == c)
        ii = ii[np.argsort(order[ii])]
        x = v[ii]
        n = len(x)
        k = np.arange(-w, w + 1)
        k = k[k != 0]
        Wn = x[(np.arange(n)[:, None] + k[None, :]) % n]
        with np.errstate(all="ignore"):
            out[ii] = np.nanmedian(Wn, 1)
    return out


def outer_starts(M, P0, prm=PRM, px=PX):
    """columns starting on the outer outline (within cut_env_um of the envelope closed over the fissures), not on
    a fissure wall: only there can the edge be a cut (the base)."""
    from skimage import morphology
    r = max(2, int(round(prm["cut_env_close_um"] / px)))
    pad = r + 2
    env = ndi.binary_fill_holes(ndi.binary_closing(np.pad(M, pad), morphology.disk(r)))[pad:-pad, pad:-pad]
    dout = ndi.distance_transform_edt(env) * px
    return _interp(dout, P0) <= prm["cut_env_um"]


def cut_flags(E, Tn, cid, order, h, prm=PRM, outer=None):
    """columns that start on a cut edge, not on EGL-covered pia: over the first cut_surf_um the surface is pale
    (cut_mode "pale": ML or WM Gaussian beats EGL and IGL), as a running mean along the edge over cut_smooth_um,
    on the outer outline (outer), in stretches of at least cut_min_um."""
    k = max(2, int(round(prm["cut_surf_um"] / h)))
    e = E[:, 1:k + 1]                                 # the first sample straddles the edge
    n = np.clip(np.minimum(Tn - 1, k), 1, None)
    if prm.get("cut_mode", "pale") == "pale":       # pale surface (ML/WM-like), no dark EGL or IGL band
        sc = (np.maximum(e[..., 0], e[..., 2]) - np.maximum(e[..., 1], e[..., 3])).sum(1) / n
    else:                                            # "egl": anything the EGL Gaussian explains worse
        sc = (e[..., 0] - e[..., 1:].max(-1)).sum(1) / n
    w = max(1, int(round(prm["cut_smooth_um"] / h / 2)))
    mn = int(np.ceil(prm["cut_min_um"] / h))
    cut = np.zeros(len(sc), bool)
    for c in np.unique(cid):
        ii = np.flatnonzero(cid == c)
        ii = ii[np.argsort(order[ii])]
        x = sc[ii]
        m = len(x)
        kk = np.arange(-w, w + 1)
        f = x[(np.arange(m)[:, None] + kk[None, :]) % m].mean(1) < 0
        if outer is not None:
            f &= outer[ii]
        if f.all() or not f.any():
            cut[ii] = f.all() and m >= mn
            continue
        r = np.roll(f, -int(np.argmin(f)))          # start on pia, then runs do not wrap
        st = np.flatnonzero(np.diff(np.r_[0, r.astype(int)]) == 1)
        en = np.flatnonzero(np.diff(np.r_[r.astype(int), 0]) == -1) + 1
        g = np.zeros(m, bool)
        for a, b_ in zip(st, en):
            if b_ - a >= mn:
                g[a:b_] = True
        cut[ii] = np.roll(g, int(np.argmin(f)))
    return cut


# --------------------------------------------------------------------------- #
def segment(inp, prm=PRM, verbose=False):
    D, M, px = inp["D"], inp["M"], inp["px"]
    K = int(prm["max_depth_um"] / px)
    P, valid, cid, order = columns(M, K)
    Tn = valid.sum(1)
    keep = Tn >= 2
    P, valid, cid, order, Tn = P[keep], valid[keep], cid[keep], order[keep], Tn[keep]
    T = int(Tn.max())
    P, valid = P[:, :T], valid[:, :T]
    f1 = ndi.gaussian_filter(D, prm["sm1_um"] / px / 2.355 * 2)
    f2 = ndi.gaussian_filter(D, prm["sm2_um"] / px / 2.355 * 2)
    feats = [_interp(f1, P), _interp(f2, P)]
    if prm.get("sm3_um"):
        feats.append(_interp(ndi.gaussian_filter(D, prm["sm3_um"] / px / 2.355 * 2), P))
    X = np.stack(feats, -1).astype(np.float32)
    h = px
    # initial boundaries from the section's own median profile along the columns: EGL bottom where the density
    # falls half way from the surface to the ML minimum, IGL top where it rises half way to the IGL plateau
    pr = np.array([np.median(X[valid[:, k], k, 0]) if valid[:, k].sum() > 50 else np.nan for k in range(T)])
    k_min = int(np.nanargmin(pr[: int(150 / h)]))
    k_pl = k_min + int(np.nanargmax(pr[k_min: k_min + int(150 / h)]))
    e_end = int(np.argmax(pr[:k_min + 1] < (pr[0] + pr[k_min]) / 2))
    i_top = k_min + int(np.argmax(pr[k_min:k_pl + 1] > (pr[k_min] + pr[k_pl]) / 2))
    i_bot = i_top + int(round(prm["dur"]["IGL"][0] / h))
    b0 = np.minimum(np.array([[max(e_end, 1), max(i_top, e_end + 1), i_bot]]).repeat(len(Tn), 0), Tn[:, None])
    S = states_from(b0, np.zeros(len(Tn), bool), T)
    pr_ = {k: v for k, v in prm.items()}
    pr_["dur"] = dict(prm["dur"])
    outer = outer_starts(M, P[:, 0], prm, px) if prm.get("cut_on", True) else None
    if outer is not None and prm.get("cut_all_edges", False):
        outer = np.ones_like(outer)
    deep = inp.get("deep")
    forced = (_interp(ndi.binary_dilation(deep, iterations=2).astype(np.float32), P[:, 0], order=0) > 0.5) if deep is not None and deep.any() else np.zeros(len(Tn), bool)
    for it in range(prm["em_iter"]):
        G = gauss_fit(X, S, valid)
        E = np.where(valid[..., None], loglik(X, G), 0.0)
        cut = cut_flags(E, Tn, cid, order, h, prm, outer) if prm.get("cut_on", True) else np.zeros(len(Tn), bool)
        cut = cut | forced                                    # the edge against the deep region is not pia
        b, nc = segment_columns(E, Tn, h, pr_, cut=cut)
        S = states_from(b, nc, T)
        full = ~nc & ~cut & (b[:, 2] < Tn)            # columns with all three layers complete
        for k, ly in enumerate(("EGL", "ML", "IGL")):
            v = (b[:, k] - (b[:, k - 1] if k else 0))[full] * h
            v = v[v > 0]
            if len(v) > 20:
                m0, sd0 = prm["dur"][ly]
                lm = (len(v) * np.log(np.median(v)) + prm["dur_n0"] * np.log(m0)) / (len(v) + prm["dur_n0"])
                pr_["dur"][ly] = (float(np.exp(lm)), sd0)
    prm = pr_
    # second pass: neighbours' boundaries
    w = max(1, int(round(prm["smooth_um"] / px / 2)))
    pen = np.zeros((3, len(Tn), T + 1), np.float32)
    tt = np.arange(T + 1)[None, :]
    for k in range(3):
        v = b[:, k].astype(float)
        v[nc | cut | (b[:, k] >= Tn)] = np.nan               # censored / noncortex / cut edge: no information
        med = running_median(v, cid, order, w)
        sd = prm["smooth_sd_um"] / h
        pk = -0.5 * ((tt - med[:, None]) / sd) ** 2
        pen[k] = np.where(np.isfinite(med)[:, None], pk, 0.0)
    b, nc = segment_columns(E, Tn, h, prm, pen=pen, cut=cut)
    S = states_from(b, nc, T)
    lab = paint(M, P, valid, S, prm, px)
    return lab, dict(P=P, valid=valid, S=S, b=b, nc=nc, cut=cut, Tn=Tn, cid=cid, order=order, G=G, dur=prm["dur"])


def paint(M, P, valid, S, prm, px):
    H, W = M.shape
    r = np.clip(np.round(P[..., 0]).astype(int), 0, H - 1)
    c = np.clip(np.round(P[..., 1]).astype(int), 0, W - 1)
    votes = np.zeros((H * W, 4), np.float32)
    np.add.at(votes, (r[valid] * W + c[valid], S[valid]), 1.0)
    seen = votes.sum(1).reshape(H, W) > 0
    st = votes.argmax(1).reshape(H, W)
    idx = ndi.distance_transform_edt(~seen, return_distances=False, return_indices=True)
    st = st[idx[0], idx[1]]
    codes = np.array([CODE[s] for s in STATES], np.uint8)
    lab = np.where(M, codes[st], 0).astype(np.uint8)
    lab = anatomy(lab, M, prm, px)
    if prm.get("igl_seal_um", 0) > 0:
        lab = igl_seal(lab, prm, px)
    return wm_connect(lab, prm, px) if prm.get("wm_tree", True) else lab


def igl_seal(lab, prm, px):
    """the IGL separates ML from white matter (IF labels: 3-7 % of the WM border is ML): WM within igl_seal_um of
    the ML becomes IGL, which closes the IGL band where a column went ML -> WM."""
    ml = lab == CODE["ML"]
    k = max(1, int(round(prm["igl_seal_um"] / px)))
    near = ndi.binary_dilation(ml, iterations=k)
    out = lab.copy()
    out[near & (lab == CODE["WM"])] = CODE["IGL"]
    return out


def anatomy(lab, M, prm, px):
    """EGL must reach the pial surface; detached islands of any layer below min_island_um2 take the layer
    around them; white matter must not touch the EGL or lie outside the IGL's reach."""
    surf = M & ~ndi.binary_erosion(M, iterations=2)
    min_px = prm["min_island_um2"] / px ** 2
    for code in (CODE["EGL"], CODE["WM"], CODE["IGL"], CODE["ML"]):
        lb, n = ndi.label(lab == code)
        if n == 0:
            continue
        sizes = np.bincount(lb.ravel())
        touch = np.bincount(lb[surf].ravel(), minlength=n + 1) > 0
        for i in range(1, n + 1):
            bad = sizes[i] < min_px or (code == CODE["EGL"] and not touch[i])
            if not bad:
                continue
            m = lb == i
            ring = ndi.binary_dilation(m, iterations=2) & ~m & M
            v = lab[ring]
            v = v[(v != code) & (v > 0)]
            if len(v):
                lab[m] = np.bincount(v).argmax()
    return lab


def topology(lab):
    """shape checks learned from the IF labels: share of the WM enclosed by IGL (IF ~0), share of the WM in its
    largest piece, WM pieces, share of the tissue edge that is EGL."""
    W = lab == CODE["WM"]
    lw, n = ndi.label(W)
    enc = 0
    for i in range(1, n + 1):
        m = lw == i
        ring = ndi.binary_dilation(m) & ~m
        if (lab[ring] == CODE["IGL"]).mean() > 0.9:
            enc += m.sum()
    sz = np.bincount(lw.ravel())[1:]
    M = lab > 0
    sf = M & ~ndi.binary_erosion(M, iterations=2)
    li, ni = ndi.label(lab == CODE["IGL"])
    si = np.bincount(li.ravel())[1:]
    ring = ndi.binary_dilation(W) & ~W & M
    return dict(wm_enclosed=round(float(enc / max(W.sum(), 1)), 3), wm_largest=round(float(sz.max() / sz.sum()), 3) if n else 0.0,
                wm_pieces=int(n), edge_egl=round(float((lab[sf] == CODE["EGL"]).mean()), 3),
                igl_largest=round(float(si.max() / si.sum()), 3) if ni else 0.0, igl_pieces=int((si * PX ** 2 >= 2000).sum()),
                wm_ml_border=round(float((lab[ring] == CODE["ML"]).mean()), 3) if ring.any() else 0.0)


def wm_connect(lab, prm, px):
    """white matter is one tree (the IF labels: next to none of it enclosed by IGL): every WM island joins the
    main WM along the cheapest path through IGL that keeps to the middle of the IGL/WM core (cost 1/(1 + distance
    to ML/EGL/outside)), up to wm_bridge_max_um long, painted wm_bridge_um wide. A bridge keeps IGL on both sides
    (the path stays >= rad + 2 px from ML/EGL/outside) and is undone if it still splits the IGL band. Islands not
    joined become IGL when below wm_min_um2, or take the layer around them when that is mostly not IGL."""
    from skimage.graph import MCP_Geometric
    W = lab == CODE["WM"]
    lw, n = ndi.label(W)
    if n < 2:
        return lab
    sz = np.bincount(lw.ravel())
    sz[0] = 0
    main = lw == int(sz.argmax())
    core = W | (lab == CODE["IGL"])
    d = ndi.distance_transform_edt(core)
    rad = max(0, int(round((prm["wm_bridge_um"] / px - 1) / 2)))
    walk = W | ((lab == CODE["IGL"]) & (d >= rad + 2))
    cost = np.where(walk, 1.0 / (1.0 + d), np.inf)
    mcp = MCP_Geometric(cost, fully_connected=True)
    cum, _ = mcp.find_costs(list(zip(*np.nonzero(main))))
    out = lab.copy()
    def n_igl(L):                                    # IGL pieces of >= 10 px (4-connected)
        lb, k = ndi.label(L == CODE["IGL"])
        return int((np.bincount(lb.ravel())[1:] >= 10).sum())
    for i in np.argsort(-sz[1:]) + 1:
        if sz[i] == 0 or main[lw == i].any():
            continue
        m = lw == i
        cm = np.where(m, cum, np.inf)
        k = np.unravel_index(int(np.argmin(cm)), cm.shape)
        ok = np.isfinite(cm[k])
        if ok:
            tr = np.array(mcp.traceback(k))
            L_um = float(np.hypot(*np.diff(tr, axis=0).T).sum() * px) if len(tr) > 1 else 0.0
            ok = L_um <= prm["wm_bridge_max_um"]
        if ok:
            br = np.zeros_like(W)
            br[tr[:, 0], tr[:, 1]] = True
            if rad:
                br = ndi.binary_dilation(br, iterations=rad)
            trial = out.copy()
            trial[br & (trial == CODE["IGL"])] = CODE["WM"]
            if n_igl(trial) <= n_igl(out):
                out = trial
                continue
        ring = ndi.binary_dilation(m) & ~m & (lab > 0)
        v = lab[ring]
        if sz[i] * px ** 2 < prm["wm_min_um2"]:
            out[m] = CODE["IGL"]
        elif len(v) and (v == CODE["IGL"]).mean() < 0.5:     # WM against ML/EGL (IF: never): the layer around it
            v = v[v != CODE["WM"]]
            if len(v):
                out[m] = np.bincount(v).argmax()
    return out


# --------------------------------------------------------------------------- #
# evaluation on IF proxies
# --------------------------------------------------------------------------- #
def scores(lab, truth, M):
    ev = M & (truth > 0)
    out = dict(acc=float((lab[ev] == truth[ev]).mean()))
    for s in STATES:
        a, b_ = (lab == CODE[s]) & ev, (truth == CODE[s]) & ev
        out[s] = float(2 * (a & b_).sum() / max(a.sum() + b_.sum(), 1))
    return out


def baseline(inp):
    """the old Allen method (allen_nissl_template.segment_layers) on the same density and mask."""
    import allen_nissl_template as AT
    AT.configure("P7")
    g1 = np.clip(255 * (1 - inp["D"]), 0, 255)
    g1 = ndi.gaussian_filter(g1, 0.7)
    g1[~inp["M"]] = 230
    _, lab, _, _ = AT.segment_layers(g1, inp["M"])
    return lab


def evaluate(shorts=None, prm=PRM, base=True, carving="auto"):
    import quant_layers as QL
    shorts = shorts or ["s1_2", "s1_4", "s1_5", "s2_2", "s2_4", "s2_5", "s3_2", "s3_5", "s4_A", "s4_C", "s4_F", "s5_A", "s5_B",
                        "s5_C", "s5_E", "s5_F", "s5_G", "s6_C", "s6_G"]
    rows = []
    for s in shorts:
        t0 = time.time()
        inp = if_input(s, carving)
        lab, _ = segment(inp, prm)
        r = dict(section=s, method="columns", carving=carving, imaging=QL.genotype(s)[2], **scores(lab, inp["truth"], inp["M"]), **topology(lab))
        rows.append(r)
        if base:
            rows.append(dict(section=s, method="old_otsu", carving=carving, imaging=r["imaging"], **scores(baseline(inp), inp["truth"], inp["M"])))
        print(s, {k: round(v, 3) for k, v in r.items() if isinstance(v, float)},
              "old", {k: round(v, 3) for k, v in rows[-1].items() if isinstance(v, float)} if base else "", f"{time.time() - t0:.0f} s", flush=True)
    return pd.DataFrame(rows)


def allen_one(sec, prm=PRM, carving="old"):
    t0 = time.time()
    prm = dict(prm, cut_all_edges=prm.get("nissl_cut_all_edges", True))
    inp = allen_input(sec)
    if carving != "old":                    # the old outline is already carved the old way; add the band cuts
        inp["M"] = carve(inp["D"], inp["M"], "band")
    lab, info = segment(inp, prm)
    M0, grow_um2, fis_um = inp["M"], 0.0, 0.0
    if prm.get("nissl_fissures", True):     # v3: grow into cut-off folia, cut the fused-EGL fissures, label again
        Mg, grow_um2 = egl_grow(inp["D"], M0, lab, prm)
        Mc, line = egl_carve(inp["D"], Mg, lab, prm)
        fis_um = float(line.sum() * PX)
        inp = dict(inp, M=rejoin(Mc))
        if prm.get("deep_on", True):
            inp["deep"] = deep_region(inp["D"], inp["M"], lab, prm)
        lab, info = segment(inp, prm)
        if inp.get("deep") is not None:
            lab[inp["deep"]] = CODE["DEEP"]
            lab = deep_fill_holes(lab, inp["D"], prm)
    tifffile.imwrite(OUT / f"sec{sec}_labels.tif", lab, compression="zlib")
    np.savez_compressed(OUT / f"sec{sec}_columns.npz", b=info["b"], nc=info["nc"], cut=info["cut"], Tn=info["Tn"], cid=info["cid"], order=info["order"])
    a = {s_: float((lab == CODE[s_]).sum() * PX * PX / 1e6) for s_ in STATES}
    b, Tn, nc, cut = info["b"], info["Tn"], info["nc"], info["cut"]
    full = ~nc & ~cut & (b[:, 2] < Tn)
    th = {}
    for k, s_ in enumerate(("EGL", "ML", "IGL")):
        lo = b[:, k - 1] if k else 0
        v = (b[:, k] - lo)[full] * PX
        th[f"{s_}_thick_med_um"] = round(float(np.median(v)), 1) if len(v) else np.nan
    M = M0 & (inp["old"] > 0)
    agree = float((inp["old"][M] == lab[M]).mean())
    igl = lab == CODE["IGL"]
    lb, n = ndi.label(igl)
    big = np.bincount(lb.ravel())[1:].max() / max(igl.sum(), 1) if n else 0
    topo = topology(lab)
    return dict(sec=sec, **{f"{s_}_mm2": round(v, 4) for s_, v in a.items()}, **th, columns=int(len(Tn)),
                full_frac=round(float(full.mean()), 3), noncortex_frac=round(float(nc.mean()), 3), cut_frac=round(float(cut.mean()), 3), igl_largest_frac=round(float(big), 3), **topo,
                agree_old=round(agree, 3), grow_um2=round(grow_um2), fissure_cut_um=round(fis_um),
                deep_mm2=round(float((lab == CODE["DEEP"]).sum() * PX * PX / 1e6), 4), dur=json.dumps({k: round(v[0], 1) for k, v in info["dur"].items()}), seconds=round(time.time() - t0, 1))


def run_allen(secs=None, prm=PRM, carving="old", procs=8):
    from multiprocessing import Pool
    OUT.mkdir(parents=True, exist_ok=True)
    st = json.loads((ALLEN / "p7_nissl_stats.json").read_text())
    off = {r["sec"]: r["offset_um"] for r in st}
    secs = [s for s in (secs or sorted(off)) if (ALLEN / "sections" / f"sec{s}_crop.tif").exists()]
    with Pool(procs) as pool:
        rows = pool.starmap(allen_one, [(s, prm, carving) for s in secs])
    df = pd.DataFrame(rows)
    df.insert(1, "offset_um", df.sec.map(off))
    df.to_csv(OUT / "allen_summary.csv", index=False)
    return df


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "eval":
        df = evaluate(a[1:] or None)
        OUT.mkdir(parents=True, exist_ok=True)
        df.to_csv(OUT / "if_eval.csv", index=False)
        print(df.groupby("method")[["acc", "EGL", "ML", "IGL", "WM"]].mean().round(3))
    elif a and a[0] == "allen":
        carving = "old"
        if "--band" in a:
            carving = "band"
        df = run_allen([int(x) for x in a[1:] if x.isdigit()] or None, carving=carving)
        pd.set_option("display.width", 220)
        print(df.describe().round(3).to_string())
