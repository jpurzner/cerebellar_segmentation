"""
Linearize (flatten) the cerebellar cortex of Allen P4 crops: unroll the cortical sheet along the
outer face of the EGL so the layers become horizontal bands, and sample the counterstain and the
ISH signal into strips of (position along the surface) x (depth below it).

This is a port of the core of python/atlas_labels/scripts/flatten.py (branch atlas-labels-quant,
v1-v11 on the P7 sections), with its parameters, to what an Allen crop has before any trained
segmentation: tissue and an EGL candidate, both read from the counterstain (make_label_set.prelabel).

    python linearize.py                        # the label-set crops
    python linearize.py --genes Atoh1 Calb1    # near-midline sections of these genes
    python linearize.py --all --midline-um 400 # every ISH crop within 400 um of the midline

Steps (4 um grid; strips 2 um x 2 um):
  1. Cerebellum: Allen sections hold the whole brain, not a dissected cerebellum, so the tissue the
     reference may run round is cut down to the convex hull of the main EGL pieces (each piece's own
     hull, pieces under egl_keep_frac of the largest dropped: ventricle linings), padded hull_pad_um.
  2. Fissure midlines (flatten.midline): at P4 most fissures are closed, two EGL sheets fused with no
     background between. Seeds are EGL cells whose nearest cortex cell lies opposite to their
     neighbour's; each piece is joined to the open surface by the cheapest path through the EGL; cuts
     shallower than min_cut_um are dropped. The tissue is cut along them.
  3. Reference (flatten.reference): outer contours of the cut tissue, resampled every 2 um, smoothed
     8 um, with inward normals. The contour runs down one side of every fissure and back up the other.
  4. Columns (flatten.streamlines): streamlines of the smoothed signed-distance depth field, 2 um
     steps to depth_um, stopping when they leave the tissue, turn back or pass the core of a folium.
  5. Coverage (flatten.coverage): columns with EGL within cover_um of their first EGL-or-cortex sample
     (up to skip_um of meninges skipped), gaps up to cover_gap_um bridged. The covered runs at least
     min_run_um long whose columns reach a median min_reach_um are the cortex; the uncovered stretches
     (the cut across the peduncle) are left out. The strip starts at the anterior end (image left).

Known limitation: where a gene's signal in the EGL is strong enough to swamp the counterstain
(Neurod1 on the dorsal surface), the EGL candidate drops out, the hull cuts that surface off and the
cortex comes out as two or more strips instead of one. A trained segmentation, or the same brain's
Nissl section, would fix it at the source.

Output per crop, under <data>/linear/:
  <id>.npz   strips (depth x position): counterstain, ish, rgb, egl (candidate), valid; column
             positions in crop pixels; position (um) along the reference; run boundaries
  <id>.jpg   QC: crop with the reference line and every 50th column, and the strips
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage import measure, morphology
from skimage.graph import MCP_Geometric
from skimage.transform import resize

sys.path.insert(0, str(Path(__file__).resolve().parent))
from download_p4 import DEFAULT_OUT  # noqa: E402
from make_label_set import crop_id, prelabel  # noqa: E402
from stain import nuclear_density, unmix  # noqa: E402

G = 4.0          # um per grid cell
STEP = 2.0       # um per strip pixel, along the reference and in depth
PRM = dict(depth_um=300.0, pos_sigma_um=8.0, dir_sigma_um=16.0, near_sigma_um=8.0, far_sigma_um=24.0, blend_um=40.0,
           ridge_drop_um=8.0, stall_um=20.0, stall_frac=0.3, mid_jump_um=12.0, mid_cos=-0.3, min_cut_um=60.0,
           merge_um=8.0, spur_um=24.0, speck_um2=1500.0, cover_um=20.0, skip_um=40.0, cover_run_um=60.0,
           min_contour_um=300.0, furrow_close_um=40.0,
           # Allen-specific
           egl_keep_frac=0.15, hull_pad_um=12.0, min_run_um=300.0, rim_um=12.0, interior_keep_frac=0.25,
           vessel_um2=400.0, cover_gap_um=200.0, min_reach_um=100.0)


# ------------------------------------------------------------------------------- grid maps
def grid_maps(rgb: np.ndarray, treatment: str, um_px: float, prm=PRM):
    """tissue and EGL candidate on the 4 um grid, from the counterstain-only prelabel."""
    pl = prelabel(rgb, um_px, treatment)
    shape = (int(round(pl.shape[0] * um_px / G)), int(round(pl.shape[1] * um_px / G)))
    tissue = resize((pl > 0).astype(np.float32), shape, order=1, anti_aliasing=True) > 0.5
    egl = resize((pl == 3).astype(np.float32), shape, order=1, anti_aliasing=True) > 0.5
    return tissue, egl & tissue


def cerebellum(tissue: np.ndarray, egl: np.ndarray, prm=PRM) -> tuple[np.ndarray, np.ndarray]:
    """the cerebellum: the main EGL pieces, the tissue they enclose, and the thin rim outside them.

    1. EGL pieces under egl_keep_frac of the largest are dropped (ventricle linings).
    2. Candidate interior: non-EGL tissue inside the convex hull of the kept pieces, opened with a disk
       of rim_um so thin rims and slivers do not join pieces. The hull cuts the cerebellum off the
       brainstem across the peduncle.
    3. The interior is the piece(s) lining the inner face of the EGL: EGL contact at least
       interior_keep_frac of the best piece's. Midbrain or brainstem pressed against the outer face of
       the EGL touch it along one side only and are left out.
    4. A rim of rim_um outside the EGL is kept (pia), so the surface sits on the EGL's outer face."""
    e = ndi.binary_closing(egl, iterations=2)
    lab, n = ndi.label(e, structure=np.ones((3, 3), bool))
    if n == 0:
        return np.zeros_like(tissue), np.zeros_like(egl)
    sizes = ndi.sum(e, lab, range(1, n + 1))
    keep = 1 + np.nonzero(sizes >= prm["egl_keep_frac"] * sizes.max())[0]
    egl_k = np.isin(lab, keep) & egl
    # one hull over all kept pieces: the EGL candidate often breaks into an anterior and a posterior piece,
    # and separate hulls would leave out the wedge of core between them
    hull = morphology.convex_hull_image(egl_k)
    hull = ndi.binary_dilation(hull, iterations=int(round(prm["hull_pad_um"] / G)))
    r = max(1, int(round(prm["rim_um"] / G)))
    disk = morphology.disk(r).astype(bool)
    inner = ndi.binary_opening(tissue & hull & ~egl_k, structure=disk)
    pl, pn = ndi.label(inner)
    if pn:
        touch = ndi.binary_dilation(egl_k, iterations=r + 1)
        contact = np.asarray(ndi.sum(touch, pl, range(1, pn + 1)))
        good = 1 + np.nonzero(contact >= prm["interior_keep_frac"] * contact.max())[0]
        interior = np.isin(pl, good)
        interior = ndi.binary_dilation(interior, iterations=r) & tissue & hull & ~egl_k
    else:
        interior = np.zeros_like(tissue)
    rim = tissue & ~egl_k & ~interior & ndi.binary_dilation(egl_k, iterations=r)
    cb = fill_small_holes(egl_k | interior | rim, prm)
    cb = morphology.remove_small_objects(cb, max_size=int(20000 / G ** 2))
    return cb, egl_k & cb


def fill_small_holes(m: np.ndarray, prm=PRM) -> np.ndarray:
    """fill holes up to vessel_um2 (vessels); larger holes are left open: at P4 the open lumen at the base of
    a fissure is pial surface the reference has to run round (filled, it reads as cortex ringed by EGL and
    the fissure cut loops round it)."""
    holes = ndi.binary_fill_holes(m) & ~m
    lab, n = ndi.label(holes)
    if n == 0:
        return m
    sizes = np.asarray(ndi.sum(holes, lab, range(1, n + 1))) * G ** 2
    return m | np.isin(lab, 1 + np.nonzero(sizes <= prm["vessel_um2"])[0])


# ----------------------------------------------------------- ported from flatten.py (P7, v1)
def _pair(a, dy, dx):
    H, W = a.shape[-2:]
    y0, y1 = max(0, -dy), H - max(0, dy)
    x0, x1 = max(0, -dx), W - max(0, dx)
    return a[..., y0:y1, x0:x1], a[..., y0 + dy:y1 + dy, x0 + dx:x1 + dx], (slice(y0, y1), slice(x0, x1)), \
        (slice(y0 + dy, y1 + dy), slice(x0 + dx, x1 + dx))


def cut_depth(tissue, prm=PRM):
    k = int(round(prm["furrow_close_um"] / G))
    tc = ndi.binary_closing(np.pad(tissue, k + 1), structure=morphology.disk(k).astype(bool))[k + 1:-(k + 1), k + 1:-(k + 1)]
    return ndi.distance_transform_edt(tc | tissue) * G


def single_line(m, bg, prm=PRM):
    """merge strands closer than 2 x merge_um, skeletonize, trim spurs < spur_um (not at the mouth), widen to 2 cells."""
    r = max(1, int(round(prm["merge_um"] / G)))
    sk = morphology.skeletonize(ndi.binary_dilation(m, iterations=r) & ~bg)
    keep = ndi.binary_dilation(bg, iterations=r + 1)
    nb = np.ones((3, 3), int)
    for _ in range(int(round(prm["spur_um"] / G))):
        deg = ndi.convolve(sk.astype(int), nb, mode="constant") - 1
        ends = sk & (deg <= 1) & ~keep
        if not ends.any():
            break
        sk &= ~ends
    sk |= m & keep
    return ndi.binary_dilation(sk, structure=np.ones((2, 2), bool))


def midline(egl, tissue, prm=PRM):
    """fissure midlines inside fused EGL, each joined to the open surface (flatten.midline).

    Allen difference: the counterstain EGL candidate stops a few um short of the tissue edge, leaving a thin
    rim of 'not EGL' tissue (pia, meninges, the sparse outer edge of the EGL) outside it. Counted as cortex,
    that rim puts cortex on both sides of every EGL cell and the whole EGL reads as a fused fissure. So only
    thick non-EGL tissue is cortex (opened with a disk of rim_um); thin rims count with the EGL."""
    bg = ~tissue
    big = morphology.remove_small_objects(cortex_map(egl, tissue, prm), max_size=int(prm["speck_um2"] / G ** 2),
                                          connectivity=2)
    E = (tissue & ~big)                                    # EGL, plus rims and specks that are not cortex
    cortex = big
    if not cortex.any() or not E.any():
        return np.zeros_like(tissue)
    dist, ind = ndi.distance_transform_edt(~cortex, return_indices=True)
    rr, cc = np.indices(E.shape)
    v = np.stack([ind[0] - rr, ind[1] - cc]).astype(np.float32)
    cand = E & ~ndi.binary_dilation(bg) & (dist >= 1.5)
    seeds = np.zeros_like(E)
    jump = prm["mid_jump_um"] / G
    for dy, dx in ((0, 1), (1, 0), (1, 1), (1, -1)):
        ca, cb, sa, sb = _pair(cand, dy, dx)
        va, vb, _, _ = _pair(v, dy, dx)
        ia, ib, _, _ = _pair(ind.astype(np.float32), dy, dx)
        dot = (va * vb).sum(0)
        na, nb = np.hypot(*va), np.hypot(*vb)
        far = np.hypot(*(ia - ib)) > jump
        hit = ca & cb & (dot < prm["mid_cos"] * na * nb) & far
        seeds[sa] |= hit
        seeds[sb] |= hit
    seeds = morphology.remove_small_objects(seeds, max_size=2, connectivity=2)
    passable = E | seeds
    cost = np.where(passable, 1.0 / (1.0 + dist) ** 2, np.inf)
    cost[seeds] = np.minimum(cost[seeds], 0.02)
    starts = np.argwhere(passable & ndi.binary_dilation(bg))
    paths = np.zeros_like(seeds)
    if len(starts) and seeds.any():
        m = MCP_Geometric(cost, fully_connected=True)
        cum, _ = m.find_costs(starts)
        comp, _ = ndi.label(seeds, structure=np.ones((3, 3), bool))
        touch = ndi.binary_dilation(bg)
        for k, sl in enumerate(ndi.find_objects(comp), start=1):
            cells = np.argwhere(comp[sl] == k) + [sl[0].start, sl[1].start]
            if touch[cells[:, 0], cells[:, 1]].any():
                continue
            cv = cum[cells[:, 0], cells[:, 1]]
            if not np.isfinite(cv).any():
                continue
            for r_, c_ in m.traceback(tuple(cells[int(np.argmin(cv))])):
                paths[r_, c_] = True
    mid = single_line(seeds | paths, bg, prm) & tissue
    comp, nc = ndi.label(mid, structure=np.ones((3, 3), bool))
    if nc:
        deep = np.asarray(ndi.maximum(cut_depth(tissue, prm), comp, index=np.arange(1, nc + 1)))
        mid = np.r_[False, deep >= prm["min_cut_um"]][comp]
    return mid


def _resample(P, closed, step):
    if closed:
        if np.allclose(P[0], P[-1]):
            P = P[:-1]
        P = np.vstack([P, P[:1]])
    L = np.r_[0, np.cumsum(np.hypot(*np.diff(P, axis=0).T))]
    n = max(int(L[-1] / step), 2)
    t = np.linspace(0, L[-1], n, endpoint=not closed)
    return np.c_[np.interp(t, L, P[:, 0]), np.interp(t, L, P[:, 1])]


def reference(tissue, mid, prm=PRM):
    """contours of the cut tissue (grid units, 2 um apart), inward normals, closed flags (flatten.reference).
    Only vessel-sized holes are filled (fill_small_holes), so the line runs round open fissure lumens."""
    cut = fill_small_holes(tissue, prm) & ~mid
    cut = morphology.remove_small_objects(cut, max_size=int(20000 / G ** 2))
    phi = ndi.distance_transform_edt(cut) - ndi.distance_transform_edt(~cut)
    phi = ndi.gaussian_filter(phi.astype(np.float32), prm["near_sigma_um"] / G)
    gy, gx = np.gradient(phi)
    out = []
    for C in measure.find_contours(np.pad(cut, 1).astype(np.float32), 0.5):
        C = C - 1.0
        closed = bool(np.allclose(C[0], C[-1]))
        if np.hypot(*np.diff(C, axis=0).T).sum() * G < prm["min_contour_um"]:
            continue
        Q = _resample(C, closed, STEP / G)
        Q = ndi.gaussian_filter1d(Q, prm["pos_sigma_um"] / STEP, axis=0, mode="wrap" if closed else "nearest")
        t = ndi.gaussian_filter1d(Q, prm["dir_sigma_um"] / STEP, axis=0, order=1, mode="wrap" if closed else "nearest")
        n = np.c_[-t[:, 1], t[:, 0]]
        n /= np.maximum(np.hypot(*n.T), 1e-6)[:, None]
        g = np.stack([ndi.map_coordinates(gy, Q.T, order=1), ndi.map_coordinates(gx, Q.T, order=1)], 1)
        if np.mean((n * g).sum(1)) < 0:
            n = -n
        out.append(dict(Q=Q, n=n, closed=closed))
    return out, cut


def streamlines(Q, n0, cut, prm=PRM):
    """column sample positions (N, Dn, 2) in grid units along the depth field, and validity (flatten.streamlines)."""
    phi = (ndi.distance_transform_edt(cut) - ndi.distance_transform_edt(~cut)).astype(np.float32)
    fields = [np.gradient(ndi.gaussian_filter(phi, s / G)) for s in (prm["near_sigma_um"], prm["far_sigma_um"])]

    def direction(x, prev, depth_um):
        a = min(depth_um / prm["blend_um"], 1.0)
        d = np.zeros_like(x)
        for w, (gy, gx) in ((1 - a, fields[0]), (a, fields[1])):
            if w == 0:
                continue
            g = np.stack([ndi.map_coordinates(gy, x.T, order=1, mode="nearest"),
                          ndi.map_coordinates(gx, x.T, order=1, mode="nearest")], 1)
            d += w * g / np.maximum(np.hypot(*g.T), 1e-9)[:, None]
        m = np.hypot(*d.T)
        d = d / np.maximum(m, 1e-9)[:, None]
        d[m < 1e-6] = prev[m < 1e-6]
        return d

    N, Dn = len(Q), int(prm["depth_um"] / STEP)
    h = STEP / G
    X = np.zeros((N, Dn, 2), np.float32)
    valid = np.zeros((N, Dn), bool)
    x = Q.astype(np.float64).copy()
    prev = n0.astype(np.float64)
    alive = np.ones(N, bool)
    top = np.zeros(N)
    hist = []
    lag = int(prm["stall_um"] / STEP)
    for k in range(Dn):
        step = h / 2 if k == 0 else h
        depth = (k + 0.5) * STEP
        d1 = direction(x, prev, depth)
        d2 = direction(x + d1 * step / 2, d1, depth)
        xn = x + d2 * step
        ph = ndi.map_coordinates(phi, xn.T, order=1, mode="constant", cval=-1.0)
        turned = (d2 * prev).sum(1) < 0
        stalled = (ph - hist[-lag]) < prm["stall_frac"] * lag * h if len(hist) >= lag else np.zeros(N, bool)
        alive &= ((ph > -0.5) | (k < 3)) & (ph >= top - prm["ridge_drop_um"] / G) & ~turned & \
            ~(stalled & (k * STEP > 2 * prm["stall_um"]))
        top = np.maximum(top, ph)
        hist.append(ph)
        X[:, k] = xn
        valid[:, k] = alive
        x = np.where(alive[:, None], xn, x)
        prev = np.where(alive[:, None], d2, prev)
    return X, valid


def cortex_map(egl, tissue, prm=PRM):
    """non-EGL tissue thicker than 2 x rim_um (the cortex proper: ML, PCL, IGL, white matter)."""
    k = max(1, int(round(prm["rim_um"] / G)))
    c = ndi.binary_opening(tissue & ~egl, structure=morphology.disk(k).astype(bool))
    c = morphology.remove_small_objects(c, max_size=int(prm["speck_um2"] / G ** 2), connectivity=2)
    return tissue & ~egl & ndi.binary_dilation(c, iterations=k)


def coverage(Egl, Ctx, valid, prm=PRM):
    """columns with EGL within cover_um of their first EGL-or-cortex sample, after skipping up to skip_um of
    leading tissue that is neither (meninges, the rim outside the EGL) (flatten.coverage). Then gaps up to
    cover_gap_um are bridged (the P4 EGL candidate drops out for short stretches; the cut across the peduncle
    is ~1 mm and stays out) and runs shorter than cover_run_um dropped."""
    k = int(prm["cover_um"] / STEP)
    known = (Egl | Ctx) & valid
    lead = np.where(known.any(1), np.argmax(known, 1), 0)
    lead = np.minimum(lead, int(prm["skip_um"] / STEP))
    idx = np.minimum(lead[:, None] + np.arange(k)[None, :], Egl.shape[1] - 1)
    rows = np.arange(Egl.shape[0])[:, None]
    c = (Egl[rows, idx] & valid[rows, idx]).any(1)
    r = max(1, int(prm["cover_run_um"] / STEP / 2))
    rg = max(1, int(prm["cover_gap_um"] / STEP / 2))
    c = ndi.binary_opening(np.pad(c, r, mode="wrap"), np.ones(2 * r + 1, bool))[r:-r]
    c = ndi.binary_closing(np.pad(c, rg, mode="wrap"), np.ones(2 * rg + 1, bool))[rg:-rg]
    return c


def _runs(m: np.ndarray, closed: bool) -> list[tuple[int, int]]:
    """[start, end) index runs of True; on a closed contour a run may wrap (end > len)."""
    n = len(m)
    if m.all():
        return [(0, n)]
    if not m.any():
        return []
    if closed:
        s = int(np.argmin(m))                         # rotate so index 0 is a False
        idx = (np.arange(n) + s) % n
        out, i = [], 0
        mm = m[idx]
        while i < n:
            if mm[i]:
                j = i
                while j < n and mm[j]:
                    j += 1
                out.append((i + s, j + s))
                i = j
            else:
                i += 1
        return out
    d = np.diff(np.r_[0, m.astype(int), 0])
    return list(zip(np.nonzero(d == 1)[0], np.nonzero(d == -1)[0]))


# --------------------------------------------------------------------------------- linearize
def linearize(rgb: np.ndarray, treatment: str, um_px: float, prm=PRM) -> dict:
    tissue, egl = grid_maps(rgb, treatment, um_px, prm)
    cb, egl = cerebellum(tissue, egl, prm)
    mid = midline(egl, cb, prm)
    refs, cut = reference(cb, mid, prm)
    nuc = nuclear_density(rgb, treatment).astype(np.float32)
    ish = unmix(rgb)[1].astype(np.float32) if treatment.upper() == "ISH" else np.zeros_like(nuc)
    g2p = G / um_px                                      # grid cell -> crop pixels

    ctx = cortex_map(egl, cb, prm)
    strips = []
    for ci, R in enumerate(refs):
        X, valid = streamlines(R["Q"], R["n"], cut, prm)
        Eg = ndi.map_coordinates(egl.astype(np.float32), X.reshape(-1, 2).T, order=0, mode="constant").reshape(valid.shape) > 0.5
        Cx = ndi.map_coordinates(ctx.astype(np.float32), X.reshape(-1, 2).T, order=0, mode="constant").reshape(valid.shape) > 0.5
        cover = coverage(Eg, Cx, valid, prm)
        reach = valid.sum(1) * STEP                       # how deep each column gets (um)
        for s, e in _runs(cover, R["closed"]):
            if (e - s) * STEP < prm["min_run_um"]:
                continue
            idx = np.arange(s, e) % len(R["Q"])
            if np.median(reach[idx]) < prm["min_reach_um"]:   # an EGL-only sliver, not cortex
                continue
            strips.append(dict(contour=ci, idx=idx, X=X[idx], valid=valid[idx], egl=Eg[idx], Q=R["Q"][idx]))
    # anterior (image left) end first: orient each strip so it starts at its leftmost end, longest strip first
    for S in strips:
        if S["Q"][0, 1] > S["Q"][-1, 1]:
            for k in ("idx", "X", "valid", "egl", "Q"):
                S[k] = S[k][::-1]
    strips.sort(key=lambda S: -len(S["idx"]))

    out = []
    for S in strips:
        P = S["X"].reshape(-1, 2).T * g2p                # crop pixel coords (row, col)
        def samp(img, order=1):
            return ndi.map_coordinates(img, P, order=order, mode="constant", cval=0).reshape(S["valid"].shape).T
        rgb_s = np.stack([samp(rgb[..., c].astype(np.float32)) for c in range(3)], -1)
        v = S["valid"].T
        out.append(dict(
            counterstain=np.where(v, samp(nuc), np.nan).astype(np.float32),
            ish=np.where(v, samp(ish), np.nan).astype(np.float32),
            rgb=np.where(v[..., None], rgb_s, 255).clip(0, 255).astype(np.uint8),
            egl=(S["egl"].T & v), valid=v,
            ref_px=(S["Q"] * g2p).astype(np.float32), cols_px=(S["X"] * g2p).astype(np.float32),
            length_um=len(S["idx"]) * STEP))
    return dict(strips=out, n_cuts=int(ndi.label(mid)[1]), cb=cb, egl=egl, mid=mid, g2p=g2p)


# ------------------------------------------------------------------------------------- QC
def qc_figure(rgb, res: dict, title: str, path: Path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    strips = res["strips"]
    n = max(1, len(strips))
    fig = plt.figure(figsize=(14, 5.5 + 2.4 * n))
    gs = fig.add_gridspec(1 + n, 2, height_ratios=[5.5] + [2.4] * n, width_ratios=[1, 1])
    ax = fig.add_subplot(gs[0, 0])
    ax.imshow(rgb)
    g2p = res["g2p"]
    cols = plt.cm.viridis(np.linspace(0, 1, n))
    for k, S in enumerate(strips):
        R = S["ref_px"]
        ax.plot(R[:, 1], R[:, 0], "-", color=cols[k], lw=1.6)
        ax.plot(R[0, 1], R[0, 0], "o", color=cols[k], ms=6)
        for j in range(0, len(R), 25):                     # a column every 50 um
            m = S["valid"][:, j]
            C = S["cols_px"][j][m]
            ax.plot(C[:, 1], C[:, 0], "-", color="w", lw=0.5, alpha=0.8)
    mid = np.argwhere(res["mid"]) * g2p
    if len(mid):
        ax.plot(mid[:, 1], mid[:, 0], ",", color="r")
    ax.set_title(f"{title}\n{len(strips)} strip(s); fissure cuts (red): {res['n_cuts']}; o = strip start", fontsize=9)
    ax.axis("off")
    ax2 = fig.add_subplot(gs[0, 1])
    ov = rgb.copy()
    cbm = resize(res["cb"].astype(np.float32), rgb.shape[:2], order=0) > 0.5
    em = resize(res["egl"].astype(np.float32), rgb.shape[:2], order=0) > 0.5
    ov[~cbm] = (ov[~cbm] * 0.35 + 255 * 0.65).astype(np.uint8)
    ov[em] = (ov[em] * 0.5 + np.array([0, 190, 255]) * 0.5).astype(np.uint8)
    ax2.imshow(ov)
    ax2.set_title("cerebellum (unfaded) and EGL candidate (blue), from the counterstain", fontsize=9)
    ax2.axis("off")
    for k, S in enumerate(strips):
        L = S["length_um"]
        ext = [0, L, 300, 0]
        a = fig.add_subplot(gs[1 + k, 0])
        a.imshow(S["rgb"], aspect="auto", extent=ext)
        a.set_ylabel("depth (um)")
        a.set_title(f"strip {k + 1}: RGB ({L:.0f} um)", fontsize=8, color=cols[k])
        b = fig.add_subplot(gs[1 + k, 1])
        cs = S["counterstain"]
        b.imshow(np.nan_to_num(cs, nan=0), aspect="auto", extent=ext, cmap="gray_r",
                 vmax=np.nanpercentile(cs, 99) if np.isfinite(cs).any() else 1)
        ish = S["ish"]
        if np.nanmax(np.nan_to_num(ish)) > 0:
            b.contour(np.linspace(0, L, ish.shape[1]), np.linspace(0, 300, ish.shape[0]),
                      ndi.gaussian_filter(np.nan_to_num(ish), 3), levels=[np.nanpercentile(ish, 97)],
                      colors="m", linewidths=0.6)
        b.set_title("counterstain (grey); ISH top 3% (magenta)", fontsize=8)
        for x in (a, b):
            x.set_xlabel("position along the EGL surface (um)")
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def run_one(r: dict, data: Path, out: Path, figure: bool = True) -> dict:
    rgb = np.asarray(Image.open(data / r["file"]).convert("RGB"))
    res = linearize(rgb, r["treatment"], r["resolution_um"])
    cid = crop_id(r)
    arrays = {}
    for k, S in enumerate(res["strips"]):
        for key, val in S.items():
            arrays[f"s{k}_{key}"] = val
    np.savez_compressed(out / f"{cid}.npz", n_strips=len(res["strips"]), step_um=STEP,
                        meta=json.dumps({k: v for k, v in r.items()}), **arrays)
    if figure:
        qc_figure(rgb, res, f"{cid}  ({r['gene']} {r['treatment']}, {r['from_midline_um']:.0f} um from midline)",
                  out / f"{cid}.jpg")
    return dict(id=cid, n_strips=len(res["strips"]), lengths_um=[round(S["length_um"]) for S in res["strips"]],
                n_cuts=res["n_cuts"])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", type=Path, default=DEFAULT_OUT)
    sel = ap.add_mutually_exclusive_group()
    sel.add_argument("--genes", nargs="+", help="near-midline sections of these genes (and Nissl if 'NISSL')")
    sel.add_argument("--all", action="store_true", help="every crop within --midline-um")
    ap.add_argument("--midline-um", type=float, default=400.0)
    ap.add_argument("--no-figures", action="store_true")
    args = ap.parse_args()

    rows = json.loads((args.data / "manifest.json").read_text())
    if args.genes or args.all:
        rows = [r for r in rows if r["from_midline_um"] <= args.midline_um and (args.all or r["gene"] in args.genes)]
    else:
        ids = {x["id"] for x in json.loads((args.data / "label_set" / "label_set.json").read_text())}
        rows = [r for r in rows if crop_id(r) in ids]
    out = args.data / "linear"
    out.mkdir(parents=True, exist_ok=True)
    summary = []
    for r in sorted(rows, key=lambda r: (r["gene"], r["section_number"])):
        try:
            s = run_one(r, args.data, out, not args.no_figures)
        except Exception as e:  # noqa: BLE001 - one bad crop should not stop the batch
            s = dict(id=crop_id(r), error=repr(e)[:300])
        summary.append(s)
        print(s, flush=True)
    (out / "summary.json").write_text(json.dumps(summary, indent=1))


if __name__ == "__main__":
    main()
