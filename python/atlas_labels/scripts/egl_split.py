"""
Outer / inner EGL (2026-12-21; the user: "our current segmentation does not separate the inner EGL which is p27
positive from the outer EGL. this is a critical distinction").

The network has one EGL class. This step divides that EGL into the outer EGL (oEGL, p27-negative, proliferating) and the
inner EGL (iEGL, p27-positive, postmitotic) from the p27 stain, with one boundary per column of the unrolled section:

  1. p27 of every column (outputs/pipeline/<id>.npz, S_p27, 1 um smoothing; 4 um along the surface) on a local scale:
     0 = median p27 of the ML, 1 = median p27 of the IGL, both over the measured columns within WIN_UM / 2 = 250 um along
     the surface, so that uneven staining or bleaching does not move the boundary (IGL - ML at least a quarter of the
     section's own difference)
  2. the boundary of a column is the upper edge of the p27+ band: the depth with the least p27 over MID (0.5) above it
     plus p27 under MID within EDGE_UM (12 um) below it (c = 2 (p - MID), clipped to +-1). Tissue further down does not
     count, so p27- tissue under the band (a thick, obliquely cut EGL) cannot pull the boundary below the band.
  2b. (v4) a column has a p27+ band if some BAND_UM (6 um) of its EGL averages past MID. A column without one (p27
     labelling eroded, as it can be in the cKO, or too faint) says nothing about its boundary: it takes the inner-EGL
     thickness of the nearest banded columns on either side (median of NFLANK = 5 each side, interpolated across the
     gap). Every EGL column keeps an inner EGL: the outer EGL never touches the ML (the user, 2026-12-22: "no outer EGL
     should directly contact the molecular layer, not in the ezh2 cko the density of the p27 labeling can be eroded")
  3. neighbouring columns (2 um apart) are solved together (Viterbi): a step of the boundary between them costs LAM per
     2 um, so that a gap between two p27+ cells does not notch it
  4. the label map: every EGL cell of the 4 um grid takes the side of the nearest column sample (v3: cells further than
     FAR cells from any column took their own p27, which fails where p27 is eroded); specks under SPECK_UM2 join the
     other sublayer; every EGL cell touching the ML (or IGL, WM) is inner EGL

Settings chosen on agreement with the curated labels and on what the unrolled strips show, not on the genotype test
(2026-12-21):
  v1  step fit over the whole EGL, section-wide scale, LAM 2: agreement 20x 0.78, 10x 0.74, hand-corrected s1_2 0.85;
      columns without inner EGL, median section 7 % (gaps between p27+ cells, local dimming)
  v2  local scale, 4 um along the surface, LAM 8: 0.82 / 0.81 / 0.84; without inner EGL 1 %. The strips then showed
      stretches of 20-90 um (1-6 % of columns, EGL 60-90 um thick) where a clear p27+ band lay inside the outer EGL: the
      step fit counts p27- tissue under the band against the inner EGL and dropped the boundary to the EGL's bottom
  v3  the upper edge of the band, EDGE_UM 12, LAM 4: 0.84 / 0.85 / 0.84; p27+ bands left in the outer EGL, median
      section 2.3 % -> 0.3 % of columns; without inner EGL 0.5 %. EDGE_UM 8-16 and LAM 2-4 give the same.
  v4  (2026-12-22) the user's rule that the outer EGL never touches the ML. v3 broke it in 0.1-6 % of measured
      columns (no inner EGL; s4_A 5.9 %, s3_2 4.9 %) and in 0.5-12 % of the label map's EGL cells along the ML; these
      were the columns without a p27+ band (WT 1.3 % / 3.0 % of columns at 20x / 10x, cKO 2.7 % / 5.9 %, p 0.16). Now
      0 in both. Agreement with the curated labels: columns 0.837 / 0.852 (20x / 10x; v3 0.836 / 0.851), in the
      columns without a band s1_2 0.77 -> 0.85; label map 0.828 / 0.844 (v3 0.827 / 0.842). Tried and dropped for the
      label map: the inner EGL by distance from the ML (inner share 0.64 against the columns' 0.58; s1_2 0.80).
  v5  (2026-12-22, now; the user: "yes, build the mirror rule. i would created a new label for the cut surface ... we will
      need to add a label for damage. there are a couple areas where the egl is torn") the mirror rule: an EGL cell
      touching the pia is outer EGL (surface_labels: pia = the outside along the unrolled surface, meninges in fused
      fissures, the fissure cuts; not the cut surface at the deep nuclei, not the pockets at the EGL / ML border, which
      count as ML); a cell touching both the pia and the ML keeps its column's side; every column keeps one sample of
      each (both()); no rules in the damage (torn EGL), and damaged columns are not measured (WT 0.4-1.1 %, cKO
      0.7-3.3 % of measured columns per mouse). v4 had inner EGL in 2-19 % of EGL cells on the pia, now 0-0.6 %.
      Agreement: columns unchanged (+-0.003); label map against s1_2 (hand-corrected) 0.845 -> 0.847, against the 17
      semi-automated maps 0.828 -> 0.813 / 0.844 -> 0.832 (20x / 10x): those maps put inner EGL on the pia (median 25 %
      of their EGL cells there, s1_2 4 %).
What the strips show that is not an error of the split:
  - the network's EGL ends about 4 um below the p27 half-way point and 6 um below the DAPI one, in every section and
    both genotypes: the label convention. It adds the same few um to every inner EGL.
  - 4 % of columns have no outer EGL: all on fissure cuts (99.6 %, against 56 % of all columns), where the EGL is thin
    (22 um) and p27+ from the cut; across the cut the other side has little outer EGL too (the two sides together
    14 um, against 36 um at other cuts), so the cut is not off-centre: the outer EGL is thin there.
  - p27+ cells in the upper ML (single cells, 1-2 columns wide): 20x cKO 9.6 % of columns, WT 4.1 %.

This replaces the earlier count of p27+ samples per column (iEGLp27_thick_*), which put the dim lowest tenth of the inner
EGL, where it borders the ML, into the outer EGL.

    python3 scripts/egl_split.py validate     # against the curated inner / outer labels (s1_2 hand-corrected; 17 others semi-automated)
    python3 scripts/egl_split.py run          # all sections -> outputs/pipeline/egl_split/<id>.npz (b, grid7), egl_split/sections.csv
    python3 scripts/egl_split.py stats        # cKO - WT, with the checks (other MID, less smoothing, the v2 step fit, section-wide scale, EGL-only scale)

grid7 codes: 0 background, 1 unassigned, 3 ML, 4 IGL, 5 WM (as grid_labels), 2 outer EGL, 6 inner EGL.

Also written back (merge): stain levels of the outer and inner EGL from this split ({st}_oEGL, {st}_iEGL, _rel_ML,
_ml_igl; the earlier outer / inner halves of the EGL by depth are kept as {st}_oEGLhalf ...), and the layer profiles
(quant/profiles.npz <id>__layer_<st>: the first NBIN/2 bins across the outer EGL, the next NBIN/2 across the inner EGL,
each scaled to its own thickness; then the ML and the IGL's first 40 um as before).
"""
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from scipy.stats import trim_mean

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import quant_layers as QL  # noqa: E402
import surface_labels as SL  # noqa: E402

OUT = CP.OUT / "egl_split"
MID, LAM, FAR, SPECK_UM2 = 0.5, 4.0, 2.0, 400.0
EDGE_UM = 12.0
BAND_UM, NFLANK = 6.0, 5                                      # v4: a column has a p27+ band if some 6 um of its EGL is past the cut
WIN_UM, ALONG_UM = 500.0, 4.0
OEGL, IEGL = 2, 6


def geometry(Z):
    """columns: lead, eb, it ... ; has = EGL at the top; cnt = the measured columns (as cerebellum_pipeline.measure)."""
    L, valid = Z["L"], Z["valid"]
    C = QL.column_layers(L, valid, CP.STEP)
    errc = np.zeros(len(L), bool)
    for k in Z.files:
        if k.startswith("err_"):
            errc |= Z[k].astype(bool)
    errc = ndi.binary_dilation(errc, iterations=int(CP.ERR_PAD_UM / CP.STEP))
    has = (C["lead"] >= 0) & (C["eb"] > C["lead"])
    cnt = Z["ok"].astype(bool) & (C["lead"] >= 0) & (C["it"] > C["eb"]) & ~errc
    return C, has, cnt


def levels(p, C, cnt):
    """section p27 of the ML and the IGL: median over the measured columns of the column's mean (as measure)."""
    k = np.arange(p.shape[1])[None, :]
    out = []
    for lo, hi in ((C["eb"], C["it"]), (C["it"], C["ib"])):
        m = (k >= lo[:, None]) & (k < hi[:, None]) & np.isfinite(p) & cnt[:, None]
        v = np.where(m, np.nan_to_num(p), 0).sum(1) / np.maximum(m.sum(1), 1)
        out.append(float(np.median(v[m.any(1)])))
    return out


def scaled(p, C, cnt, win_um=WIN_UM, along_um=ALONG_UM):
    """p27 on the local scale (0 = ML, 1 = IGL, medians within +-win_um / 2 along the surface), smoothed along the surface.
    win_um=None: one scale for the section."""
    lo, hi = levels(p, C, cnt)
    if win_um is None:
        a, d = lo, hi - lo
    else:
        n = len(p)
        k = np.arange(p.shape[1])[None, :]
        w = int(win_um / CP.STEP / 2)
        c = np.arange(0, n, 10)
        lv = []
        for x, y in ((C["eb"], C["it"]), (C["it"], C["ib"])):
            m = (k >= x[:, None]) & (k < y[:, None]) & np.isfinite(p) & cnt[:, None]
            v = np.where(m.any(1), np.where(m, np.nan_to_num(p), 0).sum(1) / np.maximum(m.sum(1), 1), np.nan)
            u = [np.nanmedian(v[max(0, i - w):i + w + 1]) if np.isfinite(v[max(0, i - w):i + w + 1]).sum() > w / 10 else np.nan for i in c]
            lv.append(np.interp(np.arange(n), c, pd.Series(u).interpolate(limit_direction="both").to_numpy())[:, None])
        a, d = lv[0], np.maximum(lv[1] - lv[0], 0.25 * (hi - lo))
    q = (p - a) / d
    if along_um:
        ok = np.isfinite(q)
        s = along_um / CP.STEP
        q = np.where(ok, ndi.gaussian_filter1d(np.nan_to_num(q), s, axis=0) / np.maximum(ndi.gaussian_filter1d(ok.astype(np.float32), s, axis=0), 1e-3), np.nan)
    return q


def egl_scale(p, C, has, win_um=400.0):
    """a check that uses no ML or IGL level: 0 = the local p27 of the outer third of the EGL, 1 = its local peak band (the
    60-85 % depth of the EGL), medians over +-win/2 along the surface."""
    n = len(p)
    k = np.arange(p.shape[1])[None, :]
    t = (C["eb"] - C["lead"])[:, None]
    u = (k - C["lead"][:, None]) / np.maximum(t, 1)
    def band(a, b):
        m = (u >= a) & (u < b) & has[:, None] & np.isfinite(p)
        return np.where(m.any(1), np.where(m, np.nan_to_num(p), 0).sum(1) / np.maximum(m.sum(1), 1), np.nan)
    lo, hi = band(0.05, 0.33), band(0.6, 0.85)
    w = int(win_um / CP.STEP / 2)
    st = 10
    c = np.arange(0, n, st)
    f = lambda v: np.interp(np.arange(n), c, pd.Series([np.nanmedian(v[max(0, i - w):i + w + 1]) if np.isfinite(v[max(0, i - w):i + w + 1]).any()
                                                        else np.nan for i in c]).interpolate(limit_direction="both").to_numpy())
    return f(lo)[:, None], f(hi)[:, None]


def band(q, C, mid=MID):
    """v4: columns with a p27+ band: some BAND_UM of the EGL whose mean scaled p27 is past mid. A column without one
    (p27 eroded or too faint there) says nothing about where its boundary is."""
    w = max(int(round(BAND_UM / CP.STEP)), 1)
    qs = ndi.uniform_filter1d(np.nan_to_num(q, nan=-1.0), w, axis=1, mode="nearest")
    k = np.arange(q.shape[1])[None, :]
    inside = (k - w // 2 >= C["lead"][:, None]) & (k + (w - 1) // 2 < C["eb"][:, None])
    return (np.where(inside, qs, -9.0) >= mid).any(1)


def fill(b, ok, C, has, piece):
    """v4: columns without a p27+ band take the inner-EGL thickness of the nearest banded columns on either side (median of
    NFLANK each side, interpolated across the gap); a stretch with no banded column takes the section's median inner share.
    Then every EGL column keeps at least one inner sample: the outer EGL does not touch the ML."""
    b = b.copy()
    n = len(b)
    T = C["eb"] - C["lead"]
    inner = (C["eb"] - b).astype(float)
    todo = np.zeros(n, bool)
    starts = np.flatnonzero(has & ~(np.r_[False, has[:-1]] & np.r_[False, piece[1:] == piece[:-1]]))
    for s in starts:
        e = s
        while e < n and has[e] and piece[e] == piece[s]:
            e += 1
        o = ok[s:e]
        for r0, r1 in zip(*[np.flatnonzero(np.diff(np.r_[0, (~o).astype(int), 0]))[i::2] for i in (0, 1)]):
            L = np.flatnonzero(o[:r0])[-NFLANK:]
            R = r1 + np.flatnonzero(o[r1:])[:NFLANK]
            if len(L) == 0 and len(R) == 0:
                todo[s + r0:s + r1] = True
                continue
            vl = np.median(inner[s + L]) if len(L) else np.median(inner[s + R])
            vr = np.median(inner[s + R]) if len(R) else vl
            t = (np.arange(r0, r1) - r0 + 1) / (r1 - r0 + 1)
            inner[s + r0:s + r1] = vl + (vr - vl) * t
    if todo.any():
        f = np.median((inner / np.maximum(T, 1))[has & ok]) if (has & ok).any() else 0.5
        inner[todo] = f * T[todo]
    b = np.where(has, C["eb"] - np.round(inner).astype(int), b)
    return np.where(has, np.clip(b, C["lead"], C["eb"] - 1), b)


def both(b, C, has):
    """v5: every EGL column of two samples or more keeps one outer sample (2 um) and one inner sample: the outer EGL is at
    the pia, the inner EGL at the ML (the user, 2026-12-22)."""
    T = C["eb"] - C["lead"]
    lo = C["lead"] + (T >= 2)
    return np.where(has, np.clip(b, lo, C["eb"] - 1), b)


def boundary(q, C, has, piece, mid=MID, lam=LAM, edge_um=EDGE_UM, fill_gaps=True, outer_min=True):
    """boundary index per column (first inner-EGL sample; eb = no inner EGL), -1 without EGL. q = scaled p27.
    edge_um=None: step fit over the whole EGL (the first version) (least sum of 2 (p - MID) above the boundary). edge_um=W: the upper edge of
    the p27+ band: p27+ samples above the boundary plus p27- samples within W below it (what lies deeper is ignored)."""
    n = len(q)
    b = np.full(n, -1)
    T = (C["eb"] - C["lead"])
    c = np.clip(2 * (np.nan_to_num(q, nan=mid) - mid), -1, 1)
    ok = band(q, C, mid) if fill_gaps else np.ones(n, bool)
    starts = np.flatnonzero(has & ~(np.r_[False, has[:-1]] & np.r_[False, piece[1:] == piece[:-1]]))
    for s in starts:
        e = s
        while e < n and has[e] and piece[e] == piece[s]:
            e += 1
        m = int(T[s:e].max()) + 1                             # states: outer thickness 0 .. m-1 samples
        big = 1e6
        E = np.full((e - s, m), big)
        for j, i in enumerate(range(s, e)):
            seg = c[i, C["lead"][i]:C["eb"][i]]
            if not ok[i]:                                     # v4: no band, no evidence (filled below)
                E[j, :len(seg) + 1] = 0.0
                continue
            if edge_um is None:
                E[j, :len(seg) + 1] = np.r_[0.0, np.cumsum(seg)]
            else:
                w = int(round(edge_um / CP.STEP))
                A = np.r_[0.0, np.cumsum(np.maximum(seg, 0))]
                B = np.r_[0.0, np.cumsum(np.maximum(-seg, 0))]
                jj = np.arange(len(seg) + 1)
                E[j, :len(seg) + 1] = A[jj] + B[np.minimum(jj + w, len(seg))] - B[jj]
        if lam > 0:                                           # Viterbi with a cost LAM |step| (distance transform)
            D = E.copy()
            back = np.zeros(E.shape, np.int32)
            st = np.arange(m)
            pen = lam * np.abs(st[:, None] - st[None, :])
            for j in range(1, len(E)):
                tot = D[j - 1][None, :] + pen
                a = tot.argmin(1)
                back[j] = a
                D[j] = E[j] + tot[st, a]
            path = np.zeros(len(E), int)
            path[-1] = D[-1].argmin()
            for j in range(len(E) - 1, 0, -1):
                path[j - 1] = back[j, path[j]]
        else:
            path = E.argmin(1)
        b[s:e] = C["lead"][s:e] + np.minimum(path, T[s:e])
    if not fill_gaps:
        return b
    b = fill(b, ok, C, has, piece)
    return both(b, C, has) if outer_min else b         # outer_min=False: v4


def on_grid(Z, C, has, b, S=None):
    """v5 (2026-12-22): v4, then the mirror of its ML rule (the user: "yes, build the mirror rule"). After every EGL cell
    takes the side of its nearest column sample (specks joined to the other sublayer):
      - an EGL cell touching the pia (surface_labels: the outside along the unrolled surface, meninges in fused fissures,
        the fissure cuts; 8 neighbours) and not the deeper tissue is outer EGL
      - an EGL cell touching the deeper tissue (ML, IGL, WM, and the pockets at the EGL / ML border) and not the pia is
        inner EGL
      - an EGL cell touching both (EGL one cell, 4 um, thick) keeps its column's side
      - no rule at the cut surface, and none in the damage (torn EGL), where the cells keep their column's side
    S = surface_labels.labels(...) (computed if not given). -> grid7, share of EGL cells further than FAR cells from any column."""
    g = Z["grid_labels"].copy()
    S = S if S is not None else SL.labels(None, Z, g)
    g4, far = on_grid_v4(Z, C, has, b, rule=False)
    I = g4 == IEGL
    egl = g == 2
    td = ndi.binary_dilation(np.isin(g, (3, 4, 5)) | S["pocket"], np.ones((3, 3)))
    tp = ndi.binary_dilation(S["pia"], np.ones((3, 3)))
    free = egl & ~S["damage"]
    I[free & td & ~tp] = True
    I[free & tp & ~td] = False
    g[egl & I] = IEGL
    return g, far


def pia_contact(g7, S):
    """share of the EGL cells touching the pia (8 neighbours) that are inner EGL, outside the damage."""
    t = ndi.binary_dilation(S["pia"], np.ones((3, 3))) & ~S["damage"]
    o, i_ = ((g7 == OEGL) & t).sum(), ((g7 == IEGL) & t).sum()
    return float(i_ / max(o + i_, 1))


def on_grid_v4(Z, C, has, b, p27g=None, rule=True):
    """v4: split grid_labels' EGL. Every EGL cell takes the side of the nearest column sample (v3 used the cell's own p27
    for cells further than FAR cells from any column, which fails where p27 is eroded); specks under SPECK_UM2 join the
    other sublayer; last, every EGL cell that touches the deeper tissue (ML, IGL, WM; 8 neighbours) is inner EGL, so the
    outer EGL does not touch the ML anywhere. (Tried and dropped: inner EGL by distance from the ML on the grid, which
    made the inner EGL larger than the columns do, 0.64 against 0.58 of the EGL, and agreed less with the hand-corrected
    s1_2, 0.80 against 0.85.) -> grid7, share of EGL cells further than FAR cells from any column."""
    g = Z["grid_labels"].copy()
    X = Z["X"]
    k = np.arange(X.shape[1])[None, :]
    m = has[:, None] & (k >= C["lead"][:, None]) & (k < C["eb"][:, None]) & Z["valid"]
    tree = cKDTree(X[m])
    inner = np.broadcast_to(k >= b[:, None], m.shape)[m]
    rc = np.argwhere(g == 2)
    d, i = tree.query(rc.astype(float))
    side = inner[i]
    I = np.zeros(g.shape, bool)
    I[rc[side, 0], rc[side, 1]] = True
    O = (g == 2) & ~I
    n = int(SPECK_UM2 / CP.GRID ** 2)
    for A, B in ((I, O), (O, I)):
        lab, k_ = ndi.label(A, np.ones((3, 3)))
        sz = np.bincount(lab.ravel(), minlength=k_ + 1)
        sm = (sz < n)[lab] & (lab > 0)
        tl, tk = ndi.label(sm, np.ones((3, 3)))
        near = np.zeros(tk + 1, bool)
        near[np.unique(tl[ndi.binary_dilation(B, np.ones((3, 3)))])] = True
        mv = near[tl] & (tl > 0)
        A[mv], B[mv] = False, True
    if rule:                                                  # rule=False: the columns' sides alone (v5 adds its rules)
        I |= (g == 2) & ndi.binary_dilation(np.isin(g, (3, 4, 5)), np.ones((3, 3)))
    g[I] = IEGL
    return g, float((d > FAR).mean())


def contact(g7):
    """share of the EGL cells touching the deeper tissue (8 neighbours) that are outer EGL."""
    t = ndi.binary_dilation(np.isin(g7, (3, 4, 5)), np.ones((3, 3)))
    o, i_ = ((g7 == OEGL) & t).sum(), ((g7 == IEGL) & t).sum()
    return float(o / max(o + i_, 1))


def on_grid_v3(Z, C, has, b, p27g):
    """v3 (2026-12-21): split grid_labels' EGL. p27g = p27 on the grid on the section's scale. -> grid7, share of EGL cells no column reaches."""
    g = Z["grid_labels"].copy()
    X = Z["X"]
    k = np.arange(X.shape[1])[None, :]
    m = has[:, None] & (k >= C["lead"][:, None]) & (k < C["eb"][:, None]) & Z["valid"]
    tree = cKDTree(X[m])
    inner = np.broadcast_to(k >= b[:, None], m.shape)[m]
    rc = np.argwhere(g == 2)
    d, i = tree.query(rc.astype(float))
    far = d > FAR
    side = np.where(far, p27g[rc[:, 0], rc[:, 1]] >= MID, inner[i])
    I = np.zeros(g.shape, bool)
    I[rc[side, 0], rc[side, 1]] = True
    O = (g == 2) & ~I
    n = int(SPECK_UM2 / CP.GRID ** 2)
    for A, B in ((I, O), (O, I)):                             # specks join the other sublayer, if they touch it
        lab, k_ = ndi.label(A, np.ones((3, 3)))
        sz = np.bincount(lab.ravel(), minlength=k_ + 1)
        sm = (sz < n)[lab] & (lab > 0)
        tl, tk = ndi.label(sm, np.ones((3, 3)))
        near = np.zeros(tk + 1, bool)
        near[np.unique(tl[ndi.binary_dilation(B, np.ones((3, 3)))])] = True
        mv = near[tl] & (tl > 0)
        A[mv], B[mv] = False, True
    g[I] = IEGL
    return g, float(far.mean())


def p27_grid(id_, shape, lo, hi):
    A, _ = CP.read(CP.meta(id_))
    a = ndi.gaussian_filter(A[0], 2.0 / CP.meta(id_)["px"])
    r = np.linspace(0, a.shape[0] - 1, shape[0]).round().astype(int)
    c = np.linspace(0, a.shape[1] - 1, shape[1]).round().astype(int)
    return (a[r][:, c] - lo) / max(hi - lo, 1e-6)


def curated(id_):
    """the curated native label map with inner (2) and outer (3) EGL, and whether a person corrected it (s1_2)."""
    f = glob.glob(str(CP.ROOT / f"outputs/final_labels/controls/{id_}_labels.tif")) + \
        glob.glob(str(CP.ROOT / f"outputs/igl_detect/corrected_round1/{id_}_labels.tif"))
    return tifffile.imread(f[0]) if f else None


def validate():
    rows = []
    for s in CP.SECTIONS:
        lab = curated(s["id"])
        if lab is None:
            continue
        Z = np.load(CP.OUT / f"{s['id']}.npz")
        C, has, cnt = geometry(Z)
        p = Z["S_p27"].astype(np.float32)
        lo, hi = levels(p, C, cnt)
        q = scaled(p, C, cnt)
        X, g = Z["X"], Z["grid_labels"]
        sy, sx = (lab.shape[0] - 1) / (g.shape[0] - 1), (lab.shape[1] - 1) / (g.shape[1] - 1)
        F = ndi.map_coordinates(lab, [np.nan_to_num(X[..., 0]).ravel() * sy, np.nan_to_num(X[..., 1]).ravel() * sx], order=0).reshape(p.shape)
        k = np.arange(p.shape[1])[None, :]
        e = cnt[:, None] & (k >= C["lead"][:, None]) & (k < C["eb"][:, None]) & Z["valid"]
        sc = e & np.isin(F, (2, 3))
        r = dict(section=s["id"], imaging=s["imaging"], genotype=s["genotype"], cur_iEGL_share=round(float((F[sc] == 2).mean()), 3))
        pn = ndi.gaussian_filter1d(np.nan_to_num(p), 2.0 / CP.STEP, axis=1)
        r["count_acc"] = round(float(((((pn - lo) / (hi - lo)) >= MID)[sc] == (F[sc] == 2)).mean()), 3)
        r["acc_section_scale"] = round(float(((k >= boundary(scaled(p, C, cnt, None, 0), C, has, Z["piece"], lam=2.0)[:, None])[sc] == (F[sc] == 2)).mean()), 3)
        r["acc_v2_step"] = round(float(((k >= boundary(q, C, has, Z["piece"], lam=8.0, edge_um=None)[:, None])[sc] == (F[sc] == 2)).mean()), 3)
        for lam in (2, 4, 8):
            b = boundary(q, C, has, Z["piece"], lam=lam)
            r[f"acc_lam{lam}"] = round(float(((k >= b[:, None])[sc] == (F[sc] == 2)).mean()), 3)
            if lam == LAM:
                r["iEGL_share"] = round(float((k >= b[:, None])[sc].mean()), 3)
                # curated boundary per column: the split with the fewest curated samples on the wrong side
                bc = boundary(np.where(F == 2, 1.0, np.where(F == 3, 0.0, np.nan)), C, has, Z["piece"], lam=lam)
                dd = (b - bc)[cnt] * CP.STEP
                r["offset_um"], r["abs_offset_um"] = float(np.median(dd)), float(np.median(np.abs(dd)))
        b = boundary(q, C, has, Z["piece"])                    # v5 (the loop above leaves b at lam 8)
        b4 = boundary(q, C, has, Z["piece"], outer_min=False)
        b3 = boundary(q, C, has, Z["piece"], fill_gaps=False)
        r["acc_v3"], r["acc_v4"], r["acc_v5"] = (round(float(((k >= x[:, None])[sc] == (F[sc] == 2)).mean()), 3) for x in (b3, b4, b))
        ok = band(q, C)
        r["no_band"] = round(float((~ok)[cnt].mean()), 4)
        nb = sc & ~ok[:, None]                                 # agreement in the columns without a band alone
        r["acc_noband_v3"] = round(float(((k >= b3[:, None])[nb] == (F[nb] == 2)).mean()), 3) if nb.any() else np.nan
        r["acc_noband_v4"] = round(float(((k >= b4[:, None])[nb] == (F[nb] == 2)).mean()), 3) if nb.any() else np.nan
        r["acc_noband_v5"] = round(float(((k >= b[:, None])[nb] == (F[nb] == 2)).mean()), 3) if nb.any() else np.nan
        # the label map (4 um grid): curated label at each grid cell
        G = ndi.map_coordinates(lab, np.mgrid[0:g.shape[0], 0:g.shape[1]].reshape(2, -1) * np.array([[sy], [sx]]), order=0).reshape(g.shape)
        sg = (g == 2) & np.isin(G, (2, 3))
        S = SL.labels(s["id"], Z, g)
        g5, _ = on_grid(Z, C, has, b, S)
        g4, _ = on_grid_v4(Z, C, has, b4)
        g3, _ = on_grid_v3(Z, C, has, b3, p27_grid(s["id"], g.shape, lo, hi))
        r["grid_acc_v5"], r["grid_acc_v4"], r["grid_acc_v3"] = (round(float(((x == IEGL)[sg] == (G[sg] == 2)).mean()), 3) for x in (g5, g4, g3))
        t = ndi.binary_dilation(np.isin(g, (3, 4, 5)), np.ones((3, 3))) & sg
        r["curated_contact"] = round(float((G[t] == 3).mean()), 3)
        r["contact_v3"], r["contact_v4"], r["contact_v5"] = round(contact(g3), 3), round(contact(g4), 3), round(contact(g5), 3)
        tp = ndi.binary_dilation(S["pia"], np.ones((3, 3))) & ~S["damage"] & sg
        r["curated_pia_inner"] = round(float((G[tp] == 2).mean()), 3)    # curated EGL cells at the pia that are inner
        r["pia_inner_v3"], r["pia_inner_v4"], r["pia_inner_v5"] = (round(pia_contact(x, S), 3) for x in (g3, g4, g5))
        un = sg & ~S["damage"]
        r["grid_acc_v5_undamaged"] = round(float(((g5 == IEGL)[un] == (G[un] == 2)).mean()), 3)
        # what the curated labels imply: p27 at the curated boundary, on the section's scale
        i = np.flatnonzero(cnt & (bc > C["lead"]) & (bc < C["eb"]))
        r["p27_at_curated"] = round(float(np.nanmedian(q[i, bc[i]])), 2)
        rows.append(r)
        print(r["section"], "done", flush=True)
    d = pd.DataFrame(rows)
    OUT.mkdir(parents=True, exist_ok=True)
    d.to_csv(OUT / "validate.csv", index=False)
    pd.set_option("display.width", 250)
    print(d.to_string(index=False))
    print(d.drop(columns=["section", "genotype"]).groupby("imaging").median().round(3).to_string())


def one(id_):
    s = CP.meta(id_)
    Z = np.load(CP.OUT / f"{id_}.npz")
    C, has, cnt0 = geometry(Z)
    p = Z["S_p27"].astype(np.float32)
    lo, hi = levels(p, C, cnt0)
    q = scaled(p, C, cnt0)
    b = boundary(q, C, has, Z["piece"])
    S = SL.labels(id_, Z, Z["grid_labels"])
    cnt = cnt0 & ~S["damaged"]                                        # v5: damaged columns (torn EGL) are not measured
    g7, far = on_grid(Z, C, has, b, S)
    ok = band(q, C)
    T = (C["eb"] - C["lead"]) * CP.STEP
    r = dict(section=id_, animal=s["animal"], genotype=s["genotype"], imaging=s["imaging"], p27_ML=round(lo, 1), p27_IGL=round(hi, 1))
    tm = lambda v, c=cnt: round(float(trim_mean(v[c], 0.1)), 2)
    def add(tag, b_, c=cnt):
        o = (b_ - C["lead"]) * CP.STEP
        r[f"oEGL_thick_tm_um{tag}"], r[f"iEGL_thick_tm_um{tag}"] = tm(o, c), tm(T - o, c)
    add("", b)
    r["damaged_cols"] = round(float(S["damaged"][cnt0].mean()), 4)    # v5: share of the measured columns left out as damaged
    add("_withdamage", b, cnt0)
    add("_v4", boundary(q, C, has, Z["piece"], outer_min=False), cnt0)
    r["no_band_cols"] = round(float((~ok)[cnt].mean()), 4)            # v4: columns without a p27+ band (filled from neighbours)
    r["oEGL_ML_contact"] = round(contact(g7), 4)
    r["iEGL_pia_contact"] = round(pia_contact(g7, S), 4)               # v5: inner EGL at the pia (only where the EGL is one cell thick)
    r["iEGL_pia_contact_v4"] = round(pia_contact(on_grid_v4(Z, C, has, boundary(q, C, has, Z["piece"], outer_min=False))[0], S), 4)
    b3 = boundary(q, C, has, Z["piece"], fill_gaps=False)              # v3, for the record
    add("_v3", b3)
    r["no_iEGL_cols_v3"] = round(float((b3 >= C["eb"])[cnt].mean()), 4)
    r["oEGL_ML_contact_v3"] = round(contact(on_grid_v3(Z, C, has, b3, p27_grid(id_, Z["grid_labels"].shape, lo, hi))[0]), 4)
    o_ = (b - C["lead"]) * CP.STEP
    r["oEGL_thick_tm_um_bandonly"], r["iEGL_thick_tm_um_bandonly"] = (round(float(trim_mean(v[cnt & ok], 0.1)), 2) for v in (o_, T - o_))
    r["iEGL_frac"] = round(float(np.median(((C["eb"] - b) * CP.STEP / np.maximum(T, CP.STEP))[cnt])), 3)
    r["no_iEGL_cols"] = round(float((b >= C["eb"])[cnt].mean()), 4)
    r["no_oEGL_cols"] = round(float((b <= C["lead"])[cnt].mean()), 4)
    for m_ in (0.4, 0.6):
        add(f"_mid{int(m_ * 100)}", boundary(q, C, has, Z["piece"], mid=m_))
    add("_lam2", boundary(q, C, has, Z["piece"], lam=2.0))
    add("_step", boundary(q, C, has, Z["piece"], lam=8.0, edge_um=None))
    add("_section", boundary(scaled(p, C, cnt, None), C, has, Z["piece"]))
    l0, l1 = egl_scale(p, C, has)
    add("_eglscale", boundary((p - l0) / np.maximum(l1 - l0, 1e-6), C, has, Z["piece"]))
    stain_levels(r, Z, C, cnt, b)
    prof = layer_profiles(Z, C, cnt, b)
    mm = (Z["ok"].astype(bool) & ~S["damaged"]).sum() * CP.STEP / 1000      # v5: the damage left out of the areas too
    nd = ~S["damage"]
    tot = sum(((g7 == c) & nd).sum() for c in (2, 3, 4, 5, 6))
    for c, ly in ((OEGL, "oEGL"), (IEGL, "iEGL")):
        a = ((g7 == c) & nd).sum() * CP.GRID ** 2
        r[f"{ly}_area_mm2"], r[f"{ly}_area_per_mm"], r[f"{ly}_area_frac"] = round(a / 1e6, 4), round(a / mm / 1000, 2), round(float(((g7 == c) & nd).sum() / tot), 4)
    r["far_frac"] = round(far, 4)
    OUT.mkdir(parents=True, exist_ok=True)
    r["damage_spots"] = len(S["spots"])
    np.savez_compressed(OUT / f"{id_}.npz", b=b, grid7=g7, counted=cnt, oEGL_um=(b - C["lead"]) * CP.STEP, iEGL_um=(C["eb"] - b) * CP.STEP,
                        edge=S["edge"], pocket=S["pocket"], damage=S["damage"], damaged=S["damaged"], cut_col=S["cut_col"],
                        **{f"layer_{k}": v for k, v in prof.items()})
    print(id_, r["oEGL_thick_tm_um"], r["iEGL_thick_tm_um"], "far", r["far_frac"], flush=True)
    return r


STAINS = ("p27", "NeuN", "DAPI")


def _colmean(A, lo, hi, cnt, valid):
    k = np.arange(A.shape[1])[None, :]
    m = (k >= lo[:, None]) & (k < hi[:, None]) & valid & cnt[:, None]
    v = np.where(m, np.nan_to_num(A), 0).sum(1) / np.maximum(m.sum(1), 1)
    return float(np.nanmedian(np.where(m.any(1), v, np.nan))) if m.any() else np.nan


def stain_levels(r, Z, C, cnt, b):
    """as cerebellum_pipeline.measure: per measured column the mean stain of the layer, median over the section; the
    outer / inner EGL from this split, and the earlier depth halves (oEGLhalf / iEGLhalf) for comparison."""
    lead, eb, it, ib = C["lead"], C["eb"], C["it"], C["ib"]
    mid = (lead + eb) // 2
    for st in STAINS:
        A = Z[f"S_{st}"].astype(np.float32)
        lv = dict(oEGL=_colmean(A, lead, b, cnt, Z["valid"]), iEGL=_colmean(A, b, eb, cnt, Z["valid"]),
                  oEGLhalf=_colmean(A, lead, mid, cnt, Z["valid"]), iEGLhalf=_colmean(A, mid, eb, cnt, Z["valid"]),
                  ML=_colmean(A, eb, it, cnt, Z["valid"]), IGL=_colmean(A, it, ib, cnt, Z["valid"]))
        for ly in ("oEGL", "iEGL", "oEGLhalf", "iEGLhalf"):
            r[f"{st}_{ly}"] = round(lv[ly], 1)
            r[f"{st}_{ly}_rel_ML"] = round(lv[ly] / max(lv["ML"], 1e-6), 3)
            r[f"{st}_{ly}_ml_igl"] = round((lv[ly] - lv["ML"]) / max(lv["IGL"] - lv["ML"], 1e-6), 3)


def layer_profiles(Z, C, cnt, b, nb=None):
    """layer-coordinate profiles (as cerebellum_pipeline._extras) with the EGL as outer + inner EGL from this split."""
    import quant_layers as QL
    nb = nb or QL.NBIN
    h = nb // 2
    win = CP.IGL_WIN_UM / CP.STEP
    rows_c = np.flatnonzero(cnt)
    out = {}
    for st in STAINS:
        A = Z[f"S_{st}"].astype(np.float32)
        Q = np.full((len(rows_c), 3 * nb), np.nan, np.float32)
        for j, i in enumerate(rows_c):
            segs = ((C["lead"][i], b[i], 0, h), (b[i], C["eb"][i], h, nb), (C["eb"][i], C["it"][i], nb, 2 * nb))
            for lo, hi, q0, q1 in segs:
                if hi - lo < 2:
                    continue
                u = (np.arange(q1 - q0) + 0.5) / (q1 - q0) * (hi - lo) + lo
                Q[j, q0:q1] = np.interp(u, np.arange(lo, hi) + 0.5, A[i, lo:hi])
            lo, hi = C["it"][i], C["ib"][i]
            u = (np.arange(nb) + 0.5) / nb * win + lo
            inside = u < hi
            if hi - lo >= 2 and inside.any():
                Q[j, 2 * nb:][inside] = np.interp(u[inside], np.arange(lo, hi) + 0.5, A[i, lo:hi])
        out[st] = np.nanmedian(Q, 0).astype(np.float32)
    return out


def run():
    from multiprocessing import Pool
    with Pool(8) as P:
        d = pd.DataFrame(P.map(one, [s["id"] for s in CP.SECTIONS], chunksize=1)).sort_values("section")
    d.to_csv(OUT / "sections.csv", index=False)
    merge()
    return d


MERGED = ["oEGL_thick_tm_um", "iEGL_thick_tm_um", "iEGL_frac", "oEGL_area_mm2", "iEGL_area_mm2", "oEGL_area_per_mm", "iEGL_area_per_mm",
          "oEGL_area_frac", "iEGL_area_frac", "oEGL_thick_tm_um_mid40", "iEGL_thick_tm_um_mid40", "oEGL_thick_tm_um_mid60",
          "iEGL_thick_tm_um_mid60"] + [f"{st}_{ly}{x}" for st in STAINS for ly in ("oEGL", "iEGL", "oEGLhalf", "iEGLhalf")
                                       for x in ("", "_rel_ML", "_ml_igl")]


def merge():
    """the split's section values -> outputs/pipeline/sections.csv and quant/sections.csv (columns MERGED)."""
    d = pd.read_csv(OUT / "sections.csv").set_index("section")[MERGED]
    for f in (CP.OUT / "sections.csv", CP.QOUT / "sections.csv"):
        if f.exists():
            t = pd.read_csv(f)
            t = t.drop(columns=[c for c in MERGED if c in t.columns])
            t = t.merge(d, left_on="section", right_index=True, how="left")
            t.to_csv(f, index=False)
    pf = CP.QOUT / "profiles.npz"                          # layer profiles with the outer / inner EGL from this split
    if pf.exists():
        P = dict(np.load(pf))
        for id_ in d.index:
            Z = np.load(OUT / f"{id_}.npz")
            for st in STAINS:
                if f"layer_{st}" in Z.files and f"{id_}__layer_{st}" in P:
                    P[f"{id_}__layer_{st}"] = Z[f"layer_{st}"]
        P["egl_split"] = np.array(1)
        np.savez_compressed(pf, **P)


def stats():
    import figstyle as FS
    d = pd.read_csv(OUT / "sections.csv")
    rows = []
    for c in [c for c in d.columns if c.startswith(("oEGL_", "iEGL_"))]:
        am = d.groupby(["animal", "genotype", "imaging"], as_index=False)[c].mean()
        r = FS.tests(am, c)
        rows.append(dict(measure=c, WT=round(am[am.genotype == "WT"][c].mean(), 3), cKO=round(am[am.genotype == "cKO"][c].mean(), 3),
                         **{k: (round(v, 4) if isinstance(v, float) else v) for k, v in r.items()}))
    o = pd.DataFrame(rows)
    o.to_csv(OUT / "stats.csv", index=False)
    pd.set_option("display.width", 250)
    print(o.to_string(index=False))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    if cmd == "run":
        run()
        stats()
    else:
        dict(validate=validate, stats=stats)[cmd]()
