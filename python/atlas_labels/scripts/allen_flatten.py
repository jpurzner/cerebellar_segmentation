"""
Flattened Allen P7 Nissl sections (2026-11-26; the user: "linearize the cerebellum like we did before, this should
help refine the rest of the segmentation"). The IF flattening (flatten.py) and its correction step (flat_fix.py)
run on the Allen layer labels (allen_layers.py, version 4) and the Nissl, so the layers become horizontal bands
along one line and the labels can be checked against their neighbours along it.

1. Reference line: the outline of the cortex (EGL, ML, IGL, white matter) in the labels. It runs over the pia of
   the open folia, down one side of every fissure cut and back up the other, and along the cut edges (as the
   white-matter cut surface in the IF line); since version 7 the deep region is inside it, as the DCN in the IF line. The fissure cuts are rebuilt with the
   IF method: the labels' thin cut cells (the old outline's 3-px fissure cuts and allen_layers' Nissl cuts, raw
   skeletons that wiggle, branch, run in pairs and close small loops: on the first try 35-44 % of the EGL-topped
   columns stopped inside the EGL slivers between them) are cleaned as flatten.single_line cleans a cut: small loops
   filled, strands closer than 16 um merged into one line down their middle, spurs trimmed; cuts shallower than 60 um
   dropped; stranded pieces joined to the surface (flatten.join_stranded). The cells left over from the old cuts
   take the label around them. (Rebuilding the cuts from scratch with flatten.midline kept only half the cut length.)
   Positions smoothed 8 um (flatten.reference).
2. Columns: streamlines of the smoothed signed distance to that outline (flatten.streamlines), 2 um steps to 300 um.
3. Strips (position along the line x depth, 2 um x 2 um): the Nissl density and the labels.
4. Refinement with flat_fix's model: expected EGL bottom, IGL top and IGL bottom per column from the neighbours
   (flatten.fit_line); a per-section QDA learns EGL / ML / IGL / white matter from the Nissl on the trusted columns
   (density minus its running median along the line, at two smoothings, and the local texture); a Viterbi per
   column in the order EGL -> ML -> IGL -> WM with Gaussian priors on the boundaries, two passes. Disagreements of
   at least 16 um of depth over at least 100 um of line are error regions; their samples go back on the grid by vote.
   Only columns with EGL at the top are modelled (not the cut surface or the deep-region edge).

Version 6 (2026-11-26, the user: "the EGL needs to be continuous, start on the left bottom and move counter clockwise,
you have the anomaly patterns from before, correct these"): the IF line steps after the cuts (peak cuts at sharp EGL
peaks, tip cuts in fused EGL, the walk with arc corner cuts, the thin cap above the EGL), the walk turned
counter-clockwise from the lower left end of the cut surface (walk_line); every column off the cut surface / deep-region
edge has EGL at its top (egl_fill, ML added under it where IGL followed; the refinement may not start below the EGL;
write-back on the grid where the vote lost it); the anomaly patterns reported before / after (anomalies, perimeter).

Version 7 (2026-11-26, the user's grades of 174 and 178: "deep cerebellar nuclei tracing out first which is wrong"): the
deep region (allen_layers' DEEP, IF code 6) is tissue for the line, so the walk passes outside it along the cut surface
instead of round its edge (in v6 2-4 mm of line per section, right after the start); the cap and fused-EGL steps may not
turn its dark Nissl into EGL; the anomaly patterns are scored off the cut surface only (rescore() for older versions).
The walk runs clockwise from the lower left (the user, correcting "counter clockwise": "we should have been moving
clockwise"), so the anterior surface comes first and the cut along the base last.

    python scripts/allen_flatten.py 230 262      # some sections
    python scripts/allen_flatten.py              # all -> outputs/allen_flatten/secNNN.npz, secNNN_labels.tif, summary.csv
"""
import json
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import allen_layers as A  # noqa: E402
import flatten as F  # noqa: E402
import flat_fix as FF  # noqa: E402
import egl_repair as ER  # noqa: E402
import shape_check as SC  # noqa: E402
import walk as WK  # noqa: E402

for _m in (F, FF, ER, SC, WK):    # the Allen crops are 3.96 um/px; these modules read G at call time
    _m.G = A.PX
STEP = F.STEP
OUT = A.ROOT / "outputs/allen_flatten"
TO_IF = {A.CODE["EGL"]: 2, A.CODE["ML"]: 3, A.CODE["IGL"]: 4, A.CODE["WM"]: 5, A.CODE["DEEP"]: 6}
TO_ALLEN = {v: k for k, v in TO_IF.items()}
FPRM = dict(F.PRM)
XPRM = dict(FF.PRM, sig_eb_um=15.0,   # wild-type P7: the EGL bottom is regular (the IF 30 um was loose for the cKO)
            w_label=0.5)          # the labels came from a similar column model on the same Nissl: at the IF weight 2 (and
                                  # 1) the model agreed with them almost everywhere; at 0.5 the neighbours' course and the
                                  # Nissl move 3-45k um2 per section (262: the broad ML patch under a fissure base -> IGL);
                                  # at 0 it rewrites 26-70k and puts IGL against the EGL


def grids(sec, src=None, slit_px=2):
    """IF-coded label grid (0 bg, 1 unassigned, 2 EGL, 3 ML, 4 IGL, 5 WM, 6 deep region), the cortex and deep region with
    its thin cut slits filled (slit cells: EGL where most cortex cells around them are EGL, else unassigned), the
    slit cells, the Nissl density, and the original labels."""
    lab = tifffile.imread((src or A.OUT) / f"sec{sec}_labels.tif")
    g = np.zeros(lab.shape, np.uint8)
    for a, b in TO_IF.items():
        if b != 6:
            g[lab == a] = b
    cortex = np.isin(g, (2, 3, 4, 5))
    deep = lab == A.CODE["DEEP"]
    slit = (A._close_r(cortex, slit_px) | ndi.binary_fill_holes(cortex | deep)) & ~cortex & ~deep
    lb, n = ndi.label(slit)
    if n:                                                  # thin only: a wide hole (glass, a ventricle) stays out
        e = ndi.distance_transform_edt(slit)
        wide = np.asarray(ndi.maximum(e, lb, index=np.arange(1, n + 1))) > slit_px + 1
        slit &= ~np.r_[False, wide][lb]
    egl_share = ndi.uniform_filter((g == 2).astype(np.float32), 5) / np.maximum(ndi.uniform_filter(cortex.astype(np.float32), 5), 1e-3)
    g = g.copy()
    g[slit] = np.where(egl_share[slit] >= 0.5, 2, 1)
    # holes left inside (vessels, glass, a ventricle) are filled for cutting, as flatten.cut_tissue: a cut that ended
    # in one was a closed slit, a loop of its own (first try with pruning: 24-28 per section)
    # v7: the deep region is tissue (IF code 6, as the DCN in the IF line), so the line passes outside it along the cut
    # surface; v6 left it out and the walk traced round the deep nuclei first, 2-4 mm of line (the user's grades of
    # 174 and 178: "deep cerebellar nuclei tracing out first which is wrong")
    tis = ndi.binary_fill_holes(cortex | slit | deep)
    g[deep] = 6
    g[tis & (g == 0)] = 1
    D = A.allen_input(sec)["D"]
    return lab, g, tis, slit, D


def egl_dark(D, lab):
    """Nissl EGL-dark cells: the smoothed density above the midpoint of the surface EGL and the IGL (as egl_carve)."""
    Ds = ndi.gaussian_filter(D, 2.0)
    dep = ndi.distance_transform_edt(lab > 0) * A.PX
    egl_med = np.median(Ds[(lab == A.CODE["EGL"]) & (dep < 25)])
    return (lab > 0) & (Ds > 0.5 * (egl_med + np.median(Ds[lab == A.CODE["IGL"]])))


def clean_cuts(slit, tis, g, prm=FPRM, loop_um2=6000.0, egl_s=None):
    """one thin line per fissure from the raw cut cells (see the module notes)."""
    from skimage import morphology
    bg = ~tis
    m = slit | (ndi.binary_fill_holes(slit | bg) & ~(slit | bg) & morphology.remove_small_objects(
        ndi.binary_fill_holes(slit) & ~slit, max_size=0) if False else slit)
    hole = ndi.binary_fill_holes(slit | bg) & ~(slit | bg)                 # tissue enclosed by a cut loop
    lb, n = ndi.label(hole)
    if n:
        sz = np.bincount(lb.ravel()) * A.PX ** 2
        m = m | (np.r_[False, sz[1:] <= loop_um2][lb])
    mid = F.single_line(m, bg, prm) & tis
    mid = F.single_line(mid, bg, F.final_prm(prm)) & tis
    comp, nc = ndi.label(mid, structure=np.ones((3, 3), bool))
    if nc:
        deep = np.asarray(ndi.maximum(F.cut_depth(tis, prm), comp, index=np.arange(1, nc + 1)))
        mid = np.r_[False, deep >= prm["min_cut_um"]][comp]
    mid = F.join_stranded(mid, tis, g) if mid.any() else mid
    if prm.get("prune", True) and mid.any():
        # the IF prune (flatten.prune_cuts): cut stretches with no folium on one side go (columns ending in EGL
        # within 60 um with no ML / IGL / WM, or no EGL at the top); a double cut round a sliver becomes one cut
        mid, _ = F.prune_cuts(g, tis, mid, prm, egl_s=egl_s)
        mid = F.join_stranded(mid, tis, g) if mid.any() else mid
    return mid


def strip_features(D, X, valid, L, prm=XPRM):
    """(N, Dn, 3): Nissl density minus the running median along the line (ref_win_um) of the column medians, at
    two smoothings, and the local texture (SD of the density over ~6 um: the IGL is speckled, the EGL smooth)."""
    N, Dn = valid.shape
    flat = X.reshape(-1, 2).T
    S = ndi.map_coordinates(D, flat, order=1, mode="nearest").reshape(N, Dn)
    m1 = ndi.gaussian_filter(D, 1.5)
    sd = np.sqrt(np.maximum(ndi.gaussian_filter(D * D, 1.5) - m1 * m1, 0))
    T = ndi.map_coordinates(sd, flat, order=1, mode="nearest").reshape(N, Dn)
    tis = valid & (L > 0)
    w = int(prm["ref_win_um"] / STEP) | 1
    med = np.array([np.median(S[i][tis[i]]) if tis[i].any() else np.nan for i in range(N)])
    ref = pd.Series(med).rolling(w, center=True, min_periods=20).median().bfill().ffill().to_numpy()
    Aa = np.where(valid, S - ref[:, None], 0.0).astype(np.float32)
    out = [ndi.gaussian_filter(Aa, s) for s in (prm["sm_lo"], prm["sm_hi"])]
    out.append(ndi.gaussian_filter(np.where(valid, T, 0.0).astype(np.float32), prm["sm_lo"]))
    return np.stack(out, -1), S


def walk_line(sec, g, tis, mid, egl_s, lab):
    """the IF line steps after the cuts (flatten.flatten, repaired mode): cuts walked on to the furrow base at the strip's
    sharp EGL peaks (flatten.peak_cuts), cuts ending inside a fused EGL continued (walk.tip_cuts, the fused EGL beside
    them EGL: walk.band), stranded pieces joined, the walk (walk.reference: one loop, arc corner cuts at sharp turns, the
    tissue redrawn to it). The walk runs clockwise as the section is shown (walk.outline's own direction, as in the IF
    line; v6-v7 turned it round after the user's "move counter clockwise", which they corrected on 2026-11-26: "we should
    have been moving clockwise"), starting at its point nearest the lower left corner of the tissue: up the anterior
    surface first, the cut along the base last."""
    tc = F.cut_tissue(tis, FPRM)
    pk_add, pk_rep = F.peak_cuts(g, tc, tis, mid, egl_s, FPRM)
    mid = mid | pk_add
    g = g.copy()
    tip_add, tip_rep = WK.tip_cuts(g, tc, tis, mid, egl_s, fprm=FPRM)
    mid = mid | tip_add
    if tip_add.any():
        tb = WK.band(g, tis, tip_add, tip_rep, egl_s) & ~mid & (g != 6)    # the deep nuclei are Nissl-dark: never EGL
        g[tb] = 2
    mid = F.join_stranded(mid, tc, g)
    refs, cut, cut_old, wrep = WK.reference(f"sec{sec}", g, tis, mid, egl_s, fprm=FPRM)
    g, wfill, wtrim = WK.labels_after(f"sec{sec}", g, cut_old, cut, egl_s)
    out = []
    rows, cols_ = np.nonzero(cut)
    for j, r in enumerate(refs):
        P, n = r["Q"].copy(), r["n"].copy()                      # walk.outline is clockwise as shown
        y, x = P[:, 0], P[:, 1]
        assert 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y) > 0 or len(P) < 3   # clockwise as shown (rows down)
        if j == 0:
            # the start: the point of the walk nearest the lower left corner of the tissue's box (the user's words)
            score = (y - rows.min()) / max(np.ptp(rows), 1) - (x - cols_.min()) / max(np.ptp(cols_), 1)
            k = int(np.argmax(score))
            st = dict(kind="lower left", at=[round(float(v), 1) for v in P[k]])
            P, n = np.roll(P, -k, axis=0), np.roll(n, -k, axis=0)
        out.append(dict(Q=P, n=n, closed=True))
    H, W = g.shape
    st["at_frac"] = [round(float((out[0]["Q"][0, 0] - rows.min()) / max(np.ptp(rows), 1)), 2),
                     round(float((out[0]["Q"][0, 1] - cols_.min()) / max(np.ptp(cols_), 1)), 2)]   # (down, right) in the tissue box
    rep = dict(start=st, peak_cuts=int(sum(r_["kept"] for r_ in pk_rep)), tip_cuts=int(sum(r_["kept"] for r_ in tip_rep)),
               turns_before=wrep["turns_before"], turns_after=wrep["turns_after"], walk_filled_um2=wrep["filled_um2"],
               walk_trimmed_um2=wrep["trimmed_um2"])
    return out, cut, mid, g, rep


def cut_surface(Q, n, piece, g, cut, egl_s, lab, prm=WK.PRM):
    """line points on the cut surface or the deep-region edge (no EGL within 40 um inside, and white matter within 60 um,
    no ML within 30 um, or the deep region beside it; gaps up to 100 um closed; runs of 200 um or more): the only
    stretches where the line may have no EGL. (White matter alone missed the base of 190 and 222: allen_layers starts a
    cut edge with IGL.)"""
    noegl = ~WK.ray_hits(Q, n, g, cut, (2,), prm["cs_egl_um"], egl_s)
    wm = WK.ray_hits(Q, n, g, cut, (5,), prm["cs_wm_um"])
    noml = ~WK.ray_hits(Q, n, g, cut, (3,), 30.0)            # a pial surface has ML under its EGL; a cut exposes IGL / WM
    deep = ndi.binary_dilation(lab == A.CODE["DEEP"], iterations=3)
    qi = np.clip(np.round(Q).astype(int), 0, np.array(g.shape) - 1)
    cs = noegl & (wm | noml | deep[qi[:, 0], qi[:, 1]])
    out = np.zeros(len(Q), bool)
    gap, mn = int(prm["cs_gap_um"] / STEP), int(prm["cs_min_um"] / STEP)
    for p_ in np.unique(piece):
        idx = np.flatnonzero(piece == p_)
        m = cs[idx].copy()
        for a, L in WK.runs_circ(~m):
            if L <= gap:
                m[(a + np.arange(L)) % len(m)] = True
        keep = np.zeros_like(m)
        for a, L in WK.runs_circ(m):
            if L >= mn:
                keep[(a + np.arange(L)) % len(m)] = True
        out[idx] = keep
    return out


def start_past_cut(refs, cs0, cut, st, ahead_um=500.0):
    """v7: the strip begins with cortex. While the start lies on a cut-surface run, or one begins within ahead_um after
    it, the start moves on (in the walk's direction) to the end of that run, so the cut is crossed last. (In the lateral
    sections the deep region reaches the lower left corner: with the walk counter-clockwise, v7, the first 0.5-1 mm of
    the strip was the cut under the deep nuclei, 174 and 178; the cut came in two runs with 270-440 um of cortex
    between them, 136 and 280, or began 308 um after the start, 154. Clockwise, the base lies behind the start and
    this only moves a start that landed partway along the cut.)"""
    n0 = len(refs[0]["Q"])
    m = cs0[:n0]
    if not m.any() or m.all():
        return refs, st
    ka = int(ahead_um / STEP)
    k = 0
    for _ in range(6):
        hit = [(0 if a + L > n0 else a, a, L) for a, L in WK.runs_circ(np.roll(m, -k)) if a == 0 or a + L > n0 or a <= ka]
        if not hit:
            break
        _, a, L = min(hit)
        k = (k + (a + L) % n0) % n0
    if k == 0:
        return refs, st
    r0 = dict(refs[0], Q=np.roll(refs[0]["Q"], -k, axis=0), n=np.roll(refs[0]["n"], -k, axis=0))
    rows, cols_ = np.nonzero(cut)
    P = r0["Q"][0]
    st = dict(st, kind="lower left, past the cut surface", moved_um=int(k * STEP), at=[round(float(v), 1) for v in P],
              at_frac=[round(float((P[0] - rows.min()) / max(np.ptp(rows), 1)), 2), round(float((P[1] - cols_.min()) / max(np.ptp(cols_), 1)), 2)])
    return [r0] + refs[1:], st


def short_runs(L, valid, cs, short_um=70.0, min_run_um=150.0, gap=11):
    """stretches of line (min_run_um or more, gaps up to gap samples closed) whose columns end within short_um with no
    IGL or white matter, off the cut surface: the line runs round a strip of EGL, not over a folium."""
    n = valid.sum(1) * STEP
    deep = (np.isin(L, (4, 5)) & valid).any(1)
    m = ndi.binary_closing((n < short_um) & ~cs & ~deep, np.ones(gap)) & ~cs
    lb, k = ndi.label(m)
    out = []
    for j in range(1, k + 1):
        idx = np.flatnonzero(lb == j)
        if len(idx) * STEP >= min_run_um:
            out.append((int(idx[0]), int(idx[-1])))
    return out


def egl_loops(Q, X, valid, L, cs, mid, tis, g, cut_frac=0.75, open_frac=0.3, runs=None):
    """the line looping in the EGL (the user's flags on 178, 182, 186, 2026-11-26: "many errors where it loops in the
    egl, it is clear on the strip"): a run of short columns (short_runs) is the line going round a strip of EGL. Its
    columns, from both sides, meet half-way across the strip. Most such strips (236 of 280 mm in all sections) lie
    between two cuts down one fused fissure, 40-120 um apart: the old outline's cut and the Nissl cut, or two strands
    the cleaning could not merge (it merges strands under 16 um apart). flatten.prune_cuts missed them because the strip
    has thin ML labels on the pale pia between the two EGLs, and its rule wants no ML, IGL or white matter. Where at least
    cut_frac of the run lies beside a cut, the two cuts become one down the middle of the strip (its skeleton, through
    the pia). Where open_frac to cut_frac does, the strip lies between a cut and the open surface (31 mm): the cut ran
    down thick EGL and separates no folia; it goes. Returns (new cuts, report)."""
    from skimage import morphology
    H, W = mid.shape
    qi = np.clip(np.round(Q).astype(int), 0, [H - 1, W - 1])
    dmid = ndi.distance_transform_edt(~mid)
    new, rep = mid.copy(), []
    for a, b in (short_runs(L, valid, cs) if runs is None else runs):
        idx = np.arange(a, b + 1)
        bc = float((dmid[qi[idx, 0], qi[idx, 1]] <= 2).mean())
        if bc < open_frac:
            continue
        S = np.zeros((H, W), bool)
        for i in idx:
            pts = np.vstack([Q[i:i + 1], X[i, :int(valid[i].sum())]])
            r_ = np.clip(np.round(pts).astype(int), 0, [H - 1, W - 1])
            S[r_[:, 0], r_[:, 1]] = True
        S = ndi.binary_closing(S, iterations=2) & tis
        B = mid & ndi.binary_dilation(S, iterations=2)
        if not B.any():
            continue
        if bc >= cut_frac:
            band = ndi.binary_fill_holes(ndi.binary_closing(S | B, iterations=2)) & tis
            sk = morphology.skeletonize(band)
            new = (new & ~B) | sk
            kind = "two cuts -> one"
        else:
            new &= ~B
            kind = "cut by the open surface dropped"
        rep.append(dict(at_um=int(a * STEP), len_um=int((b - a + 1) * STEP), beside_cut=round(bc, 2), kind=kind))
    if rep:
        bg = ~tis
        new = F.single_line(new, bg, F.final_prm(FPRM)) & tis
        comp, nc = ndi.label(new, structure=np.ones((3, 3), bool))
        if nc:
            dp = np.asarray(ndi.maximum(F.cut_depth(tis, FPRM), comp, index=np.arange(1, nc + 1)))
            new = np.r_[False, dp >= FPRM["min_cut_um"]][comp]
        new = F.join_stranded(new, tis, g) if new.any() else new
    return new, rep


def _roll_median(v, use, piece, win):
    out = np.full(len(v), np.nan)
    for p_ in np.unique(piece):
        idx = np.flatnonzero(piece == p_)
        out[idx] = pd.Series(np.where(use[idx], v[idx], np.nan)).rolling(win, center=True, min_periods=20).median().to_numpy()
    return out


def _keep_runs(m, min_n):
    lb, k = ndi.label(m)
    out = np.zeros_like(m)
    for j in range(1, k + 1):
        r = lb == j
        if r.sum() >= min_n:
            out |= r
    return out


def strip_errors(Q, n, X, valid, L, cs, piece, mid, win_um=400.0):
    """the error signs on a flattened strip (v9, the user 2026-11-26: "flag areas where the expected egl and ml thickness
    is grossly abnormal. then you can just recursively find and repair the errors"). Masks along the line:
      loop: short_runs, plus the short-column stretches (40 um or more) round a sharp outward U-turn of the column
            (allen_turning_plot.turn_events 'out': loops too short for short_runs' 150 um)
      egl:  EGL deeper than max(local median + 40 um, 1.8 x local median), the median over win_um of line (EGL running to
            the column's end counts in full): a fused fissure with no cut, or a cut stopping short of the furrow base;
            plus the 'dip' turn events (an inward dip on the open surface over deep EGL)
      ml:   ML thicker than max(local median + 60 um, 2 x local median), or none between the EGL and the IGL; 40 um or more
      noigl: columns that end without reaching IGL or white matter; 40 um or more
    Only columns off the cut surface and 24 um or longer. Returns (dict of masks, EGL depth per column, total um)."""
    import allen_turning_plot as TP
    N = len(Q)
    nv = valid.sum(1)
    use = ~cs & (nv * STEP >= 24)
    eb, top, _ = F.bounds(L, valid, FPRM)
    lead = egl_lead(L, valid)
    ed = np.where(np.isfinite(eb), np.minimum(eb, nv * STEP) - lead * STEP, 0.0)
    ml = np.where(np.isfinite(eb) & np.isfinite(top), top - eb, np.nan)
    w = int(win_um / STEP) | 1
    be, bm = _roll_median(ed, use & (ed > 0), piece, w), _roll_median(ml, use & np.isfinite(ml), piece, w)
    _, tw = TP.turning(n, piece)
    zz = dict(L=L, valid=valid, cs=cs, mid=mid, Q=Q)
    out_u, dip = TP.turn_events(zz, tw)
    egl = use & np.isfinite(be) & (ed >= np.maximum(be + 40.0, 1.8 * be))
    egl = _keep_runs(egl, 10) | dip
    mlb = use & np.isfinite(ml) & ((np.isfinite(bm) & (ml >= np.maximum(bm + 60.0, 2.0 * bm))) | (ml <= 4.0))
    mlb = _keep_runs(mlb, 20)
    short = use & (nv * STEP < 70) & ~(np.isin(L, (4, 5)) & valid).any(1)
    loop = np.zeros(N, bool)
    for a, b in short_runs(L, valid, cs):
        loop[a:b + 1] = True
    lb, k = ndi.label(short)
    for j in range(1, k + 1):
        r = lb == j
        if r.sum() * STEP >= 40 and (r & ndi.binary_dilation(out_u, iterations=25)).any():
            loop |= r
    # columns that end without reaching IGL or white matter (40 um or more of line): a cut in the wrong place slices a
    # folium and leaves these (first try of the repair loop without it: 230 went from 0 to 0.6 mm of them)
    noigl = _keep_runs(use & ~(np.isin(L, (4, 5)) & valid).any(1) & (nv < valid.shape[1]), 20)
    m = dict(loop=loop, egl=egl & ~loop, ml=mlb & ~loop & ~egl, noigl=noigl & ~loop & ~egl)
    total = int(sum(v.sum() for v in m.values()) * STEP)
    return m, ed, total


def fused_cuts(Q, X, valid, L, egl, ed, g, tis, min_um=80.0, egl_frac=0.7):
    """v9 repair for EGL too deep on the strip (strip_errors 'egl'): the column with the deepest EGL in each flagged
    stretch runs down the middle of the fused EGL (columns off the middle leave it sooner), so the cut follows that
    column from the line point to where its EGL ends. Kept when the EGL there is at least min_um deep and egl_frac of
    the path is EGL or unassigned. (The IF furrow walk, flatten.peak_cuts, already runs at every walk; it gives up on a
    wide fused fissure, where it cannot see two EGLs back to back: 178 at 2.2 mm, 300 um of EGL, walk 0 um.)"""
    H, W = g.shape
    add, rep = np.zeros((H, W), bool), []
    lb, k = ndi.label(egl)
    for j in range(1, k + 1):
        idx = np.flatnonzero(lb == j)
        i = int(idx[np.argmax(ed[idx])])
        if ed[i] < min_um:
            continue
        col = (L[i] == 2) & valid[i]
        lead = int(np.argmax(col)) if col.any() else 0
        kend = lead + (int(np.argmin(col[lead:])) if not col[lead:].all() else int(valid[i].sum()))
        pts = np.vstack([Q[i:i + 1], X[i, :max(kend, 1)]])
        seg = []
        for p0, p1 in zip(pts[:-1], pts[1:]):                 # dense along the column
            for t in np.linspace(0, 1, 4)[:-1]:
                seg.append(p0 + t * (p1 - p0))
        seg.append(pts[-1])
        c = np.clip(np.round(np.array(seg)).astype(int), 0, [H - 1, W - 1])
        if np.isin(g[c[:, 0], c[:, 1]], (1, 2)).mean() < egl_frac:
            rep.append(dict(at_um=int(i * STEP), egl_um=int(ed[i]), kept=False, why="path not EGL"))
            continue
        m = np.zeros((H, W), bool)
        m[c[:, 0], c[:, 1]] = True
        add |= ndi.binary_dilation(m, structure=np.ones((2, 2), bool)) & tis
        rep.append(dict(at_um=int(i * STEP), egl_um=int(ed[i]), cut_um=int(len(pts) * STEP), kept=True))
    return add, rep


def tidy_cuts(m, tis, g):
    bg = ~tis
    m = F.single_line(m, bg, F.final_prm(FPRM)) & tis
    comp, nc = ndi.label(m, structure=np.ones((3, 3), bool))
    if nc:
        dp = np.asarray(ndi.maximum(F.cut_depth(tis, FPRM), comp, index=np.arange(1, nc + 1)))
        m = np.r_[False, dp >= FPRM["min_cut_um"]][comp]
    return F.join_stranded(m, tis, g) if m.any() else m


def walk_measure(sec, g0, tis, mid, egl_s, lab):
    """the walk (walk_line, start_past_cut), the columns, the strip on the grid labels and its error signs."""
    refs, cut, mid, g, wrep = walk_line(sec, g0, tis, mid, egl_s, lab)
    Q = np.concatenate([r["Q"] for r in refs])
    n = np.concatenate([r["n"] for r in refs])
    piece = np.concatenate([np.full(len(r["Q"]), i) for i, r in enumerate(refs)])
    refs, wrep["start"] = start_past_cut(refs, cut_surface(Q, n, piece, g, cut, egl_s, lab), cut, wrep["start"])
    Q = np.concatenate([r["Q"] for r in refs])
    n = np.concatenate([r["n"] for r in refs])
    X, valid = F.streamlines(Q, n, cut, FPRM)
    N, Dn = valid.shape
    Lg = ndi.map_coordinates(g, X.reshape(-1, 2).T, order=0, mode="constant").reshape(N, Dn).astype(np.uint8)
    Lg[~valid] = 0
    cs_ = cut_surface(Q, n, piece, g, cut, egl_s, lab)
    err, ed, tot = strip_errors(Q, n, X, valid, Lg, cs_, piece, mid)
    return dict(refs=refs, cut=cut, mid=mid, g=g, wrep=wrep, Q=Q, n=n, piece=piece, X=X, valid=valid, Lg=Lg, cs=cs_,
                err=err, ed=ed, score=tot)


PIA_PRM = dict(ER.PRM, pia_win_um=48.0, pia_depth=0.03, pia_abs=False, pia_flank="peak", pia_bg_um=12.0)
# (246: the pale line lay ~40 um from the cut, outside the IF window of 32 um; at 48 um and depth 0.03 it is found at 53 %
# of the cut's points there, median move 10 um; wider windows risk the next fissure's pia)


def nissl_pia(mid, g, tis, D, egl_s):
    """v10 (the user's grades of v9, 246: "the egl is doubled up, missing the pial separation in 2 places"): the cut
    moves onto the pia between the two fused EGLs, as egl_repair.pia_snap does on the IF stains; in the Nissl the pia is
    the pale line between the two dark EGLs (the density minimum across the fissure). Returns (new cuts, moved um)."""
    S = dict(p27a=ndi.gaussian_filter(D.astype(np.float32), 1.0), neun_a=np.zeros(D.shape, np.float32), egl=egl_s)
    new, info = ER.pia_snap(mid, g, tis, S, PIA_PRM)
    return new, float(info["moved_um"][info["moved_um"] > 2 * A.PX].sum() * A.PX / max(A.PX, 1e-9)) if len(info["moved_um"]) else 0.0


def cut_holes(cut, mid, g, min_um2=1000.0, max_cortex=0.3):
    """v10 (the user's grades of v9, 190: "this inner loop at the end needs to be removed"): patches of tissue closed in
    by a loop of cut, which the walk drops (walk.reference discards slivers) and then runs all the way round: 197 over
    1000 um2 in 127 sections, all under 20000 um2, a median 78 % EGL and 15 % ML / IGL / white matter (strips of EGL
    between cuts, the closed form of version 8's loops). Returns the patches (those with at most max_cortex ML / IGL /
    white matter labels)."""
    walked = cut | mid
    holes = ndi.binary_fill_holes(walked) & ~walked
    lb, k = ndi.label(holes)
    out = np.zeros_like(holes)
    for j in range(1, k + 1):
        m = lb == j
        if m.sum() * A.PX ** 2 >= min_um2 and np.isin(g[m], (3, 4, 5)).mean() <= max_cortex:
            out |= m
    return out


def fused_bands(g, tis, mid, D, egl_s, t0_um, wide=0.8, min_um=60.0, pale=0.02):
    """v10 (the user's grades of v9: 250 "ordering incorrect", 242 "jumps back into the middle of the cerebellum"): a fused
    fissure with no cut is a band of EGL two EGLs wide (its middle at least wide x t0 from anything that is not EGL, where
    a single EGL of thickness t0 reaches only t0 / 2) with a paler midline in the Nissl (the pia). Returns the ridge cells of
    such bands that lie away from the cuts (min_um or longer)."""
    from skimage import morphology
    eglish = tis & ~ndi.binary_dilation(mid, iterations=1) & ((g == 2) | ((g == 1) & egl_s))
    dE = ndi.distance_transform_edt(eglish) * A.PX
    ridge = morphology.skeletonize(eglish) & (dE >= wide * t0_um)
    ridge &= ndi.distance_transform_edt(~mid) * A.PX > 12.0
    lb, k = ndi.label(ridge, structure=np.ones((3, 3), bool))
    out = np.zeros_like(ridge)
    Ds = ndi.gaussian_filter(D.astype(np.float32), 1.0)
    for j in range(1, k + 1):
        m = lb == j
        if m.sum() * A.PX < min_um:
            continue
        ring = ndi.binary_dilation(m, iterations=max(2, int(round(0.5 * t0_um / A.PX)))) & ~ndi.binary_dilation(m, iterations=1) & eglish
        if ring.any() and Ds[m].mean() <= Ds[ring].mean() - pale:
            out |= m
    return out


def band_cuts(bands, g, tis, mid, keep_one_mouth=True):
    """the cut for each fused band: its ridge, joined to the outside through the EGL by the cheapest way (EGL / unassigned
    1, ML 20, IGL and white matter closed), then onto the pia (nissl_pia, by the caller). If the new cut opens the tissue
    in two (a fissure cut whose inner end ran out at the base, 242), the other ways out of the joined cut are closed: its
    cells within 80 um of those mouths go."""
    if not bands.any():
        return mid, 0
    bg = ~tis
    cost = np.where(np.isin(g, (1, 2, 6)), 1.0, np.where(g == 3, 20.0, np.inf))
    cost[mid] = 0.05
    cost[bands] = 0.05
    way = ER._connect(bands, cost, bg)
    new = mid | ndi.binary_dilation(bands | way, structure=np.ones((2, 2), bool)) & tis
    if keep_one_mouth:
        before = ndi.label(tis & ~mid)[1]
        lb, k = ndi.label(tis & ~new)
        big = np.bincount(lb.ravel())[1:] * A.PX ** 2 > 50000
        if big.sum() > max(1, (np.bincount(ndi.label(tis & ~mid)[0].ravel())[1:] * A.PX ** 2 > 50000).sum()):
            k8 = np.ones((3, 3), bool)
            comp, _ = ndi.label(new, structure=k8)
            touched = np.unique(comp[ndi.binary_dilation(bands, iterations=2) & new])
            mouths = new & ndi.binary_dilation(bg, k8)
            mb, mk = ndi.label(ndi.binary_dilation(mouths, iterations=2) & new, structure=k8)
            near_band = ndi.binary_dilation(bands | way, iterations=3)
            for j in range(1, mk + 1):
                mm = mb == j
                if (mm & near_band).any() or not np.isin(comp[mm], touched[touched > 0]).any():
                    continue
                new &= ~(ndi.distance_transform_edt(~mm) * A.PX <= 80.0)
    return new, int(bands.sum() * A.PX)


def misplaced_mouths(mid, g, tis, egl_s, max_um=150.0, far_um=300.0, close_um=80.0):
    """v10 (the user's grades of v9: 242 "ordering totally incorrect, jumps back into the middle of the cerebellum", 250
    "ordering incorrect"): a fissure cut that opens at the wrong end. Its inner tip lies just under the surface, the fused
    mouth of the fissure, which has no cut, while the cut runs out at its far end (the base, the deep region's edge or
    another fissure), so the walk comes in from there and climbs the fissure from the bottom. Found: a tip of a cut
    reaching the outside through EGL / unassigned cells alone within max_um, at least far_um along the cut from that
    cut's way out. Repair: the tip is opened to the surface along that path and the far way out is closed (the cut's
    cells within close_um of it go). Returns (new cuts, [(tip, um of cut walked from the wrong end)])."""
    from skimage import morphology
    from skimage.graph import MCP_Geometric
    H, W = mid.shape
    k8 = np.ones((3, 3), bool)
    bg = ~tis
    eglish = tis & ~mid & (np.isin(g, (1, 2)) | egl_s)
    cost = np.where(eglish, 1.0, np.inf)
    seeds = np.argwhere(bg & ndi.binary_dilation(eglish, k8))
    if not len(seeds) or not mid.any():
        return mid, []
    cost_b = cost.copy()
    cost_b[bg] = 1.0
    mcp = MCP_Geometric(cost_b)
    dist_out, _ = mcp.find_costs([tuple(q) for q in seeds])
    sk = morphology.skeletonize(mid)
    nb = ndi.convolve(sk.astype(np.uint8), k8.astype(np.uint8), mode="constant") - sk
    tips = np.argwhere(sk & (nb == 1))
    comp, nc = ndi.label(mid, structure=k8)
    mouths = mid & ndi.binary_dilation(bg, k8)
    new, rep = mid.copy(), []
    done = set()
    for e in tips:
        e = tuple(e)
        c = comp[e]
        if c == 0 or c in done or ndi.distance_transform_edt(~bg[max(0, e[0] - 4):e[0] + 5, max(0, e[1] - 4):e[1] + 5]).min() <= 3 and bg[max(0, e[0] - 3):e[0] + 4, max(0, e[1] - 3):e[1] + 4].any():
            continue
        # the tip's nearest EGL-only way out
        nbh = [(e[0] + dy, e[1] + dx) for dy in (-1, 0, 1) for dx in (-1, 0, 1) if 0 <= e[0] + dy < H and 0 <= e[1] + dx < W and eglish[e[0] + dy, e[1] + dx]]
        if not nbh:
            continue
        q0 = min(nbh, key=lambda q: dist_out[q])
        d_um = float(dist_out[q0]) * A.PX
        if not np.isfinite(d_um) or d_um > max_um:
            continue
        cm = comp == c
        cmo = cm & mouths
        if not cmo.any():
            continue
        along = MCP_Geometric(np.where(cm, 1.0, np.inf))
        dal, _ = along.find_costs([tuple(q) for q in np.argwhere(cmo)])
        walked = float(dal[e]) * A.PX
        if not np.isfinite(walked) or walked < far_um:
            continue
        path = np.array(mcp.traceback(q0))
        add = np.zeros_like(mid)
        add[path[:, 0], path[:, 1]] = True
        add[e] = True
        add = ndi.binary_dilation(add, structure=np.ones((2, 2), bool)) & tis
        close = cm & (ndi.distance_transform_edt(~cmo) * A.PX <= close_um)
        new = (new & ~close) | add
        rep.append((e, int(walked)))
        done.add(c)
    return new, rep


def egl_lead(L, valid, prm=XPRM):
    skip = np.isin(L, (1, 6)) & valid
    return np.minimum(np.argmin(skip, axis=1), int(prm["lead_um"] / STEP))


def egl_top(L, valid, lead, cover_um=20.0):
    """EGL within cover_um of the column's first sample past leading unassigned cells, and the EGL bottom (um)."""
    N, Dn = L.shape
    k = int(cover_um / STEP)
    rows = np.arange(N)[:, None]
    idx = np.minimum(lead[:, None] + np.arange(k)[None, :], Dn - 1)
    has = ((L[rows, idx] == 2) & valid[rows, idx]).any(1)
    bot = np.full(N, np.nan)
    for i in np.flatnonzero(has):
        e = (L[i] == 2) & valid[i]
        s0 = lead[i] + int(np.argmax(e[lead[i]:]))
        r = e[s0:]
        bot[i] = (s0 + (int(np.argmin(r)) if not r.all() else len(r))) * STEP
    return has, bot


def egl_fill(L, valid, req, prm=XPRM, min_um=12.0, ml_min_um=8.0):
    """the EGL is continuous (the user, 2026-11-26): every column off the cut surface has EGL at its top. Missing or
    thinner than min_um -> EGL from the top down to the EGL bottom its neighbours have (flatten.fit_line, gaps bridged;
    else the section median), at most 1.5 x the median. Under a filled EGL the order goes on EGL -> ML -> IGL: where IGL
    or white matter follows within ml_min_um, ML down to the depth the neighbours' IGL starts at (else the median ML)."""
    lead = egl_lead(L, valid, prm)
    has, bot = egl_top(L, valid, lead)
    thick = bot - lead * STEP
    good = req & has & (thick >= min_um)
    med = float(np.nanmedian(thick[good])) if good.any() else 32.0
    fe, _ = F.fit_line(np.where(good, thick, np.nan), req & valid[:, 3], dict(FPRM, bridge_um=1e9))
    want = np.clip(np.where(np.isfinite(fe), fe, med), min_um, 1.5 * med)
    need = req & ~(has & (thick >= min_um)) & valid[:, 0]
    eb_, top_, _ = F.bounds(L, valid, FPRM)
    mlw = top_ - eb_
    ml_med = float(np.nanmedian(mlw[good & np.isfinite(mlw)])) if (good & np.isfinite(mlw)).any() else 50.0
    fm, _ = F.fit_line(np.where(good & np.isfinite(mlw) & (mlw > 0), mlw, np.nan), req & valid[:, 3], dict(FPRM, bridge_um=1e9))
    ml_want = np.clip(np.where(np.isfinite(fm), fm, ml_med), ml_min_um, 1.5 * ml_med)
    Lf, fix = L.copy(), np.zeros_like(valid)
    nml = 0
    for i in np.flatnonzero(need):
        a = lead[i]
        n_ = int(valid[i].sum())
        b = min(a + int(round(want[i] / STEP)), n_)
        m = np.zeros(L.shape[1], bool)
        m[a:b] = True
        m &= valid[i] & (L[i] != 0)
        Lf[i, m] = 2
        fix[i, m] = L[i, m] != 2
        k = int(ml_min_um / STEP)
        if b < n_ and np.isin(Lf[i, b:min(b + k, n_)], (4, 5)).any():       # no ML under it: EGL -> ML -> IGL
            c = min(b + int(round(ml_want[i] / STEP)), n_)
            mm = np.zeros(L.shape[1], bool)
            mm[b:c] = True
            mm &= valid[i] & np.isin(Lf[i], (4, 5))
            Lf[i, mm] = 3
            fix[i, mm] = True
            nml += 1
    return Lf, fix, dict(columns_filled=int(need.sum()), filled_um=int(need.sum() * STEP), egl_med_um=round(med, 1), ml_added_columns=nml)


def perimeter(Q, piece, mid, cut):
    """the IF perimeter checks (feedback: keep to the perimeter): pieces, largest step, steps passing over a cut cell,
    enclosed non-tissue regions holding cut cells (closed slits)."""
    steps = np.hypot(*np.diff(Q, axis=0).T) * A.PX
    same = np.diff(piece) == 0
    hops = 0
    for i in np.flatnonzero(same & (steps > 1.5 * STEP)):
        t = np.linspace(0, 1, 6)[1:-1, None]
        pts = np.round(Q[i] + t * (Q[i + 1] - Q[i])).astype(int)
        hops += int(mid[pts[:, 0], pts[:, 1]].any())
    hole = ndi.binary_fill_holes(cut) & ~cut
    hl, nh = ndi.label(hole)
    slits = int(len(np.unique(hl[hole & mid]))) if nh else 0
    return dict(pieces=int(len(np.unique(piece))), max_step_um=round(float(steps[same].max()), 1) if same.any() else 0.0,
                hops=hops, closed_slits=slits)


def anomalies(L, valid, ok, req, prm=XPRM):
    """the IF anomaly patterns on a strip (flatten.igl_line, flat_fix.geometry, flatten.egl_peaks) and EGL continuity."""
    ex = FF.expected(L, valid, ok, prm)
    il = F.igl_line(L, valid, ok, FPRM)
    geo = FF.geometry(L, valid, ok, ex, prm)
    pk = F.egl_peaks(L, valid, ok)
    has, _ = egl_top(L, valid, egl_lead(L, valid, prm))
    return dict(egl_continuous=round(float(has[req].mean()), 4) if req.any() else 1.0, egl_gap_um=int((req & ~has).sum() * STEP),
                igl_present=round(il["stats"]["igl_present_um"] / max(il["stats"]["covered_um"], 1), 3),
                igl_missing_um=il["stats"]["missing_um"], igl_off_um=il["stats"]["off_um"], no_ml_um=il["stats"]["no_ml_um"],
                geometry_um=int(geo.sum() * STEP), egl_peaks=int(len(pk[0]) if isinstance(pk, tuple) else int(np.sum(pk))))


def one_pass(sec, ctx, mid, prm=XPRM):
    """one full pass with the given cuts: the walk and columns (walk_measure), the thin cap, the strip, the EGL fill, the
    refinement (flat_fix), the repaint and clean-up, the continuity write-back, and the error signs on the corrected
    labels (strip_errors). Returns everything flatten_one reports or saves."""
    lab, g0, tis, D, egl_s = ctx["lab"], ctx["g0"], ctx["tis"], ctx["D"], ctx["egl_s"]
    W0 = walk_measure(sec, g0, tis, mid, egl_s, lab)
    refs, cut, mid, g, wrep = W0["refs"], W0["cut"], W0["mid"], W0["g"], W0["wrep"]
    Q, n, piece, X, valid = W0["Q"], W0["n"], W0["piece"], W0["X"], W0["valid"]
    N, Dn = valid.shape
    if WK.PRM["cap"]:                                        # the line is on the EGL: a thin cap above it -> EGL
        capc = WK.cap(X, valid, g, egl_s) & (g != 6)
        g = g.copy()
        g[capc] = 2
    cortex = cut & np.isin(g, (1, 2, 3, 4, 5))
    flat = X.reshape(-1, 2).T
    L = ndi.map_coordinates(g, flat, order=0, mode="constant").reshape(N, Dn).astype(np.uint8)
    L[~valid] = 0
    cs = cut_surface(Q, n, piece, g, cut, egl_s, lab)
    req = ~cs & (valid.sum(1) * STEP >= 24)
    ok0 = F.coverage(L, valid, FPRM)
    sc = (ok0 & ~cs) | req                                      # v7: never on the cut surface (F.coverage let some in)
    before = anomalies(L, valid, sc, req, prm)                 # scored on the same columns as after
    # 1. the EGL is continuous off the cut surface
    L1, fix1, frep = egl_fill(L, valid, req, prm)
    # 2. refinement along the line (flat_fix), every column off the cut surface modelled, its top held to EGL
    ok = req.copy()
    starts = np.r_[0, np.cumsum([len(r["Q"]) for r in refs])]
    Fx, S = strip_features(D, X, valid, L1, prm)
    p2 = dict(prm, start_ml_cost=1e3)
    ex = FF.expected(L1, valid, ok, p2)
    lead, end = FF.ranges(L1, valid, ok, ex["ftop"], ex["fbot"], p2)
    ll, info = FF.stain_model(Fx, L1, valid, ok, ex, lead, end, p2)
    st = FF.viterbi(ll, L1, lead, end, (ex["feb"], ex["ftop"], ex["fbot"]), p2)
    e2 = FF.seg_bounds(st, ok, valid)
    exp2 = tuple(np.where(np.isfinite(a), a, b) for a, b in zip(e2, (ex["feb"], ex["ftop"], ex["fbot"])))
    st = FF.viterbi(ll, L1, lead, end, exp2, p2, band3=(ex["feb"], ex["ftop"], ex["fbot"]))
    Lf, fix2, reg = FF.errors(L1, st, p2)
    regs = FF.regions(L1, Lf, fix2, reg)
    fix = (fix1 | fix2) & (Lf != L)
    new_g, chg = FF.paint(g, cortex, X, valid, fix, Lf, p2)
    new = np.zeros_like(lab)
    for a_, b_ in TO_ALLEN.items():
        new[(new_g == a_) & cortex] = b_
    un = cortex & (new == 0)                    # unassigned cells (slit leftovers, walk fill): the nearest label
    if un.any() and (new > 0).any():
        idx = ndi.distance_transform_edt(new == 0, return_distances=False, return_indices=True)
        new[un] = new[idx[0][un], idx[1][un]]
    tmp = A.anatomy(new.copy(), new > 0, A.PRM, A.PX)
    tmp = A.igl_seal(tmp, A.PRM, A.PX)
    new = A.wm_connect(tmp, A.PRM, A.PX)
    new[lab == A.CODE["DEEP"]] = A.CODE["DEEP"]
    new_g = np.zeros_like(g)
    for a_, b_ in TO_IF.items():
        new_g[new == a_] = b_
    Lnew = ndi.map_coordinates(new_g, flat, order=0, mode="constant").reshape(N, Dn).astype(np.uint8)
    Lnew[~valid] = 0
    # continuity on the grid: a thin filled EGL can lose the vote at the surface pixel, and the island rule (EGL must touch
    # the surface) then gives it back to the ML (222: 317 columns). Columns still without EGL get theirs written
    # straight onto the cells they pass through, from the line point down.
    has_new, _ = egl_top(Lnew, valid, egl_lead(Lnew, valid, prm))
    gapc = req & ~has_new
    if gapc.any():
        H_, W_ = new.shape
        for i in np.flatnonzero(gapc):
            ks = np.flatnonzero((L1[i] == 2) & valid[i])
            pts = np.vstack([Q[i:i + 1], X[i, ks]])
            r_ = np.clip(np.round(pts[:, 0]).astype(int), 0, H_ - 1)
            c_ = np.clip(np.round(pts[:, 1]).astype(int), 0, W_ - 1)
            m = np.isin(new[r_, c_], (A.CODE["ML"], A.CODE["IGL"], A.CODE["WM"], 0)) & cut[r_, c_]
            new[r_[m], c_[m]] = A.CODE["EGL"]
        new_g = np.zeros_like(g)
        for a_, b_ in TO_IF.items():
            new_g[new == a_] = b_
        Lnew = ndi.map_coordinates(new_g, flat, order=0, mode="constant").reshape(N, Dn).astype(np.uint8)
        Lnew[~valid] = 0
    after = anomalies(Lnew, valid, sc, req, prm)
    errf, edf, err_final = strip_errors(Q, n, X, valid, Lnew, cs, piece, mid)   # v9: the error signs on the corrected labels
    # v10: the line round a patch closed in by cuts, and fused EGL bands with no cut (image cells, counted in um of ridge)
    holes = cut_holes(cut, mid, g)
    H_, W_ = g.shape
    qi = np.clip(np.round(Q).astype(int), 0, [H_ - 1, W_ - 1])
    errf["hole"] = (ndi.distance_transform_edt(~holes)[qi[:, 0], qi[:, 1]] <= 3) if holes.any() else np.zeros(len(Q), bool)
    t0 = float(np.median(edf[req & (edf > 0)])) if (req & (edf > 0)).any() else 35.0
    bands = fused_bands(g, tis, mid, D, egl_s, t0)
    band_um = int(bands.sum() * A.PX)
    mm_new, mm_rep = misplaced_mouths(mid, g, tis, egl_s)
    mouth_um = int(sum(w_ for _, w_ in mm_rep))
    lens_ = np.bincount(piece) * STEP
    piece_um = int(lens_.sum() - lens_.max() + 2000 * (len(lens_) - 1))      # an inner loop or a split section
    err_final = int(err_final + errf["hole"].sum() * STEP + band_um + mouth_um + piece_um)
    return dict(holes=holes, bands=bands, band_um=band_um, t0=t0, mouth_mid=mm_new, mouth_rep=mm_rep, mouth_um=mouth_um, refs=refs, cut=cut, mid=mid, g=g, wrep=wrep, Q=Q, n=n, piece=piece, X=X, valid=valid, L=L, L1=L1, Lf=Lf,
                Lnew=Lnew, st=st, fix=fix, reg=reg, regs=regs, S=S, cs=cs, req=req, chg=chg, starts=starts, new=new,
                new_g=new_g, before=before, after=after, frep=frep, info=info, errf=errf, edf=edf, score=err_final,
                walk_err={k: int(v.sum() * STEP) for k, v in W0["err"].items()})


def flatten_one(sec, src=None, save=True, prm=XPRM, rounds=4):
    """v9 (the user 2026-11-26: "flag areas where the expected egl and ml thickness is grossly abnormal. then you can just
    recursively find and repair the errors. you could run the linearized section correct and repeat until these issues
    have been solved or improved"): a full pass (one_pass: walk, flatten, correct), the error signs on the corrected
    strip (strip_errors: loops, EGL too deep, ML abnormal, columns that never reach the IGL), repairs of the cuts
    (egl_loops for loops; fused_cuts for EGL too deep), and a new full pass, up to `rounds` rounds. Each round tries all
    repairs; if that scores worse than the round before, the loop repairs alone and the EGL cuts alone are tried too and
    the best goes on (a merge can take two rounds to settle). The pass with the least flagged line is kept. (Scoring
    the walk's labels before the correction instead chose worse states in 4 of 8 test sections.)"""
    t0 = time.time()
    lab, g0, tis, slit, D = grids(sec, src)
    egl_s = egl_dark(D, lab)
    ctx = dict(lab=lab, g0=g0, tis=tis, D=D, egl_s=egl_s)
    mid = clean_cuts(slit, tis, g0, egl_s=egl_s)
    mid, _ = nissl_pia(mid, g0, tis, D, egl_s)             # v10: the cuts on the pia between the two EGLs
    P = one_pass(sec, ctx, mid, prm)
    first = dict(P["errf"]); first = {k: int(v.sum() * STEP) for k, v in first.items()}
    best, hist, log = P, [P["score"]], []
    for rnd in range(rounds):
        if P["score"] == 0:
            break
        E = P["errf"]
        lb_, k_ = ndi.label(E["loop"])
        lruns = [(int(np.flatnonzero(lb_ == j)[0]), int(np.flatnonzero(lb_ == j)[-1])) for j in range(1, k_ + 1)]
        m_l, rep_l = egl_loops(P["Q"], P["X"], P["valid"], P["Lnew"], P["cs"], P["mid"], tis, P["g"], runs=lruns) if lruns else (P["mid"], [])
        add, rep_e = fused_cuts(P["Q"], P["X"], P["valid"], P["Lnew"], E["egl"], P["edf"], P["g"], tis)
        reps = {}                                            # name -> (new cuts, error it targets)
        if rep_l:
            reps["loops"] = (m_l, int(E["loop"].sum() * STEP))
        if add.any():
            reps["EGL cuts"] = (P["mid"] | add, int(E["egl"].sum() * STEP))
        if P["holes"].any():                                 # v10: a patch closed in by cuts -> one cut down its middle
            reps["closed patches"] = (P["mid"] | P["holes"], int(E["hole"].sum() * STEP))
        if P["bands"].any():                                 # v10: a fused band with no cut -> a cut down its pia
            m_b, _ = band_cuts(P["bands"], P["g"], tis, P["mid"])
            reps["fused bands"] = (m_b, P["band_um"])
        if P["mouth_rep"]:                                   # v10: a fissure cut opening at the wrong end
            reps["misplaced mouths"] = (P["mouth_mid"], P["mouth_um"])
        if not reps:
            break
        def fin(m_):
            m_ = tidy_cuts(m_, tis, P["g"])
            m_, _ = nissl_pia(m_, P["g"], tis, D, egl_s)
            return m_
        tries = []
        if len(reps) > 1:
            allm = P["mid"].copy()
            if "loops" in reps:
                allm = reps["loops"][0].copy()
            for k2, (m2, _) in reps.items():
                if k2 != "loops":
                    allm |= m2
            tries.append(("all: " + ", ".join(reps), fin(allm), rep_l if "loops" in reps else [], rep_e if "EGL cuts" in reps else []))
        for k2, (m2, _) in sorted(reps.items(), key=lambda kv: -kv[1][1]):
            tries.append((k2, fin(m2) if k2 != "loops" else m2, rep_l if k2 == "loops" else [], rep_e if k2 == "EGL cuts" else []))
        got = []
        for name, m_, rl, re_ in tries:
            try:
                P1 = one_pass(sec, ctx, m_, prm)
            except Exception as e:                          # a repair the walk cannot take (293: "5 is not in list"): skipped
                log.append(dict(round=rnd, failed=name, error=repr(e)[:120]))
                continue
            got.append((P1["score"], name, P1, rl, re_))
            if P1["score"] < P["score"]:
                break
        if not got:
            break
        sc_, name, P1, rl, re_ = min(got, key=lambda t: t[0])
        log.append(dict(round=rnd, took=name, score=sc_, loops=len(rl), egl_cuts=sum(r_["kept"] for r_ in re_)))
        P = P1
        hist.append(sc_)
        if sc_ < best["score"]:
            best = P1
    P = best
    Q, n, piece, X, valid, cs, req, mid, cut, wrep = P["Q"], P["n"], P["piece"], P["X"], P["valid"], P["cs"], P["req"], P["mid"], P["cut"], P["wrep"]
    N = len(Q)
    new, new_g, g, errf = P["new"], P["new_g"], P["g"], P["errf"]
    per = perimeter(Q, piece, mid, cut)
    g4 = np.zeros_like(g)
    for a_, b_ in TO_IF.items():
        g4[lab == a_] = b_
    a2 = lambda m: int(m.sum() * A.PX * A.PX)
    names = {2: "EGL", 3: "ML", 4: "IGL", 5: "WM"}
    trans = {f"{names[a]}->{names[b]}": a2(cut & (g4 == a) & (new_g == b)) for a in names for b in names if a != b}
    res = dict(sec=int(sec), length_mm=round(N * STEP / 1000, 2), cut_surface_mm=round(float(cs.sum() * STEP / 1000), 2),
               start_kind=wrep["start"].get("kind"), start_at=wrep["start"].get("at_frac"), start_moved_um=wrep["start"].get("moved_um", 0), **per,
               peak_cuts=wrep["peak_cuts"], tip_cuts=wrep["tip_cuts"], repair_log=log, repair_rounds=len(hist) - 1,
               err_um_rounds=hist, err_um_first=hist[0], err_um_final=P["score"], band_um_final=P["band_um"], mouth_um_final=P["mouth_um"],
               **{f"err_{k}_um_first": v for k, v in first.items()}, **{f"err_{k}_um_final": int(v.sum() * STEP) for k, v in errf.items()},
               turns_open_before=wrep["turns_before"].get("open"), turns_open_after=wrep["turns_after"].get("open"),
               turns_cut_before=wrep["turns_before"].get("cut"), turns_cut_after=wrep["turns_after"].get("cut"),
               **P["frep"], **P["info"], regions=int(len(P["regs"])), changed_um2=a2(cut & (g4 != new_g) & (g4 > 1) & (new_g > 1)),
               changes_um2={k: v for k, v in trans.items() if v},
               **{f"{k}_before": v for k, v in P["before"].items()}, **{f"{k}_after": v for k, v in P["after"].items()})
    if save:
        OUT.mkdir(parents=True, exist_ok=True)
        tifffile.imwrite(OUT / f"sec{sec}_labels.tif", new, compression="zlib")
        np.savez_compressed(OUT / f"sec{sec}.npz", Q=Q.astype(np.float32), n=n.astype(np.float32), piece=piece, X=X.astype(np.float32),
                            valid=valid, ok=req, cs=cs, L=P["L"], L_fill=P["L1"], L_fix=P["Lf"], L_new=P["Lnew"], st=P["st"], fix=P["fix"], reg=P["reg"],
                            geo=FF.geometry(P["Lnew"], valid, req, FF.expected(P["Lnew"], valid, req, prm), prm), S=P["S"].astype(np.float16),
                            mid=mid, cut=cut, changed=P["chg"], starts=P["starts"],
                            err_loop=errf["loop"], err_egl=errf["egl"], err_ml=errf["ml"], err_noigl=errf["noigl"],
                            err_hole=errf["hole"], bands=P["bands"])
        (OUT / f"sec{sec}_regions.json").write_text(json.dumps(P["regs"]))
    res["seconds"] = round(time.time() - t0, 1)
    return res


def best_of(prev, label="v9", secs=None, procs=8):
    """keep, per section, whichever of the previous version (prev) and this one leaves less error by the same rule
    (rescore_v10 on both). The repair loop explores other repairs than the previous version did, so its best state can
    still be worse. A section taken from prev keeps prev's files and summary row (with kept_from = label). Writes
    errors_v10_rule.csv in both folders."""
    import shutil
    from multiprocessing import Pool
    prev = Path(prev)
    cur = pd.read_csv(OUT / "summary.csv").set_index("sec")
    old = pd.read_csv(prev / "summary.csv").set_index("sec")
    secs = secs or cur.index.tolist()
    with Pool(procs) as p:
        ec = dict(zip(secs, p.starmap(rescore_v10, [(s_, OUT) for s_ in secs])))
        ep = dict(zip(secs, p.starmap(rescore_v10, [(s_, prev) for s_ in secs])))
    taken = []
    for sec in secs:
        failed = "error" in cur.columns and isinstance(cur.loc[sec].get("error"), str)
        if failed or ep[sec]["total"] < ec[sec]["total"]:
            for f in (f"sec{sec}_labels.tif", f"sec{sec}_regions.json", f"sec{sec}.npz"):
                shutil.copy2(prev / f, OUT / f)
            row = old.loc[sec].to_dict()
            row.update(kept_from=label, error=np.nan)
            for k, v in row.items():
                if k not in cur.columns:
                    cur[k] = None
                cur[k] = cur[k].astype(object)
                cur.loc[sec, k] = v if not isinstance(v, (list, dict)) else str(v)
            ec[sec] = ep[sec]
            taken.append(int(sec))
    was = cur["kept_from"] if "kept_from" in cur.columns else pd.Series(None, index=cur.index)
    cur["kept_from"] = [label if s_ in taken else (was.get(s_) if isinstance(was.get(s_), str) and was.get(s_) != label else "v10") for s_ in cur.index]
    cur.reset_index().to_csv(OUT / "summary.csv", index=False)
    pd.DataFrame([dict(sec=s_, **ec[s_]) for s_ in secs]).to_csv(OUT / "errors_v10_rule.csv", index=False)
    pd.DataFrame([dict(sec=s_, **ep[s_]) for s_ in secs]).to_csv(prev / "errors_v10_rule.csv", index=False)
    return taken


def rescore_v10(sec, src=OUT):
    """the v10 error total (strip_errors + line round closed patches + uncut fused bands) of a saved flattening."""
    src = Path(src)
    z = np.load(src / f"sec{sec}.npz")
    lab, g0, tis, slit, D = grids(sec)
    egl_s = egl_dark(D, lab)
    labn = tifffile.imread(src / f"sec{sec}_labels.tif")
    g = np.zeros(labn.shape, np.uint8)
    for a_, b_ in TO_IF.items():
        g[labn == a_] = b_
    Q, mid, cut = z["Q"], z["mid"].astype(bool), z["cut"].astype(bool)
    m, edf, tot = strip_errors(Q, z["n"], z["X"], z["valid"], z["L_new"], z["cs"], z["piece"], mid)
    holes = cut_holes(cut, mid, g)
    qi = np.clip(np.round(Q).astype(int), 0, np.array(g.shape) - 1)
    hole = (ndi.distance_transform_edt(~holes)[qi[:, 0], qi[:, 1]] <= 3) if holes.any() else np.zeros(len(Q), bool)
    req = z["ok"]
    t0 = float(np.median(edf[req & (edf > 0)])) if (req & (edf > 0)).any() else 35.0
    bands = fused_bands(g, cut | mid, mid, D, egl_s, t0)
    out = {k: int(v.sum() * STEP) for k, v in m.items()}
    _, mm = misplaced_mouths(mid, g, cut | mid, egl_s)
    piece = z["piece"]
    lens = np.bincount(piece) * STEP
    extra = int(lens.sum() - lens.max() + 2000 * (len(lens) - 1))   # v10: every extra piece of line (an inner loop, a split
    out.update(hole=int(hole.sum() * STEP), band=int(bands.sum() * A.PX), mouth=int(sum(w_ for _, w_ in mm)),   # section)
               pieces=extra)
    out["total"] = int(sum(out.values()))
    return out


def rescore(sec, src=OUT, prm=XPRM):
    """the anomaly patterns of a saved flattening (labels after), scored off its cut surface as flatten_one scores them
    (for comparing versions saved before the v7 scoring)."""
    z = np.load(Path(src) / f"sec{sec}.npz")
    L, valid, req, cs = z["L_new"], z["valid"], z["ok"], z["cs"]
    sc = (F.coverage(L, valid, FPRM) & ~cs) | req
    return dict(sec=int(sec), **anomalies(L, valid, sc, req, prm))


def _one(sec):
    import warnings
    warnings.filterwarnings("ignore")
    try:
        return flatten_one(sec)
    except Exception as e:                                   # report, don't stop the batch
        return dict(sec=int(sec), error=repr(e)[:300])


def run(secs=None, procs=8):
    from multiprocessing import Pool
    st = json.loads((A.ALLEN / "p7_nissl_stats.json").read_text())
    off = {r["sec"]: r["offset_um"] for r in st}
    secs = secs or sorted(int(p.stem[3:].split("_")[0]) for p in A.OUT.glob("sec*_labels.tif"))
    with Pool(procs) as p:
        rows = p.map(_one, secs)
    df = pd.DataFrame(rows)
    df.insert(1, "offset_um", df.sec.map(off))
    if len(secs) > 20:
        df.to_csv(OUT / "summary.csv", index=False)
    return df


if __name__ == "__main__":
    import warnings
    warnings.filterwarnings("ignore")
    secs = [int(x) for x in sys.argv[1:] if x.isdigit()]
    df = run(secs or None)
    pd.set_option("display.width", 250)
    cols = [c for c in ("sec", "offset_um", "start_kind", "start_at", "pieces", "max_step_um", "hops", "closed_slits", "length_mm", "cut_surface_mm",
                        "peak_cuts", "tip_cuts", "turns_open_before", "turns_open_after", "egl_continuous_before", "egl_continuous_after",
                        "columns_filled", "changed_um2", "igl_present_before", "igl_present_after", "geometry_um_before", "geometry_um_after",
                        "no_ml_um_before", "no_ml_um_after", "egl_peaks_before", "egl_peaks_after", "seconds", "error") if c in df]
    print(df[cols].to_string())
