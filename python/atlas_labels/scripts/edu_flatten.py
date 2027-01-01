"""
Flattened EdU slides (2026-11-28; the user: "can you attempt to unravel the edu images and flatten them, I am very curious
if this works").

The 12 EdU sections (seg_edu.py) have no hand labels and no fissure cuts: the layers are the corpus network's, from the
DAPI page alone (seg_edu: L_dapi), or with EDU_LAYERS=p27 from DAPI + p27 (edu_layers_p27: the second page is p27). The IF / Allen flattening runs on them:

1. Labels: network EGL / ML / IGL / WM -> IF codes 2 / 3 / 4 / 5 on the 4 um grid; tissue = network tissue.
   "Stain EGL" (the IF pipeline's independent EGL evidence, egl_s) = the network's EGL probability >= EGL_P: the DAPI
   alone cannot tell EGL from IGL (median DAPI of IGL >= EGL in 9 of 12 sections).
   ML outside the EGL is taken out (outer_ml; v2, after the first run: in 11 of 12 sections the DAPI tissue mask takes in the
   pia / meninges and the network calls them ML, 21-33 % of its ML; the line then ran on that rim, EGL at the top of only
   33-67 % of the columns). An ML cell is outside when no straight ray from it (16 directions, 100 um) meets IGL or white
   matter before EGL or background. On the open surface this trims the rim; inside a fused fissure it opens the pia line
   between the two EGLs, a thin slit that becomes the fissure cut (as the Allen label slits, allen_flatten.grids).
2. Fissure cuts: the network gives a fused fissure as one block of EGL (no background between the two EGLs; the tissue
   has no holes and almost no slits). The cuts come from flatten.midline (EGL cells whose nearest cortex lies in opposite
   directions from their neighbour's, joined to the open surface through the EGL), pruned (flatten.prune_cuts), stranded
   pieces joined, and moved onto the pia between the two EGLs (allen_flatten.nissl_pia on the DAPI: the pia is the dim
   line between two dense EGLs, as the pale line in the Nissl).
3. The walk (walk.py: peak cuts, tip cuts, one clockwise loop with arc corner cuts, the thin cap), starting where the IF
   line starts (walk.start: the left end of the white-matter cut surface, so the cut surface comes last).
4. Columns: streamlines of the smoothed signed distance (flatten.streamlines), 2 um steps to 300 um.
5. Find, repair, repeat (allen_flatten v9 / v10): the strip's error signs (loops in the EGL, EGL far deeper than along
   the line around it, ML abnormal, columns that never reach the IGL, the line round a patch closed in by cuts, fused
   bands with no cut, extra pieces of line); repairs egl_loops / fused_cuts / cut_holes / band_cuts; a new pass; up to
   ROUNDS rounds, the pass with the least error kept. No label refinement (flat_fix): the strip labels are the network's,
   as walked.
6. Strips (position along the line x depth, 2 um x 2 um) of the raw DAPI and EdU pages, and the EdU+ nuclei (seg_edu
   peaks above its per-section threshold) placed on the strip.

    python3 scripts/edu_flatten.py                 # all 12 -> outputs/edu_flatten/<id>.npz + summary.csv
    python3 scripts/edu_flatten.py edu_s1_3        # some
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

sys.path.insert(0, str(Path(__file__).parent))
import allen_layers as A  # noqa: E402
import allen_flatten as AF  # noqa: E402
import flatten as F  # noqa: E402
import flat_fix as FF  # noqa: E402
import egl_repair as ER  # noqa: E402
import shape_check as SC  # noqa: E402
import walk as WK  # noqa: E402

GRID = 4.0                                    # the network grid (seg_new.channels), um per cell
for _m in (F, FF, ER, SC, WK):               # allen_flatten set these to the Allen 3.96 um; the modules read G at call time
    _m.G = GRID
A.PX = GRID                                   # allen_flatten's helpers read the cell size from allen_layers
ROOT = A.ROOT
EDU = ROOT / "outputs/seg/edu"
# layer source: "dapi" (seg_edu L_dapi, the network on DAPI alone; outputs/edu_flatten) or "p27" (edu_layers_p27 L_fix,
# the network on DAPI + p27 with sparse "EGL" turned to ML; outputs/edu_flatten_p27). Set with EDU_LAYERS=p27.
SOURCE = os.environ.get("EDU_LAYERS", "dapi")
P27 = ROOT / "outputs/seg/edu_p27"
OUT = ROOT / ("outputs/edu_flatten" if SOURCE == "dapi" else "outputs/edu_flatten_p27")
STEP = F.STEP
FPRM = AF.FPRM
EGL_P = 0.35
ROUNDS = 4
NET_TO_IF = np.array([0, 2, 3, 4, 5], np.uint8)   # network 0 bg, 1 EGL, 2 ML, 3 IGL, 4 WM
# how far the outer-ML test looks for IGL / white matter. 100 um (EdU and H3K27me3 slides, 20x, ML ~60-70 um); the
# automated pipeline uses 200 (cerebellum_pipeline: at 100 the thicker 10x ML lost a band just under the EGL, 2026-12-11)
OUTER_REACH_UM = 100.0


# ------------------------------------------------------------------------------------------------------ inputs
def layers(id_):
    """the network layers the flattening runs on (SOURCE)."""
    if SOURCE == "p27":
        return np.load(P27 / f"{id_}.npz")["L_fix"]
    return np.load(EDU / f"{id_}.npz")["L_dapi"]


def prob(id_):
    """the 4-network ensemble's class probabilities from the DAPI page alone (as seg_edu's L_dapi), cached."""
    OUT.mkdir(parents=True, exist_ok=True)
    if SOURCE == "p27":
        return np.load(P27 / f"{id_}.npz")["P"].astype(np.float32)
    f = OUT / f"{id_}_P.npz"
    if f.exists():
        return np.load(f)["P"].astype(np.float32)
    import seg_edu as SE
    Z = np.load(EDU / f"{id_}.npz")
    X = Z["X"].astype(np.float32)
    X[2] = 0.0
    X[5] = 0.0
    P = SE.ensemble(X)
    L = np.argmax(P, 0).astype(np.uint8)
    L[~(X[4] > 0.5)] = 0
    agree = float(np.mean(L == Z["L_dapi"]))
    print(id_, "probabilities; argmax = L_dapi on", round(agree, 4), flush=True)
    np.savez_compressed(f, P=P.astype(np.float16))
    return P


def outer_ml(g, tis, reach_um=100.0, ndir=16):
    """ML cells outside the EGL: no straight ray from the cell (ndir directions, reach_um) meets IGL or white matter
    before it meets EGL or background (unassigned and ML cells are passed through)."""
    H, W = g.shape
    ml = np.argwhere(g == 3)
    inner = np.zeros(len(ml), bool)
    for j in range(ndir):
        a = 2 * np.pi * j / ndir
        d = np.array([np.sin(a), np.cos(a)])
        done = np.zeros(len(ml), bool)
        for s_ in range(1, int(reach_um / GRID) + 1):
            p = np.round(ml + s_ * d).astype(int)
            out = (p[:, 0] < 0) | (p[:, 0] >= H) | (p[:, 1] < 0) | (p[:, 1] >= W)
            p = np.clip(p, 0, [H - 1, W - 1])
            c = np.where(out | ~tis[p[:, 0], p[:, 1]], 0, g[p[:, 0], p[:, 1]])
            hit = ~done & (c != 3) & (c != 1)
            inner |= hit & np.isin(c, (4, 5))
            done |= hit
    m = np.zeros(g.shape, bool)
    m[ml[~inner, 0], ml[~inner, 1]] = True
    return m


def trim(L):
    """the network layers (L_dapi) with what is not cerebellum taken out: specks of debris off the section (< 0.05 mm2),
    ML outside the EGL (outer_ml: the pia/meninges the network calls ML) and the crumbs that trim cuts off (< 0.02 mm2).
    Returns the IF-coded labels, the tissue left (holes filled) and the masks taken out (debris, outer ML, crumbs)."""
    tis = L > 0
    debris = np.zeros(L.shape, bool)
    lb, n = ndi.label(tis)
    if n > 1:                                                  # specks of debris off the section
        sz = np.bincount(lb.ravel())
        sz[0] = 0
        keep = sz[lb] * GRID ** 2 >= 0.05e6
        debris = tis & ~keep
        tis = keep
    tis = ndi.binary_fill_holes(tis)
    g = NET_TO_IF[L]
    g[~tis] = 0
    g[tis & (g == 0)] = 1
    out = outer_ml(g, tis, reach_um=OUTER_REACH_UM)
    g[out] = 0
    tis = tis & ~out
    crumbs = np.zeros(L.shape, bool)
    lb, n = ndi.label(tis)                                     # crumbs the trim cut off
    if n > 1:
        sz = np.bincount(lb.ravel())
        sz[0] = 0
        keep = sz[lb] * GRID ** 2 >= 0.02e6
        crumbs = tis & ~keep
        tis = keep
        g[~tis] = 0
    return g, tis, dict(debris=debris, outer_ml=out, crumbs=crumbs)


def grids(id_, slit_px=2):
    """IF-coded labels, tissue, DAPI (X[0]: log DAPI vs the section median, 4 um smoothing), stain EGL, the thin slits
    left where ML outside the EGL was taken out (cut material), and the area taken out."""
    Z = np.load(EDU / f"{id_}.npz")
    X = Z["X"].astype(np.float32)
    g, tis, rm = trim(layers(id_))
    out = rm["outer_ml"]
    # thin slits (the pia lines in fused fissures, narrow open fissures) as in allen_flatten.grids
    cortex = np.isin(g, (2, 3, 4, 5))
    slit = (A._close_r(cortex, slit_px) | ndi.binary_fill_holes(cortex)) & ~cortex
    lb, n = ndi.label(slit)
    if n:
        e = ndi.distance_transform_edt(slit)
        wide = np.asarray(ndi.maximum(e, lb, index=np.arange(1, n + 1))) > slit_px + 1
        slit &= ~np.r_[False, wide][lb]
    egl_share = ndi.uniform_filter((g == 2).astype(np.float32), 5) / np.maximum(ndi.uniform_filter(cortex.astype(np.float32), 5), 1e-3)
    g[slit] = np.where(egl_share[slit] >= 0.5, 2, 1)
    tis = ndi.binary_fill_holes(cortex | slit)
    g[tis & (g == 0)] = 1
    P = prob(id_)
    egl_s = tis & ((P[1] >= EGL_P) | (slit & (g == 2)))
    return g, tis, X[0], egl_s, P, slit, int(out.sum() * GRID ** 2)


def cuts(g, tis, D, egl_s, slit):
    """fissure cuts: the slits (pia lines) and the midlines of the fused EGL (see the module notes), cleaned as the Allen
    label slits (allen_flatten.clean_cuts: one thin line per fissure, shallow cuts dropped, pruned, stranded pieces
    joined), then onto the pia."""
    m0 = F.midline(g, tis, FPRM)
    rep = dict(slit_um2=int(slit.sum() * GRID ** 2), midline_um=int(m0.sum() * GRID))
    mid = AF.clean_cuts(slit | m0, tis, g, egl_s=egl_s)
    if mid.any():
        mid, rep["pia_moved_um"] = AF.nissl_pia(mid, g, tis, D, egl_s)
    rep["cut_um"] = int(mid.sum() * GRID / 2)                     # cuts are 2 cells wide
    return mid, rep


# ------------------------------------------------------------------------------------------------------ one pass
def walk_line(id_, g, tis, mid, egl_s):
    """the IF line steps after the cuts (allen_flatten.walk_line without its lower-left start: the walk starts where
    walk.start puts it, the left end of the cut surface, as the IF line)."""
    tc = F.cut_tissue(tis, FPRM)
    pk_add, pk_rep = F.peak_cuts(g, tc, tis, mid, egl_s, FPRM)
    mid = mid | pk_add
    g = g.copy()
    tip_add, tip_rep = WK.tip_cuts(g, tc, tis, mid, egl_s, fprm=FPRM)
    mid = mid | tip_add
    if tip_add.any():
        tb = WK.band(g, tis, tip_add, tip_rep, egl_s) & ~mid
        g[tb] = 2
    mid = F.join_stranded(mid, tc, g)
    refs, cut, cut_old, wrep = WK.reference(id_, g, tis, mid, egl_s, fprm=FPRM)
    g, wfill, wtrim = WK.labels_after(id_, g, cut_old, cut, egl_s)
    wrep = dict(wrep, peak_cuts=int(sum(r["kept"] for r in pk_rep)), tip_cuts=int(sum(r["kept"] for r in tip_rep)))
    return refs, cut, mid, g, wrep


def one_pass(id_, ctx, mid):
    g0, tis, D, egl_s = ctx["g"], ctx["tis"], ctx["D"], ctx["egl_s"]
    refs, cut, mid, g, wrep = walk_line(id_, g0, tis, mid, egl_s)
    Q = np.concatenate([r["Q"] for r in refs])
    n = np.concatenate([r["n"] for r in refs])
    piece = np.concatenate([np.full(len(r["Q"]), i) for i, r in enumerate(refs)])
    X, valid = F.streamlines(Q, n, cut, FPRM)
    if WK.PRM["cap"]:                                          # the line is on the EGL: a thin cap above it -> EGL
        capc = WK.cap(X, valid, g, egl_s)
        g = g.copy()
        g[capc] = 2
    N, Dn = valid.shape
    L = ndi.map_coordinates(g, X.reshape(-1, 2).T, order=0, mode="constant").reshape(N, Dn).astype(np.uint8)
    L[~valid] = 0
    cs = AF.cut_surface(Q, n, piece, g, cut, egl_s, g)
    err, ed, tot = AF.strip_errors(Q, n, X, valid, L, cs, piece, mid)
    holes = AF.cut_holes(cut, mid, g)
    H_, W_ = g.shape
    qi = np.clip(np.round(Q).astype(int), 0, [H_ - 1, W_ - 1])
    err["hole"] = (ndi.distance_transform_edt(~holes)[qi[:, 0], qi[:, 1]] <= 3) if holes.any() else np.zeros(len(Q), bool)
    req = ~cs & (valid.sum(1) * STEP >= 24)
    t0 = float(np.median(ed[req & (ed > 0)])) if (req & (ed > 0)).any() else 35.0
    bands = AF.fused_bands(g, tis, mid, D, egl_s, t0)
    band_um = int(bands.sum() * GRID)
    lens_ = np.bincount(piece) * STEP
    piece_um = int(lens_.sum() - lens_.max() + 2000 * (len(lens_) - 1))
    score = int(tot + err["hole"].sum() * STEP + band_um + piece_um)
    return dict(refs=refs, cut=cut, mid=mid, g=g, wrep=wrep, Q=Q, n=n, piece=piece, X=X, valid=valid, L=L, cs=cs, req=req,
                err=err, ed=ed, holes=holes, bands=bands, band_um=band_um, piece_um=piece_um, t0=t0, score=score)


def repair_loop(id_, ctx, mid, rounds=ROUNDS):
    """allen_flatten.flatten_one's find-repair-repeat on the walk's labels (no refinement)."""
    tis, D, egl_s = ctx["tis"], ctx["D"], ctx["egl_s"]
    P = one_pass(id_, ctx, mid)
    first = {k: int(v.sum() * STEP) for k, v in P["err"].items()}
    best, hist, log = P, [P["score"]], []
    for rnd in range(rounds):
        if P["score"] == 0:
            break
        E = P["err"]
        lb_, k_ = ndi.label(E["loop"])
        lruns = [(int(np.flatnonzero(lb_ == j)[0]), int(np.flatnonzero(lb_ == j)[-1])) for j in range(1, k_ + 1)]
        m_l, rep_l = AF.egl_loops(P["Q"], P["X"], P["valid"], P["L"], P["cs"], P["mid"], tis, P["g"], runs=lruns) if lruns else (P["mid"], [])
        add, rep_e = AF.fused_cuts(P["Q"], P["X"], P["valid"], P["L"], E["egl"], P["ed"], P["g"], tis)
        reps = {}
        if rep_l:
            reps["loops"] = (m_l, int(E["loop"].sum() * STEP))
        if add.any():
            reps["EGL cuts"] = (P["mid"] | add, int(E["egl"].sum() * STEP))
        if P["holes"].any():
            reps["closed patches"] = (P["mid"] | P["holes"], int(E["hole"].sum() * STEP))
        if P["bands"].any():
            m_b, _ = AF.band_cuts(P["bands"], P["g"], tis, P["mid"])
            reps["fused bands"] = (m_b, P["band_um"])
        if not reps:
            break

        def fin(m_):
            m_ = AF.tidy_cuts(m_, tis, P["g"])
            m_, _ = AF.nissl_pia(m_, P["g"], tis, D, egl_s)
            return m_
        tries = []
        if len(reps) > 1:
            allm = reps["loops"][0].copy() if "loops" in reps else P["mid"].copy()
            for k2, (m2, _) in reps.items():
                if k2 != "loops":
                    allm |= m2
            tries.append(("all: " + ", ".join(reps), fin(allm)))
        for k2, (m2, _) in sorted(reps.items(), key=lambda kv: -kv[1][1]):
            tries.append((k2, fin(m2) if k2 != "loops" else m2))
        got = []
        for name, m_ in tries:
            try:
                P1 = one_pass(id_, ctx, m_)
            except Exception as e:                              # a repair the walk cannot take: skipped
                log.append(dict(round=rnd, failed=name, error=repr(e)[:120]))
                continue
            got.append((P1["score"], name, P1))
            if P1["score"] < P["score"]:
                break
        if not got:
            break
        sc_, name, P1 = min(got, key=lambda t: t[0])
        log.append(dict(round=rnd, took=name, score=sc_))
        P = P1
        hist.append(sc_)
        if sc_ < best["score"]:
            best = P1
    return best, first, hist, log


# ------------------------------------------------------------------------------------------------------ strips
def raw_strips(id_, X, valid, gshape):
    """the raw EdU (page 0), second (page 1) and DAPI (page 2) pages sampled on the columns, 2 um apart (smoothed 1 um),
    and the grid -> raw scale (the network grid is corner-aligned with the raw image, seg_new.channels)."""
    import seg_edu as SE
    meta = {s["id"]: s for s in SE.sections()}
    raw = tifffile.imread(meta[id_]["path"])
    H, W = raw.shape[1:]
    sy, sx = (H - 1) / (gshape[0] - 1), (W - 1) / (gshape[1] - 1)
    N, Dn = valid.shape
    pts = np.stack([X[..., 0].ravel() * sy, X[..., 1].ravel() * sx])
    out = {}
    for k, p in (("edu", 0), ("second", 1), ("dapi", 2)):
        a = ndi.gaussian_filter(raw[p].astype(np.float32), 1.0 / SE.PX)
        out[k] = np.where(valid, ndi.map_coordinates(a, pts, order=1, mode="nearest").reshape(N, Dn), 0).astype(np.float32)
        del a
    return out, (sy, sx)


def edu_on_strip(id_, X, valid, gshape):
    """EdU+ nuclei (seg_edu peaks above the section's threshold) on the strip: the nearest column sample within 4 um.
    Returns (i, k, height) for each nucleus placed, and the count of those placed / all."""
    from scipy.spatial import cKDTree
    Z = np.load(EDU / f"{id_}.npz")
    h, pk_um, T = Z["pk_h"], Z["pk_um"].astype(np.float64), float(Z["T"])
    pos = h > T
    e1_shape = Z["pos_area"].shape                    # pos_area is on the network grid; the peaks are on the 1 um grid
    # the 1 um grid (seg_edu.build: ndi.zoom(raw, PX)) and the network grid are both corner-aligned with the raw image
    import seg_edu as SE
    meta = {s["id"]: s for s in SE.sections()}
    with tifffile.TiffFile(meta[id_]["path"]) as tf:
        H, W = tf.pages[0].shape
    h1, w1 = int(round(H * SE.PX)), int(round(W * SE.PX))
    gy = pk_um[pos, 0] * (gshape[0] - 1) / (h1 - 1)
    gx = pk_um[pos, 1] * (gshape[1] - 1) / (w1 - 1)
    ii, kk = np.nonzero(valid)
    tree = cKDTree(X[ii, kk])
    d, j = tree.query(np.c_[gy, gx], distance_upper_bound=4.0 / GRID)
    ok = np.isfinite(d)
    return np.c_[ii[j[ok]], kk[j[ok]]].astype(np.int32), h[pos][ok].astype(np.float32), int(ok.sum()), int(pos.sum())


# ------------------------------------------------------------------------------------------------------ one section
def flatten_core(id_):
    """grids, cuts, the repair loop and the line's numbers for one section: (the summary row, the pass kept). Also used
    by h3k27_flatten (the H3K27me3 slides), which adds its own strips."""
    g, tis, D, egl_s, Pr, slit, out_um2 = grids(id_)
    ctx = dict(g=g, tis=tis, D=D, egl_s=egl_s)
    mid, crep = cuts(g, tis, D, egl_s, slit)
    crep["outer_ml_um2"] = out_um2
    P, first, hist, log = repair_loop(id_, ctx, mid)
    Q, n, piece, X, valid, L, cs, req = P["Q"], P["n"], P["piece"], P["X"], P["valid"], P["L"], P["cs"], P["req"]
    N, Dn = valid.shape
    per = AF.perimeter(Q, piece, P["mid"], P["cut"])
    ok = (F.coverage(L, valid, FPRM) & ~cs) | req
    il = F.igl_line(L, valid, ok, FPRM)
    has, _ = AF.egl_top(L, valid, AF.egl_lead(L, valid))
    res = dict(id=id_, length_mm=round(N * STEP / 1000, 2), cut_surface_mm=round(float(cs.sum() * STEP / 1000), 2),
               start=P["wrep"]["start"].get("kind"), **per, **crep, peak_cuts=P["wrep"]["peak_cuts"], tip_cuts=P["wrep"]["tip_cuts"],
               err_um_first=hist[0], err_um_final=P["score"], rounds=len(hist) - 1, repair_log=log,
               **{f"err_{k}_um_first": v for k, v in first.items()}, **{f"err_{k}_um_final": int(v.sum() * STEP) for k, v in P["err"].items()},
               band_um=P["band_um"], piece_um=P["piece_um"], egl_um_med=round(P["t0"], 1),
               egl_continuous=round(float(has[req].mean()), 4) if req.any() else 1.0,
               igl_present=round(il["stats"]["igl_present_um"] / max(il["stats"]["covered_um"], 1), 3),
               no_ml_um=il["stats"]["no_ml_um"], short_columns_um=il["stats"]["short_columns_um"])
    return res, P


def flatten_one(id_, save=True):
    t0 = time.time()
    res, P = flatten_core(id_)
    Q, n, piece, X, valid, L, cs, req = P["Q"], P["n"], P["piece"], P["X"], P["valid"], P["L"], P["cs"], P["req"]
    if save:
        g = P["g"]
        S, scale = raw_strips(id_, X, valid, g.shape)
        pk, pk_h, n_placed, n_pos = edu_on_strip(id_, X, valid, g.shape)
        res.update(edu_pos=n_pos, edu_on_strip=n_placed)
        OUT.mkdir(parents=True, exist_ok=True)
        np.savez_compressed(OUT / f"{id_}.npz", Q=Q.astype(np.float32), n=n.astype(np.float32), piece=piece, X=X.astype(np.float32),
                            valid=valid, ok=req, cs=cs, L=L, g=P["g"], mid=P["mid"], cut=P["cut"], holes=P["holes"], bands=P["bands"],
                            **{f"err_{k}": v for k, v in P["err"].items()}, ed=P["ed"].astype(np.float32),
                            **{f"S_{k}": v.astype(np.float16) for k, v in S.items()}, pk=pk, pk_h=pk_h, scale=np.array(scale))
    res["seconds"] = round(time.time() - t0, 1)
    print(json.dumps({k: v for k, v in res.items() if k != "repair_log"}), flush=True)
    return res


def ids():
    return [m["id"] for m in json.loads((EDU / "meta.json").read_text())]


def run(which=None, procs=6):
    from multiprocessing import Pool
    todo = which or ids()
    for id_ in todo:                                           # the network on the GPU, one at a time
        prob(id_)
    with Pool(min(procs, len(todo))) as pool:
        rows = pool.map(flatten_one, todo, chunksize=1)
    if not which:
        pd.DataFrame([{k: (json.dumps(v) if isinstance(v, (list, dict)) else v) for k, v in r.items()} for r in rows]).to_csv(OUT / "summary.csv", index=False)
    return rows


if __name__ == "__main__":
    run(sys.argv[1:] or None)
