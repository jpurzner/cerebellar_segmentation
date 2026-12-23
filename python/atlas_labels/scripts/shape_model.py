"""
Crude parametric model of a P7 cerebellum section (2026-11-27), built on the shape corpus (shape_corpus.py).

A section = an outer envelope (smooth hull) + fissures (lines running in from the envelope) + two layer depths.
Every tissue cell gets its depth below the folded surface (the pial part of the envelope plus both walls of every
fissure); EGL < e1, ML < e2, core (IGL + white matter) deeper. The base (cut surface, no EGL) is not a surface.
White matter is not placed by geometry: at P7 it is a thin ribbon and only 34-54 % of the cells on the core's own
midline are white matter in our labels, so the IGL / white-matter split is left to the stain.

    python3 scripts/shape_model.py capacity [ids]     # how much of each section's labels the model reproduces

Variants scored against the real labels (EGL 2, ML 3, core = IGL 4 + WM 5 + deep 7):
  line      the real EGL line as the surface (ceiling of "layers at fixed depth below the surface")
  paths     envelope + traced fissure paths (all fissures)
  arcs      envelope + every fissure as an arc: mouth angle, chord, tilt, bend (4 numbers each) + open width
  arcs_top  envelope + top-level fissures only, as arcs
  none      envelope alone (depth from the outline: what fails on fused fissures)
e1, e2 are fitted per section and variant (optimal monotone thresholds on depth).
"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from skimage.draw import line as draw_line

sys.path.insert(0, str(Path(__file__).parent))
import shape_corpus as SC  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/shape_model"
CORPUS = OUT / "corpus"
GRID = SC.GRID
CLS = (2, 3, 4)                              # EGL, ML, core
NAMES = ("egl", "ml", "core")
_ROWS = None


def rows():
    global _ROWS
    if _ROWS is None:
        _ROWS = {r["id"]: r for r in json.loads((CORPUS / "corpus.json").read_text())}
    return _ROWS


def load(sid):
    z = dict(np.load(CORPUS / f"{sid}.npz"))
    info = rows()[sid]
    paths = [z[f"fis{j}"] for j in range(len(info["fissures"]))]
    return info, z, paths


def truth3(lab):
    t = np.zeros_like(lab)
    t[lab == 2] = 2
    t[lab == 3] = 3
    t[np.isin(lab, (4, 5, 7))] = 4
    return t


# ------------------------------------------------------------------------------------------------------ drawing
def raster_polyline(P, shape, m=None):
    m = np.zeros(shape, bool) if m is None else m
    P = np.round(np.asarray(P, float)).astype(int)
    if len(P) == 0:
        return m
    P[:, 0] = np.clip(P[:, 0], 0, shape[0] - 1)
    P[:, 1] = np.clip(P[:, 1], 0, shape[1] - 1)
    for a, b in zip(P[:-1], P[1:]):
        rr, cc = draw_line(a[0], a[1], b[0], b[1])
        m[rr, cc] = True
    m[P[-1, 0], P[-1, 1]] = True
    return m


def rot(v, deg):
    """rotate a (row, col) vector so that the corpus tilt convention atan2(v x w, v . w), x = v0 w1 - v1 w0, gives deg."""
    th = np.deg2rad(deg)
    c, s = np.cos(th), np.sin(th)
    return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1]])


def arc(M, chord_um, tilt_deg, bend, nin, n=24):
    """fissure as an arc from the mouth M: direction = inward normal nin turned by tilt, length chord, sagitta
    bend x chord (parabolic), sampled at n points (cells)."""
    ch = rot(nin, tilt_deg)
    L = chord_um / GRID
    p = np.array([ch[1], -ch[0]])
    t = np.linspace(0, 1, n)[:, None]
    return M + t * ch * L + (bend * L * 4 * t * (1 - t)) * p


def envelope_normal(E, npial, env, M):
    pial = E[:max(npial, 2)]
    k = int(np.argmin(np.linalg.norm(pial - M, axis=1)))
    a0, a1 = pial[max(k - 8, 0)], pial[min(k + 8, len(pial) - 1)]
    tng = (a1 - a0) / (np.linalg.norm(a1 - a0) + 1e-9)
    nin = np.array([tng[1], -tng[0]])
    q = np.round(pial[k] + 4 * nin).astype(int)
    q = np.clip(q, 0, np.array(env.shape) - 1)
    if not env[q[0], q[1]]:
        nin = -nin
    return nin


def surface_seeds(env, E, npial, paths, widths=None):
    """seed mask of the folded surface: outside cells along the envelope's pial arc, the fissure lines and their open
    gaps (tapered from the mouth width to 0 at the base). Returns seeds, gap."""
    shape = env.shape
    pial = raster_polyline(E[:max(npial, 2)], shape)
    seeds = ndi.binary_dilation(pial, iterations=2) & ~env
    lines = np.zeros(shape, bool)
    for P in paths:
        raster_polyline(P, shape, lines)
    gap = np.zeros(shape, bool)
    if widths is not None:
        for P, w in zip(paths, widths):
            if w is None or len(w) == 0 or np.max(w) <= 0:
                continue
            m = raster_polyline(P, shape)
            dd, ind = ndi.distance_transform_edt(~m, return_indices=True)
            prof = np.zeros(shape, np.float32)
            Pi = np.clip(np.round(P).astype(int), 0, np.array(shape) - 1)
            prof[Pi[:, 0], Pi[:, 1]] = np.interp(np.linspace(0, 1, len(Pi)), np.linspace(0, 1, len(w)), w) / 2.0 / GRID
            gap |= (dd <= prof[ind[0], ind[1]]) & env
    return seeds | lines | gap, gap


def depth_map(seeds):
    return ndi.distance_transform_edt(~seeds) * GRID


# ------------------------------------------------------------------------------------------------------ fitting
def fit_thresholds(d, t, valid, bin_um=2.0, dmax=800.0):
    """optimal monotone thresholds e1 < e2 on depth d for the ordinal classes EGL < ML < core."""
    nb = int(dmax / bin_um) + 1
    b = np.clip((d[valid] / bin_um).astype(int), 0, nb - 1)
    tv = t[valid]
    H = np.stack([np.bincount(b[tv == c], minlength=nb) for c in CLS]).astype(float)
    C = np.c_[np.zeros(3), np.cumsum(H, axis=1)]
    best = None
    for i in range(nb + 1):
        j = np.arange(i, nb + 1)
        v = C[0, i] + (C[1, j] - C[1, i]) + (C[2, nb] - C[2, j])
        k = int(np.argmax(v))
        if best is None or v[k] > best[0]:
            best = (v[k], i, j[k])
    return best[1] * bin_um, best[2] * bin_um


def labels3(d, tissue, e1, e2):
    L = np.zeros(d.shape, np.uint8)
    L[tissue] = 4
    L[tissue & (d < e2)] = 3
    L[tissue & (d < e1)] = 2
    return L


def score(L, t):
    v = t > 0
    out = dict(acc=float(np.mean(L[v] == t[v])))
    for c, nm in zip(CLS, NAMES):
        a, b = L == c, t == c
        out[nm] = float(2 * (a & b).sum() / max(a.sum() + b.sum(), 1))
    out["mean_dice"] = float(np.mean([out[k] for k in NAMES]))
    tm, tt = L > 0, t > 0
    out["tissue"] = float(2 * (tm & tt).sum() / max(tm.sum() + tt.sum(), 1))
    a, b = L == 2, t == 2
    if a.any() and b.any():                       # EGL placement error: mean distance between the two EGLs (um)
        da = ndi.distance_transform_edt(~b)[a].mean() * GRID
        db = ndi.distance_transform_edt(~a)[b].mean() * GRID
        out["egl_dist_um"] = float(0.5 * (da + db))
    return out


def run(seeds, tissue, t, th=None):
    d = depth_map(seeds)
    if th is None:
        th = fit_thresholds(d, t, (t > 0) & tissue)
    L = labels3(d, tissue, *th)
    s = score(L, t)
    s["e1"], s["e2"] = round(th[0], 1), round(th[1], 1)
    return s, L, d


def line_seeds(lab, Q, cs):
    seeds = np.zeros(lab.shape, bool)
    k = 0
    while k < len(Q):
        if cs[k]:
            k += 1
            continue
        j = k
        while j < len(Q) and not cs[j]:
            j += 1
        if j - k > 1:
            raster_polyline(Q[k:j], lab.shape, seeds)
        k = j
    near_cs = ndi.binary_dilation(raster_polyline(Q[cs], lab.shape), iterations=6) if cs.any() else np.zeros(lab.shape, bool)
    return seeds | ((lab == 0) & ~near_cs)


def gap_widths(lab, mid, paths):
    """open width along each traced path (2 x distance to tissue where the path runs through background)."""
    dbg = ndi.distance_transform_edt(lab == 0) * GRID
    out = []
    for P in paths:
        Pi = np.clip(np.round(P).astype(int), 0, np.array(lab.shape) - 1)
        bg = (lab[Pi[:, 0], Pi[:, 1]] == 0) & ~mid[Pi[:, 0], Pi[:, 1]]
        w = np.where(bg, 2 * dbg[Pi[:, 0], Pi[:, 1]], 0.0)
        out.append(ndi.uniform_filter1d(w, 5) if len(w) > 5 else w)
    return out


def fissure_arcs(info, z, which=None):
    E, npial, env = z["E"], int(z["npial"]), z["env"]
    out = []
    for j, f in enumerate(info["fissures"]):
        if which is not None and j not in which:
            continue
        M = np.array(f["mouth"], float)
        if f["parent"] < 0:
            out.append(arc(M, f["chord_um"], f["tilt_deg"], f["bend"], envelope_normal(E, npial, env, M)))
        else:                                             # opens on a parent's wall: straight along its own chord
            P = z[f"fis{j}"]
            ch = P[-1] - P[0]
            out.append(arc(M, f["chord_um"], 0.0, f["bend"], ch / (np.linalg.norm(ch) + 1e-9)))
    return out


def capacity_one(sid):
    info, z, paths = load(sid)
    lab, env, E, npial = z["lab"], z["env"], z["E"], int(z["npial"])
    t = truth3(lab)
    res = dict(id=sid, source=info["source"], offset_um=info["offset_um"], genotype=info["genotype"],
               n_fis=info["n_fis"], n_top=info["n_fis_top"])
    res["line"] = run(line_seeds(lab, z["Q"], z["cs"]), lab > 0, t)[0]
    W = gap_widths(lab, z["mid"], paths)
    top = [i for i, f in enumerate(info["fissures"]) if f["parent"] < 0]
    arcs_all = fissure_arcs(info, z)
    wmouth = [np.array([w.max() if len(w) else 0.0, 0.0]) for w in W]   # crude gap: mouth width tapering to 0
    for name, P, ww in (("paths", paths, W), ("arcs", arcs_all, wmouth),
                        ("arcs_top", [arcs_all[i] for i in top], [wmouth[i] for i in top]), ("none", [], [])):
        sd, gap = surface_seeds(env, E, npial, P, ww)
        res[name] = run(sd, env & ~gap, t)[0]
    dev = []
    for P, A in zip(paths, arcs_all):
        if len(P) > 2:
            dd = np.min(np.linalg.norm(P[:, None, :] - A[None, :, :], axis=2), axis=1)
            dev.append(float(dd.mean() * GRID))
    res["arc_dev_um"] = float(np.median(dev)) if dev else None
    return res


VARIANTS = ("line", "paths", "arcs", "arcs_top", "none")


def summary(res):
    for src in ("Allen P7", "IF 20x", "IF 10x"):
        rr = [r for r in res if r["source"] == src]
        if not rr:
            continue
        dv = [r["arc_dev_um"] for r in rr if r["arc_dev_um"] is not None]
        print(f"{src} (n={len(rr)}), medians; arc vs traced path {np.median(dv):.1f} um")
        for v in VARIANTS:
            m = {k: np.median([r[v][k] for r in rr if k in r[v]]) for k in
                 ("acc", "egl", "ml", "core", "mean_dice", "tissue", "egl_dist_um", "e1", "e2")}
            print(f"  {v:9s} " + " ".join(f"{k} {m[k]:.3f}" if m[k] < 10 else f"{k} {m[k]:.0f}" for k in m))


def capacity(ids=None, procs=8):
    ids = ids or list(rows())
    with Pool(procs) as p:
        res = p.map(capacity_one, ids)
    if len(ids) > 50:
        (OUT / "capacity.json").write_text(json.dumps(res, indent=0))
    summary(res)
    return res


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "capacity"
    if cmd == "capacity":
        capacity(sys.argv[2:] or None)
