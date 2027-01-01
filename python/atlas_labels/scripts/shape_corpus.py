"""
Shape corpus: every Allen P7 Nissl section (allen_flatten v10) and every IF section (flat_fix v9 on flatten v11),
in one frame, described by a few crude structures (2026-11-27; the user: "use our combined corpus to try and
understand the overall shape of the cerebellum and see if we can use some crude base structures which could be
parameterized to estimate the shape of the cerebellum so we can segment worse data").

    python3 scripts/shape_corpus.py            # all sections -> outputs/shape_model/corpus/

Frame: anterior left, dorsal up, 4 um per cell (true um). Allen 3.96 um/px is resampled; IF 20x is 4 um;
IF 10x was built at 0.65 um/px, so its "4 um" cell is 4 x 1.0239 / 0.65 = 6.30 um. IF sections are rotated into the
atlas orientation by the white-matter library's orientation search (s3_2 overridden by the user's review).
Codes (common): 0 bg, 1 tissue unassigned, 2 EGL, 3 ML, 4 IGL, 5 WM, 6 anomaly, 7 deep region (DCN + deep WM).

Structures measured per section
  envelope   the smooth outer hull: the tissue with its fissures filled (inside the EGL line), closed with a
             120 um disk. Its boundary splits into the pial arc and the base (where the line runs on the cut
             surface, no EGL). u = arclength along the pial arc, 0 at the anterior base corner, 1 at the posterior.
  fissures   the EGL line (outer face of the EGL, clockwise from the lower left) dips below the envelope at every
             fissure. Peaks of that depth with prominence >= 40 um are fissure bases. Each fissure: mouth (u on
             the envelope), depth, the midline path (depth-matched midpoints of its two walls), tilt against the
             envelope normal, bend, open or fused, and its parent if it opens on another fissure's wall.
  layers     EGL / ML / IGL thickness per column of the flattened strip (2 um steps along the line).
"""
import json
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage as ndi
from scipy import signal
from skimage import measure, morphology

sys.path.insert(0, str(Path(__file__).parent))

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/shape_model/corpus"
GRID = 4.0
STEP = 2.0                                  # line sample spacing, um (built units)
ALLEN = ROOT / "outputs/allen_flatten"
IF_LAB = ROOT / "outputs/flat_fix/final"
IF_LINE = ROOT / "outputs/flatten_v11"
IF_COL = ROOT / "outputs/flat_fix"
LIB = ROOT / "outputs/wm_library"
PX_ALLEN = 3.96
PX_10X_TRUE, PX_10X_BUILT = 1.0239, 0.65
IF_SECTIONS = ["s1_2", "s1_4", "s1_5", "s2_2", "s2_4", "s2_5", "s3_2", "s3_5", "s4_A", "s4_C", "s4_F", "s5_A",
               "s5_B", "s5_C", "s5_E", "s5_F", "s5_G", "s6_C", "s6_G"]
ALLEN_TO_COMMON = {0: 0, 3: 2, 5: 3, 4: 4, 6: 5, 8: 7, 1: 1}
PRM = dict(env_close_um=120.0, fis_prom_um=40.0, fis_min_um=50.0, fis_smooth=5, mouth_um=20.0, cs_egl_um=40.0,
           cs_min_um=200.0, cs_gap_um=100.0, path_levels=24, fis_min_own_um=40.0)


# ------------------------------------------------------------------------------------------------------ loading
def if_long(short):
    return {"s1_2": "2018_05_22_s1_2_p27-0021", "s1_4": "2018_05_22_s1_4_p27-0020", "s1_5": "2018_05_22_s1_5_p27-0018",
            "s2_2": "2018_05_22_s2_2_p27", "s2_4": "2018_05_22_s2_4_p27-0024", "s2_5": "2018_05_22_s2_5_p27-0026",
            "s3_2": "2018_05_22_s3_2_p27-0001", "s3_5": "2018_05_22_s3_5_p27-0006"}.get(short, short + "_p27")


def if_orientation(short):
    lib = json.loads((LIB / "library.json").read_text())
    cur = json.loads((LIB / "curation.json").read_text())
    key = "if_" + if_long(short)
    if key in cur.get("orientation_overrides", {}):
        o = cur["orientation_overrides"][key]
        return int(o["rot_deg"]), bool(o["mirror"])
    e = next(e for e in lib["entries"] if e["id"] == key)
    return int(e["orientation"]["rot_deg"]), bool(e["orientation"]["mirror"])


def frame_matrix(rot_deg, mirror, zoom):
    """linear map (row, col) -> (row, col) from the input grid into the atlas frame, as wm_library.rotate_to_atlas
    (which maps output -> input by A = M R^T), scaled by zoom = input cell / output cell."""
    th = np.deg2rad(rot_deg)
    c, s = np.cos(th), np.sin(th)
    R = np.array([[c, -s], [s, c]])
    M = np.diag([1.0, -1.0]) if mirror else np.eye(2)
    A = M @ R.T
    return np.linalg.inv(A) * zoom


def to_frame(lab, Fm, pts=(), masks=(), pad=12):
    """apply the linear map Fm (about the image centre) to a label image (nearest), extra bool masks, and point sets;
    crop to the tissue box + pad. Returns lab, masks, pts in the new frame."""
    H, W = lab.shape
    cin = np.array([H, W]) / 2.0
    corners = np.array([[0, 0], [0, W], [H, 0], [H, W]], float) - cin
    oc = corners @ Fm.T
    lo, hi = oc.min(0), oc.max(0)
    shp = np.ceil(hi - lo).astype(int) + 2
    Finv = np.linalg.inv(Fm)
    off = cin - Finv @ (-lo)                     # out coords o -> in = Finv (o + lo) + cin

    def img(a, order):
        return ndi.affine_transform(a, Finv, offset=off, output_shape=tuple(shp), order=order, mode="constant", cval=0)

    L = img(lab, 0)
    Ms = [img(m.astype(np.uint8), 0).astype(bool) for m in masks]
    P = [(np.asarray(p, float) - cin) @ Fm.T - lo for p in pts]
    rows, cols = np.nonzero(L > 0)
    r0, r1 = max(rows.min() - pad, 0), min(rows.max() + pad + 1, L.shape[0])
    c0, c1 = max(cols.min() - pad, 0), min(cols.max() + pad + 1, L.shape[1])
    return L[r0:r1, c0:c1], [m[r0:r1, c0:c1] for m in Ms], [p - np.array([r0, c0]) for p in P]


def load_allen(sec):
    import csv
    lab = tifffile.imread(ALLEN / f"sec{sec}_labels.tif")
    z = np.load(ALLEN / f"sec{sec}.npz", allow_pickle=True)
    com = np.zeros_like(lab)
    for a, b in ALLEN_TO_COMMON.items():
        com[lab == a] = b
    row = next(r for r in csv.DictReader(open(ALLEN / "summary.csv")) if int(r["sec"]) == sec)
    zoom = PX_ALLEN / GRID
    Fm = frame_matrix(0, False, zoom)
    L, (mid, cut), (Q, Qn) = to_frame(com, Fm, pts=(z["Q"], z["Q"] + z["n"]), masks=(z["mid"], z["cut"]))
    n = Qn - Q
    n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-9
    col = dict(L=z["L_new"], valid=z["valid"])
    return dict(id=f"A{sec}", source="Allen P7", sec=sec, offset_um=float(row["offset_um"]), genotype="WT",
                imaging="Allen", px_cell=PX_ALLEN, lab=L, mid=mid, cut=cut, Q=Q, n=n, piece=z["piece"], cs=z["cs"],
                cols=col)


def load_if(short):
    import quant_layers as QL
    lab = tifffile.imread(IF_LAB / f"{short}_labels.tif")
    z = np.load(IF_LINE / f"{short}.npz", allow_pickle=True)
    c = np.load(IF_COL / f"{short}.npz", allow_pickle=True)
    rot, mir = if_orientation(short)
    mag = "20x" if short[:2] in ("s1", "s2", "s3") else "10x"
    px_cell = GRID if mag == "20x" else GRID * PX_10X_TRUE / PX_10X_BUILT
    Fm = frame_matrix(rot, mir, px_cell / GRID)
    L, (mid, cut), (Q, Qn) = to_frame(lab, Fm, pts=(z["Q"], z["Q"] + z["n"]), masks=(z["mid"], z["cut"]))
    n = Qn - Q
    n /= np.linalg.norm(n, axis=1, keepdims=True) + 1e-9
    animal, g, _ = QL.genotype(short)
    col = dict(L=c["L_new"], valid=z["valid"])
    return dict(id=short, source=f"IF {mag}", sec=-1, offset_um=np.nan, genotype=g, animal=animal, imaging=mag,
                px_cell=px_cell, lab=L, mid=mid, cut=cut, Q=Q, n=n, piece=z["piece"], cs=None, cols=col,
                rot=rot, mirror=mir)


# ---------------------------------------------------------------------------------------------------- measuring
def runs_circ(m):
    nn = len(m)
    if m.all():
        return [(0, nn)]
    if not m.any():
        return []
    k0 = int(np.argmin(m))
    mm = np.roll(m, -k0)
    out, i = [], 0
    while i < nn:
        if mm[i]:
            j = i
            while j < nn and mm[j]:
                j += 1
            out.append(((i + k0) % nn, j - i))
            i = j
        else:
            i += 1
    return out


def ray_has(Q, n, lab, codes, um, cell=GRID):
    """True where a label in codes lies within um along the inward normal (n points into the tissue)."""
    hit = np.zeros(len(Q), bool)
    for t in np.arange(0, um + 1e-6, cell / 2):
        p = np.round(Q + n * (t / cell)).astype(int)
        p[:, 0] = np.clip(p[:, 0], 0, lab.shape[0] - 1)
        p[:, 1] = np.clip(p[:, 1], 0, lab.shape[1] - 1)
        hit |= np.isin(lab[p[:, 0], p[:, 1]], codes)
    return hit


def cut_surface_if(Q, n, lab, step_um):
    """line points with no EGL within 40 um inside, runs >= 200 um (gaps <= 100 um closed)."""
    cs = ~ray_has(Q, n, lab, (2,), PRM["cs_egl_um"])
    g, mn = int(PRM["cs_gap_um"] / step_um), int(PRM["cs_min_um"] / step_um)
    for a, L in runs_circ(~cs):
        if L <= g:
            cs[(a + np.arange(L)) % len(cs)] = True
    out = np.zeros_like(cs)
    for a, L in runs_circ(cs):
        if L >= mn:
            out[(a + np.arange(L)) % len(cs)] = True
    return out


def poly_mask(P, shape):
    from skimage.draw import polygon
    m = np.zeros(shape, bool)
    rr, cc = polygon(P[:, 0], P[:, 1], shape)
    m[rr, cc] = True
    return m


def envelope(lab, Q):
    """tissue + everything inside the EGL line, holes filled, closed with a disk; largest component."""
    inside = poly_mask(Q, lab.shape)
    body = ndi.binary_fill_holes((lab > 0) | inside)
    r = int(round(PRM["env_close_um"] / GRID))
    pad = r + 2
    b = np.pad(body, pad)
    b = ndi.binary_closing(b, morphology.disk(r))[pad:-pad, pad:-pad]
    b = ndi.binary_fill_holes(b)
    l, k = ndi.label(b)
    if k > 1:
        b = l == (np.argmax(np.bincount(l.ravel())[1:]) + 1)
    return b


def contour_cw(mask):
    """the mask's outer boundary, clockwise as shown (row down, col right), resampled every 4 um."""
    cs = measure.find_contours(np.pad(mask, 1).astype(float), 0.5)
    C = max(cs, key=len) - 1
    y, x = C[:, 0], C[:, 1]
    area = 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)      # >0: clockwise as shown (y down)
    if area < 0:
        C = C[::-1]
    d = np.r_[0, np.cumsum(np.linalg.norm(np.diff(C, axis=0), axis=1))]
    t = np.arange(0, d[-1], 1.0)
    return np.c_[np.interp(t, d, C[:, 0]), np.interp(t, d, C[:, 1])]


def fissure_paths(lab, cut, env, Q, order, y, pk, pr, pial, sP, tP, cen):
    """each fissure base (a peak of the line's depth below the envelope) traced back to the surface by the cheapest
    path through the fissure space: background and cuts cost 1, EGL 3, unassigned 10, ML 30, IGL / WM / deep 100.
    Deepest first; a shallower fissure whose path meets an earlier one opens on that fissure (parent)."""
    from skimage.graph import MCP_Geometric
    cost = np.full(lab.shape, 100.0)
    cost[lab == 0] = 1.0
    cost[lab == 2] = 3.0
    cost[lab == 1] = 10.0
    cost[lab == 3] = 30.0
    cost[cut] = 1.0
    out = ~env
    m = MCP_Geometric(cost)
    m.find_costs(list(zip(*np.nonzero(out))))
    owner = np.full(lab.shape, -1, int)
    idx = np.argsort(-y[pk])
    fis = [None] * len(pk)
    for j in idx:
        p = pk[j]
        B = Q[order[p]]
        b = tuple(np.clip(np.round(B).astype(int), 0, np.array(lab.shape) - 1))
        tr = np.array(m.traceback(b))[::-1]                     # traceback runs source -> b; reversed: base -> outside
        parent, cutk = -1, len(tr)
        for k_, (r_, c_) in enumerate(tr):
            if not env[r_, c_]:
                cutk = k_
                break
            if k_ > 2 and owner[r_, c_] >= 0:
                parent, cutk = int(owner[r_, c_]), k_ + 1
                break
        path = tr[:cutk][::-1].astype(np.float32)               # mouth -> base
        if len(path) < 2:
            path = np.vstack([B, B]).astype(np.float32)
        for r_, c_ in path.astype(int):
            owner[max(r_ - 1, 0):r_ + 2, max(c_ - 1, 0):c_ + 2] = np.where(
                owner[max(r_ - 1, 0):r_ + 2, max(c_ - 1, 0):c_ + 2] < 0, j, owner[max(r_ - 1, 0):r_ + 2, max(c_ - 1, 0):c_ + 2])
        M = path[0]
        seg = float(np.linalg.norm(np.diff(path, axis=0), axis=1).sum() * GRID)
        chord = path[-1] - M
        cl = float(np.linalg.norm(chord)) + 1e-9
        ch = chord / cl
        dm, km = tP.query(M)
        u = float(sP[km] / sP[-1]) if len(sP) > 1 and sP[-1] > 0 else np.nan
        v = M - cen
        theta = float(np.degrees(np.arctan2(-v[1], v[0])) % 360)          # 0 ventral, 90 anterior, 180 dorsal, 270 posterior
        a0, a1 = pial[max(km - 8, 0)], pial[min(km + 8, len(pial) - 1)]
        tng = (a1 - a0) / (np.linalg.norm(a1 - a0) + 1e-9)
        nin = np.array([tng[1], -tng[0]])
        if np.dot(nin, ch) < 0:
            nin = -nin
        tilt = float(np.degrees(np.arctan2(nin[0] * ch[1] - nin[1] * ch[0], np.dot(nin, ch))))
        rel = path - M
        dev = rel[:, 0] * ch[1] - rel[:, 1] * ch[0]
        bend = float(dev[np.argmax(np.abs(dev))] / cl)
        pi_ = path.astype(int)
        open_frac = float(np.mean((lab[pi_[:, 0], pi_[:, 1]] == 0) & ~cut[pi_[:, 0], pi_[:, 1]]))
        fis[j] = dict(i_base=int(order[p]), depth_env_um=round(float(y[p]), 1), prom_um=round(float(pr["prominences"][list(pk).index(p)]), 1),
                      depth_um=round(seg, 1), chord_um=round(cl * GRID, 1), u=round(u, 4), theta=round(theta, 1),
                      mouth=[round(float(M[0]), 1), round(float(M[1]), 1)], base=[round(float(B[0]), 1), round(float(B[1]), 1)],
                      mouth_env_um=round(float(dm * GRID), 1), tilt_deg=round(tilt, 1), bend=round(bend, 3),
                      open_frac=round(open_frac, 2), parent=parent, path=path)
    return fis


def measure_section(S):
    lab, Q, n = S["lab"], S["Q"], S["n"]
    step_cells = np.median(np.linalg.norm(np.diff(Q, axis=0), axis=1))
    step_um = float(step_cells * GRID)
    env = envelope(lab, Q)
    E = contour_cw(env)                                                   # 1 cell (4 um) spacing
    d_in = ndi.distance_transform_edt(env) * GRID
    qi = np.clip(np.round(Q).astype(int), 0, np.array(lab.shape) - 1)
    dq = d_in[qi[:, 0], qi[:, 1]]
    cs = S["cs"] if S["cs"] is not None else cut_surface_if(Q, n, lab, step_um)
    # ---- base: envelope points whose nearest line point is on the cut surface
    from scipy.spatial import cKDTree
    tq = cKDTree(Q)
    dE, jE = tq.query(E)
    baseE = cs[jE] & (dE * GRID < 60)
    # close small gaps, keep the longest run as the base
    g = int(100 / GRID)
    for a, L in runs_circ(~baseE):
        if L <= g:
            baseE[(a + np.arange(L)) % len(E)] = True
    rr = sorted(runs_circ(baseE), key=lambda r: -r[1])
    if rr:
        a, L = rr[0]
        baseE[:] = False
        baseE[(a + np.arange(L)) % len(E)] = True
        k0 = (a + L) % len(E)                                             # first pial point (anterior base corner)
    else:
        k0 = int(np.argmax(E[:, 0] - E[:, 1]))                           # lower left
    Er = np.roll(E, -k0, axis=0)
    baseR = np.roll(baseE, -k0)
    npial = int(np.argmax(baseR)) if baseR.any() else len(Er)
    pial = Er[:npial]
    base = Er[npial:]
    sP = np.r_[0, np.cumsum(np.linalg.norm(np.diff(pial, axis=0), axis=1))] * GRID
    tP = cKDTree(pial)
    # ---- fissures: peaks of the line's depth below the envelope
    dqs = ndi.gaussian_filter1d(dq, PRM["fis_smooth"], mode="wrap")
    dqs[cs] = 0.0
    N = len(Q)
    roll = int(np.flatnonzero(cs)[-1] + 1) % N if cs.any() else 0        # start just past the last cut-surface point
    order = (np.arange(N) + roll) % N
    y = dqs[order]
    pk, pr = signal.find_peaks(y, prominence=PRM["fis_prom_um"], height=PRM["fis_min_um"])
    cen = np.array(ndi.center_of_mass(env))
    fis = fissure_paths(lab, S["mid"], env, Q, order, y, pk, pr, pial, sP, tP, cen)
    keep = [f["parent"] < 0 or f["depth_um"] >= PRM["fis_min_own_um"] for f in fis]
    remap = np.cumsum(keep) - 1
    fis = [f for f, k in zip(fis, keep) if k]
    for f in fis:
        if f["parent"] >= 0:
            f["parent"] = int(remap[f["parent"]]) if keep[f["parent"]] else -1
    # ---- layers per column (built units -> true um)
    Lc, valid = S["cols"]["L"], S["cols"]["valid"]
    ucell = 1.0 if S["source"].startswith("Allen") else S["px_cell"] / GRID   # true um per built um (Allen built at 3.96)
    col_um = STEP * ucell
    if S["source"].startswith("Allen"):
        codes = dict(egl=3, ml=5, igl=4)
    else:
        codes = dict(egl=2, ml=3, igl=4)
    th = {k: ((Lc == c) & valid).sum(1) * col_um for k, c in codes.items()}
    keep = ~cs & valid[:, 0]
    lay = {k: np.percentile(v[keep & (th["egl"] > 0)], [10, 25, 50, 75, 90]).round(1).tolist() for k, v in th.items()}
    # ---- sizes
    area = lambda m: float(m.sum() * GRID ** 2 / 1e6)
    cnt = {k: area(S["lab"] == c) for k, c in dict(egl=2, ml=3, igl=4, wm=5, deep=7, anomaly=6).items()}
    rp = measure.regionprops(env.astype(int))[0]
    info = dict(id=S["id"], source=S["source"], sec=S["sec"], offset_um=S["offset_um"], genotype=S["genotype"],
                imaging=S["imaging"], px_cell=S["px_cell"], env_area_mm2=round(area(env), 4),
                tissue_area_mm2=round(area(S["lab"] > 0), 4), env_major_um=round(rp.axis_major_length * GRID, 1),
                env_minor_um=round(rp.axis_minor_length * GRID, 1), env_orient_deg=round(np.degrees(rp.orientation), 1),
                pial_len_um=round(float(sP[-1]), 1), base_len_um=round(float(len(base) * GRID), 1),
                line_len_um=round(float(len(Q) * step_um), 1),
                n_fis=len(fis), n_fis_top=sum(f["parent"] < 0 for f in fis),
                areas_mm2={k: round(v, 4) for k, v in cnt.items()}, layers_um=lay,
                fissures=[{k: v for k, v in f.items() if k != "path"} for f in fis])
    arrays = dict(lab=S["lab"].astype(np.uint8), env=env, E=Er.astype(np.float32), npial=np.int32(npial),
                  Q=Q.astype(np.float32), n=n.astype(np.float32), cs=cs, dq=dq.astype(np.float32),
                  mid=S["mid"], cut=S["cut"],
                  egl_th=th["egl"].astype(np.float32), ml_th=th["ml"].astype(np.float32), igl_th=th["igl"].astype(np.float32))
    for j, f in enumerate(fis):
        arrays[f"fis{j}"] = f["path"]
    return info, arrays


def one(key):
    try:
        S = load_allen(int(key[1:])) if key.startswith("A") else load_if(key)
        info, arr = measure_section(S)
        np.savez_compressed(OUT / f"{info['id']}.npz", **arr)
        return info
    except Exception as e:  # noqa: BLE001
        import traceback
        return dict(id=key, error=repr(e), tb=traceback.format_exc()[-1500:])


def main(keys=None, procs=8):
    OUT.mkdir(parents=True, exist_ok=True)
    if keys is None:
        secs = sorted(int(p.stem[3:]) for p in ALLEN.glob("sec*.npz"))
        keys = [f"A{s}" for s in secs] + IF_SECTIONS
    with Pool(procs) as pool:
        res = pool.map(one, keys)
    bad = [r for r in res if "error" in r]
    for r in bad:
        print("FAILED", r["id"], r["error"], r["tb"])
    good = [r for r in res if "error" not in r]
    old = {}
    if (OUT / "corpus.json").exists() and len(keys) < 50:
        old = {r["id"]: r for r in json.loads((OUT / "corpus.json").read_text())}
    for r in good:
        old[r["id"]] = r
    allr = sorted(old.values(), key=lambda r: (r["source"], r["sec"], r["id"]))
    (OUT / "corpus.json").write_text(json.dumps(allr, indent=0, default=float))
    print(f"{len(good)} measured, {len(bad)} failed")
    return good


if __name__ == "__main__":
    ks = sys.argv[1:] or None
    main(ks)
