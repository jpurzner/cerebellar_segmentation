"""
Rebuild a section's layers from little information with the crude shape model (2026-11-27).

    python3 scripts/shape_fit.py eval [ids]        # leave-one-out test on the corpus -> outputs/shape_model/fit_eval.json

The model (shape_model.py): envelope + fissure lines + two depths (EGL < e1, ML < e2, core deeper, measured below the
folded surface). A fissure is placed in the envelope's polar frame (angles about the envelope centroid, radii relative
to sqrt(envelope area)): mouth angle on the envelope, end point (angle, radius), and a bend. (A first version used a
tilt against the local envelope normal at the mouth; that normal is unstable at a fissure mouth and moved the end of
the primary fissure 160-300 um; the polar end point moves it 40-130 um.)

Inputs (what worse data still shows)
  outline   the tissue mask only, fissure cut lines closed (open fissures show as notches; fused ones barely)
  stain     the outline + a degraded EGL map: the real EGL with 50 % or 80 % of its length removed in random 150-400 um
            stretches along the line, blurred by 8 um (a bleached or patchy stain)

Method
  1. envelope of the outline; polar radius profile r(phi) / sqrt(area) at 72 angles about its centroid
  2. the K = 5 corpus sections with the closest profile (circular shift up to +-15 deg); the target itself, Allen
     neighbours within 100 um and the same IF animal are left out
  3. their top-level fissures pooled; groups within 10 deg seen in >= 3 templates become prior fissures (median mouth
     angle, end angle, end radius, bend); the templates' base arc (cut surface, no EGL) the same way
  4. outline: each prior mouth snapped to the deepest outline notch within 12 deg
  5. stain: EGL evidence deep in the tissue (farther than 2 x e1 from the surface) becomes fissure lines, joined to the
     nearest surface by the cheapest path ("stain only" stops here); then every prior fissure that no evidence line
     already runs along (within 100 um over half its length) is traced as the cheapest path from its mouth to near
     its end, through the evidence, with a corridor penalty around the prior arc
  6. labels from depth below the folded surface (e1, e2 = medians of the target's source, target left out)
"""
import json
import sys
import zlib
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy import ndimage as ndi
from skimage import morphology

sys.path.insert(0, str(Path(__file__).parent))
import shape_corpus as SC  # noqa: E402
import shape_model as SM  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/shape_model"
GRID = SC.GRID
NA = 72
K = 5
FRACS = (0.5, 0.8)
_LIB = None


# ---------------------------------------------------------------------------------------------- polar frame
def adiff(a, b):
    return (a - b + 180) % 360 - 180


def polar_of(pt, cen, Sc):
    v = np.asarray(pt, float) - cen
    return float(np.degrees(np.arctan2(-v[1], v[0])) % 360), float(np.linalg.norm(v) / Sc)


def from_polar(th, r, cen, Sc):
    t = np.deg2rad(th)
    return cen + np.array([np.cos(t), -np.sin(t)]) * r * Sc


def polar_profile(E, env):
    cen = np.array(ndi.center_of_mass(env))
    v = E - cen
    ang = np.degrees(np.arctan2(-v[:, 1], v[:, 0])) % 360
    rad = np.linalg.norm(v, axis=1)
    b = (ang / (360 / NA)).astype(int) % NA
    r = np.zeros(NA)
    np.maximum.at(r, b, rad)
    if (r == 0).any():
        idx = np.flatnonzero(r > 0)
        r = np.interp(np.arange(NA), idx, r[idx], period=NA)
    Sc = np.sqrt(env.sum())
    return r / Sc, cen, Sc


def envelope_outline(tissue):
    r = int(round(SC.PRM["env_close_um"] / GRID))
    b = np.pad(ndi.binary_fill_holes(tissue), r + 2)
    b = ndi.binary_closing(b, morphology.disk(r))[r + 2:-(r + 2), r + 2:-(r + 2)]
    b = ndi.binary_fill_holes(b)
    lab, k = ndi.label(b)
    if k > 1:
        b = lab == (np.argmax(np.bincount(lab.ravel())[1:]) + 1)
    return b


def ray_point(env, cen, theta):
    """last envelope cell along the ray from the centroid at angle theta."""
    t = np.deg2rad(theta)
    dvec = np.array([np.cos(t), -np.sin(t)])
    r = np.arange(0, np.hypot(*env.shape), 0.5)
    P = cen[None, :] + r[:, None] * dvec[None, :]
    ok = (P[:, 0] >= 0) & (P[:, 1] >= 0) & (P[:, 0] < env.shape[0] - 0.5) & (P[:, 1] < env.shape[1] - 0.5)
    P = P[ok]
    Pi = np.round(P).astype(int)
    inside = env[Pi[:, 0], Pi[:, 1]]
    if not inside.any():
        return cen.copy()
    return P[np.flatnonzero(inside)[-1]]


def arc_mb(M, B, bend, n=None):
    ch = B - M
    L = float(np.linalg.norm(ch)) + 1e-9
    n = n or int(max(8, L))
    ch = ch / L
    p = np.array([ch[1], -ch[0]])
    t = np.linspace(0, 1, n)[:, None]
    return M + t * ch * L + (bend * L * 4 * t * (1 - t)) * p


# ---------------------------------------------------------------------------------------------- the library
def library():
    global _LIB
    if _LIB is not None:
        return _LIB
    lib = {}
    cap = {r["id"]: r for r in json.loads((OUT / "capacity.json").read_text())}
    for sid, info in SM.rows().items():
        z = np.load(SC.OUT / f"{sid}.npz")
        env, E, npial = z["env"], z["E"], int(z["npial"])
        prof, cen, Sc = polar_profile(E, env)
        fis = []
        for f in info["fissures"]:
            if f["parent"] >= 0:
                continue
            bt, br = polar_of(f["base"], cen, Sc)
            fis.append(dict(theta=f["theta"], bt=bt, br=br, bend=f["bend"], depth=f["depth_um"]))
        base = None
        if npial < len(E):
            a = [polar_of(p, cen, Sc)[0] for p in (E[npial], E[-1])]
            base = (a[0], a[1])
        lib[sid] = dict(prof=prof, fis=fis, base=base, source=info["source"], offset=info["offset_um"],
                        e=(cap[sid]["arcs"]["e1"], cap[sid]["arcs"]["e2"]))
    _LIB = lib
    return lib


def animal_of(sid):
    if sid.startswith("A"):
        return sid
    import quant_layers as QL
    return QL.genotype(sid)[0]


def match(prof, sid, lib, k=K, max_shift=3):
    me = lib.get(sid)
    out = []
    for oid, o in lib.items():
        if oid == sid:
            continue
        if me is not None and me["source"].startswith("Allen") and o["source"].startswith("Allen") \
                and abs(o["offset"] - me["offset"]) <= 100:
            continue
        if sid is not None and not sid.startswith("A") and not oid.startswith("A") and animal_of(oid) == animal_of(sid):
            continue
        best = min((np.sqrt(np.mean((np.roll(o["prof"], s) - prof) ** 2)), s) for s in range(-max_shift, max_shift + 1))
        out.append((best[0], oid, best[1] * 360 / NA))
    out.sort()
    return out[:k]


def source_e(lib, sid):
    me = lib[sid]
    es = np.array([o["e"] for oid, o in lib.items() if o["source"] == me["source"] and oid != sid])
    return tuple(np.median(es, axis=0))


# ---------------------------------------------------------------------------------------------- prior fissures
def consensus(cands, k, min_frac=0.5, gap_deg=10.0):
    """candidates grouped by mouth angle (split where consecutive angles are > gap_deg apart); a group seen in
    >= min_frac of the k templates gives one fissure with median parameters."""
    if not cands:
        return []
    cs = sorted(cands, key=lambda c: c["theta"])
    th = np.array([c["theta"] for c in cs])
    gaps = np.r_[(th[0] + 360) - th[-1], np.diff(th)]
    starts = np.flatnonzero(gaps > gap_deg)
    if len(starts) == 0:
        starts = np.array([0])
    out = []
    for i, st in enumerate(starts):
        en = starts[i + 1] if i + 1 < len(starts) else starts[0] + len(cs)
        grp = [cs[j % len(cs)] for j in range(st, en)]
        sup = len({g["tpl"] for g in grp})
        if sup < min_frac * k:
            continue
        circ = lambda key: (grp[0][key] + np.median([adiff(g[key], grp[0][key]) for g in grp])) % 360
        out.append(dict(theta=float(circ("theta")), bt=float(circ("bt")), br=float(np.median([g["br"] for g in grp])),
                        bend=float(np.median([g["bend"] for g in grp])), depth=float(np.median([g["depth"] for g in grp])),
                        support=sup))
    return out


def outline_notches(env, E, tissue, cen, max_um=240.0):
    """notches of the outline below the envelope: how far each envelope point's inward normal runs through background
    before meeting tissue (um), smoothed; peaks (prominence >= 6 um) as (angle, depth)."""
    from scipy import signal
    n = len(E)
    g = np.zeros(n)
    nr = int(max_um / GRID)
    steps = np.arange(1, nr + 1)[:, None]
    for i in range(n):
        p = E[i]
        nin = SM.envelope_normal(E, n, env, p)
        q = np.round(p[None, :] + nin[None, :] * steps).astype(int)
        q[:, 0] = np.clip(q[:, 0], 0, env.shape[0] - 1)
        q[:, 1] = np.clip(q[:, 1], 0, env.shape[1] - 1)
        hit = np.flatnonzero(tissue[q[:, 0], q[:, 1]])
        g[i] = (hit[0] if len(hit) else nr) * GRID
    gs = ndi.gaussian_filter1d(g, 3, mode="wrap")
    pk, _ = signal.find_peaks(np.r_[gs, gs[:200]], prominence=6, distance=10)
    pk = np.unique(pk % n)
    v = E[pk] - cen
    ang = np.degrees(np.arctan2(-v[:, 1], v[:, 0])) % 360
    return [(float(a), float(gs[k])) for a, k in zip(ang, pk)]


def snap(params, notches, max_deg=12.0, w_deg=2.0):
    """each mouth moved to the deepest nearby notch (depth - w_deg x |angle change| > 0); deepest fissures first, a
    notch used once. The end point turns with the mouth."""
    used = set()
    out = []
    for p in sorted(params, key=lambda p: -p["depth"]):
        best = None
        for i, (a, dpt) in enumerate(notches):
            if i in used:
                continue
            da = abs(adiff(a, p["theta"]))
            if da <= max_deg and dpt - w_deg * da > 0 and (best is None or dpt - w_deg * da > best[0]):
                best = (dpt - w_deg * da, i, a)
        q = dict(p)
        if best is not None:
            used.add(best[1])
            d = adiff(best[2], p["theta"])
            q["theta"], q["bt"], q["snapped"] = best[2], (p["bt"] + d) % 360, True
        out.append(q)
    return out


def prior_fissures(tissue, lib, sid, use_notches=True):
    env = envelope_outline(tissue)
    E = SC.contour_cw(env)
    prof, cen, Sc = polar_profile(E, env)
    tm = match(prof, sid, lib)
    cands, bases = [], []
    for dist, oid, shift in tm:
        o = lib[oid]
        for f in o["fis"]:
            cands.append(dict(theta=(f["theta"] + shift) % 360, bt=(f["bt"] + shift) % 360, br=f["br"], bend=f["bend"],
                              depth=f["depth"], tpl=oid))
        if o["base"] is not None:
            bases.append(((o["base"][0] + shift) % 360, (o["base"][1] + shift) % 360))
    major = consensus(cands, len(tm))
    minor = [q for q in consensus(cands, len(tm), min_frac=0.0) if q["support"] < 0.5 * len(tm)
             and min([abs(adiff(q["theta"], m["theta"])) for m in major] or [99]) > 8]
    notches = outline_notches(env, E, tissue, cen) if use_notches else []
    if use_notches:
        major, minor = snap(major, notches), snap(minor, notches)
    base = None
    if len(bases) >= len(tm) / 2:
        b0 = (bases[0][0] + np.median([adiff(b[0], bases[0][0]) for b in bases])) % 360
        b1 = (bases[0][1] + np.median([adiff(b[1], bases[0][1]) for b in bases])) % 360
        base = (b0, b1)
    fr = dict(env=env, E=E, cen=cen, Sc=Sc, notches=notches,
              templates=[dict(template=oid, dist=round(float(d), 4), shift=sh, offset=lib[oid]["offset"]) for d, oid, sh in tm])
    return major, minor, base, fr


def prior_arcs(params, fr):
    out = []
    for p in params:
        M = ray_point(fr["env"], fr["cen"], p["theta"])
        B = from_polar(p["bt"], p["br"], fr["cen"], fr["Sc"])
        out.append(arc_mb(M, B, p["bend"]))
    return out


# ---------------------------------------------------------------------------------------------- drawing
def pial_mask_of(E, cen, base):
    if base is None:
        return np.ones(len(E), bool)
    v = E - cen
    a = np.degrees(np.arctan2(-v[:, 1], v[:, 0])) % 360
    span = (base[1] - base[0]) % 360
    return ~(((a - base[0]) % 360) <= span)


def raster_any(A, shape, m):
    A = np.asarray(A, float)
    if len(A) > 2 and np.max(np.linalg.norm(np.diff(A, axis=0), axis=1)) > 3:     # an unordered point set
        Pi = np.clip(np.round(A).astype(int), 0, np.array(shape) - 1)
        m[Pi[:, 0], Pi[:, 1]] = True
    else:
        SM.raster_polyline(A, shape, m)
    return m


def seeds_from(env, E, pial, lines, tissue):
    shape = env.shape
    pl = np.zeros(shape, bool)
    k, n = 0, len(E)
    while k < n:
        if not pial[k]:
            k += 1
            continue
        j = k
        while j < n and pial[j]:
            j += 1
        SM.raster_polyline(E[k:j], shape, pl)
        k = j
    seeds = ndi.binary_dilation(pl, iterations=2) & ~env
    for A in lines:
        raster_any(A, shape, seeds)
    return seeds | (env & ~tissue)                               # open gaps seen in the outline


def render(lines, base, fr, tissue, e):
    sd = seeds_from(fr["env"], fr["E"], pial_mask_of(fr["E"], fr["cen"], base), lines, tissue)
    return SM.labels3(SM.depth_map(sd), tissue, *e)


# ---------------------------------------------------------------------------------------------- evidence
def degraded_egl(lab, Q, cs, rng, frac=0.5, blur_um=8.0):
    """the real EGL with about frac of its length removed in 150-400 um stretches along the line, blurred."""
    from scipy.spatial import cKDTree
    egl = lab == 2
    n = len(Q)
    step = float(np.median(np.linalg.norm(np.diff(Q, axis=0), axis=1)) * GRID)
    drop = np.zeros(n, bool)
    while drop.mean() < frac:
        L = int(rng.uniform(150, 400) / step)
        a = rng.integers(0, n)
        drop[(a + np.arange(L)) % n] = True
    ij = np.argwhere(egl)
    _, near = cKDTree(Q).query(ij)
    keep = ~drop[near]
    m = np.zeros_like(egl)
    m[ij[keep, 0], ij[keep, 1]] = True
    return ndi.gaussian_filter(m.astype(np.float32), blur_um / GRID)


def trace_fissures(arcs, env, evv, lam=1.0, corridor_um=120.0):
    """each prior arc traced as the cheapest path from its mouth to within 30 % of its length of its end:
    cost = 0.05 + (1 - evidence) inside the envelope + lam x (distance to the arc / corridor)^2. The line follows
    EGL or open gap where there is any and the prior arc where there is none."""
    from skimage.graph import MCP_Geometric
    base_cost = 0.05 + (1.0 - np.clip(evv, 0, 1))
    base_cost[~env] = 50.0
    rr, cc = np.ogrid[:env.shape[0], :env.shape[1]]
    out = []
    for A in arcs:
        am = SM.raster_polyline(A, env.shape)
        da = ndi.distance_transform_edt(~am) * GRID
        cost = base_cost + lam * (da / corridor_um) ** 2
        M, B = A[0], A[-1]
        L = float(np.linalg.norm(B - M))
        r = max(15.0, 0.3 * L)
        tgt = ((rr - B[0]) ** 2 + (cc - B[1]) ** 2 <= r * r) & env
        ti = np.argwhere(tgt)
        if len(ti) == 0:
            out.append(A)
            continue
        m = MCP_Geometric(cost)
        st = tuple(np.clip(np.round(M).astype(int), 0, np.array(env.shape) - 1))
        cum, _ = m.find_costs([st])
        k = int(np.argmin(cum[ti[:, 0], ti[:, 1]] + 0.02 * np.hypot(ti[:, 0] - B[0], ti[:, 1] - B[1]) * GRID))
        out.append(np.array(m.traceback(tuple(ti[k])), float))
    return out


def extra_fissures(lines, base, fr, tissue, evv, e1, thr=0.4, min_len_um=100.0):
    """EGL evidence deep in the tissue that no modelled surface explains (farther than 2 x e1 from it): its centre
    line (skeleton >= min_len_um) joined to the nearest surface by the cheapest path through the evidence."""
    from skimage.graph import MCP_Geometric
    from skimage.morphology import skeletonize
    env, E, cen = fr["env"], fr["E"], fr["cen"]
    sd = seeds_from(env, E, pial_mask_of(E, cen, base), lines, tissue)
    un = (evv >= thr) & tissue & (SM.depth_map(sd) > 2 * e1)
    un = ndi.binary_opening(un, iterations=1)
    lab_, n = ndi.label(un, structure=np.ones((3, 3)))
    out = []
    if n == 0:
        return out
    cost = 0.05 + (1.0 - np.clip(evv, 0, 1))
    cost[~env] = 50.0
    si = np.argwhere(sd & env | (ndi.binary_dilation(sd) & ~env))
    for k in range(1, n + 1):
        sk = skeletonize(lab_ == k)
        if sk.sum() * GRID < min_len_um or len(si) == 0:
            continue
        m = MCP_Geometric(cost)
        cum, _ = m.find_costs(list(map(tuple, np.argwhere(sk))))
        j = int(np.argmin(cum[si[:, 0], si[:, 1]]))
        out.append(np.array(m.traceback(tuple(si[j])), float))
        out.append(np.argwhere(sk).astype(float))
    return out


# ---------------------------------------------------------------------------------------------- estimate
def estimate(tissue, lib, sid=None, ev=None, e=None, use_notches=True, prior=True, extra=True, explained_um=100.0,
             min_support=4, min_depth_um=400.0):
    major, minor, base, fr = prior_fissures(tissue, lib, sid, use_notches)
    params = major if prior else []
    if ev is not None:
        gap = ndi.gaussian_filter((fr["env"] & ~tissue).astype(np.float32), 1.0)
        evv = np.maximum(gap, ev)
        lines = extra_fissures([], base, fr, tissue, evv, e[0]) if extra else []      # evidence first
        if prior:
            cand = [q for q in params if q["support"] >= min_support and q["depth"] >= min_depth_um]
            arcs = prior_arcs(cand, fr)
            if lines:                                 # a prior fissure the evidence already drew is skipped
                lm = np.zeros(tissue.shape, bool)
                for A in lines:
                    raster_any(A, tissue.shape, lm)
                dl = ndi.distance_transform_edt(~lm) * GRID
                keep = []
                for q, A in zip(cand, arcs):
                    Pi = np.clip(np.round(A).astype(int), 0, np.array(tissue.shape) - 1)
                    deep = slice(len(Pi) // 4, None)                         # skip the mouth (surface EGL)
                    if np.mean(dl[Pi[deep, 0], Pi[deep, 1]] < explained_um) < 0.5:
                        keep.append((q, A))
                cand, arcs = [k[0] for k in keep], [k[1] for k in keep]
            params = cand
            lines = lines + trace_fissures(arcs, fr["env"], evv)
    else:
        if prior and use_notches:                     # outline only: a minority fissure needs a notch >= 20 um
            params = params + [q for q in minor if q.get("snapped") and
                               any(abs(adiff(a, q["theta"])) < 1 and d >= 20 for a, d in fr["notches"])]
        lines = prior_arcs(params, fr)
    L = render(lines, base, fr, tissue, e)
    info = dict(templates=fr["templates"], fissures=params, base=base, notches=fr["notches"])
    return L, info, dict(fr, lines=lines)


# ---------------------------------------------------------------------------------------------- evaluation
def eval_one(sid, seed=0):
    lib = library()
    info, z, paths = SM.load(sid)
    lab = z["lab"]
    t = SM.truth3(lab)
    tissue = (lab > 0) | z["mid"]                    # the outline: fissure cut lines closed (Allen keeps them as gaps)
    e = source_e(lib, sid)
    res = dict(id=sid, source=info["source"], offset_um=info["offset_um"], genotype=info["genotype"], e=list(e))
    env = envelope_outline(tissue)
    E = SC.contour_cw(env)
    fr0 = dict(env=env, E=E, cen=np.array(ndi.center_of_mass(env)))
    res["none"] = SM.score(render([], None, fr0, tissue, e), t)
    L, ti, _ = estimate(tissue, lib, sid, None, e, use_notches=False)
    res["prior"] = SM.score(L, t)
    L, ti, _ = estimate(tissue, lib, sid, None, e)
    res["outline"] = SM.score(L, t)
    res["fit"] = dict(templates=ti["templates"], fissures=ti["fissures"], base=ti["base"])
    for frac in FRACS:
        rng = np.random.default_rng(seed + zlib.crc32(sid.encode()) % 1000)
        ev = degraded_egl(lab, z["Q"], z["cs"], rng, frac=frac)
        k = f"{int(frac * 100)}"
        L, _, _ = estimate(tissue, lib, sid, ev, e, prior=False)
        res["stain" + k] = SM.score(L, t)
        L, _, _ = estimate(tissue, lib, sid, ev, e)
        res["model" + k] = SM.score(L, t)
        res["stain_egl" + k] = SM.score(np.where(tissue, np.where((ev > 0.25) & tissue, 2, 4), 0).astype(np.uint8), t)["egl"]
    return res


VAR = ("none", "prior", "outline") + tuple(f"{p}{int(f * 100)}" for f in FRACS for p in ("stain", "model"))


def evaluate(ids=None, procs=8):
    ids = ids or list(SM.rows())
    library()
    with Pool(procs) as p:
        res = p.map(eval_one, ids)
    if len(ids) > 50:
        (OUT / "fit_eval.json").write_text(json.dumps(res, indent=0, default=float))
    cap = {r["id"]: r for r in json.loads((OUT / "capacity.json").read_text())}
    for src in ("Allen P7", "IF 20x", "IF 10x"):
        rr = [r for r in res if r["source"] == src]
        if not rr:
            continue
        print(f"{src} (n={len(rr)}), medians")
        for v in VAR:
            m = {k: np.median([r[v][k] for r in rr if k in r[v]]) for k in ("acc", "egl", "ml", "core", "mean_dice", "egl_dist_um")}
            print(f"  {v:8s} " + " ".join(f"{k} {m[k]:.3f}" if m[k] < 10 else f"{k} {m[k]:.0f}" for k in m))
        m = {k: np.median([cap[r["id"]]["arcs"][k] for r in rr]) for k in ("acc", "egl", "ml", "core", "mean_dice", "egl_dist_um")}
        print(f"  {'arcs*':8s} " + " ".join(f"{k} {m[k]:.3f}" if m[k] < 10 else f"{k} {m[k]:.0f}" for k in m) + "   (own fissures)")
        print("  EGL Dice of the thresholded stain alone: " + ", ".join(
            f"{int(f * 100)}% lost {np.median([r['stain_egl' + str(int(f * 100))] for r in rr]):.3f}" for f in FRACS))
    return res


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "eval"
    if cmd == "eval":
        evaluate(sys.argv[2:] or None)
