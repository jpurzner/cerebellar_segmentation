"""
Report page for the shape model (2026-11-27): corpus atlas, crude base structure, capacity, fits to degraded input.

    python3 scripts/shape_report.py      # -> outputs/shape_model/page/ (index.html + panels/*.png + data.json)
"""
import json
import sys
import zlib
from pathlib import Path

import numpy as np
from PIL import Image, ImageDraw
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import shape_corpus as SC  # noqa: E402
import shape_fit as F  # noqa: E402
import shape_model as SM  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/shape_model"
PAGE = OUT / "page"
PAN = PAGE / "panels"
COL = {2: (232, 178, 0), 3: (52, 110, 235), 4: (0, 170, 145), 5: (228, 98, 30), 7: (228, 98, 30), 1: (150, 150, 150), 6: (200, 60, 180)}
EXAMPLES = [("s5_G", "IF 10x, wild type"), ("s1_2", "IF 20x"), ("A210", "Allen P7, near the midline"), ("A150", "Allen P7, lateral")]
FRAC = 0.8
SCALE_UM = 6.0                                   # panel pixel = 6 um


def to_png(L, path, lines=None, ev=None, codes=None):
    H, W = L.shape
    a = np.zeros((H, W, 4), np.uint8)
    if ev is not None:                              # tissue as a faint grey silhouette, EGL evidence in EGL gold
        g = np.clip(ev / 0.5, 0, 1)
        tis = L > 0
        a[tis, :3] = (128, 132, 140)
        a[tis, 3] = 70
        m = tis & (g > 0.05)
        a[m, 0], a[m, 1], a[m, 2] = COL[2]
        a[m, 3] = (70 + 185 * g[m]).astype(np.uint8)
    else:
        for k, c in COL.items():
            if codes is not None and k not in codes:
                continue
            m = L == k
            a[m, :3] = c
            a[m, 3] = 255
    im = Image.fromarray(a, "RGBA")
    if lines:
        d = ImageDraw.Draw(im)
        for A in lines:
            A = np.asarray(A, float)
            if len(A) > 2 and np.max(np.linalg.norm(np.diff(A, axis=0), axis=1)) > 3:
                for p in A:
                    d.point((float(p[1]), float(p[0])), fill=(220, 30, 60, 255))
            else:
                d.line([(float(p[1]), float(p[0])) for p in A], fill=(220, 30, 60, 255), width=3)
    f = SC.GRID / SCALE_UM
    im = im.resize((max(1, int(W * f)), max(1, int(H * f))), Image.LANCZOS)
    im.save(path, optimize=True)
    return im.size


def panels():
    PAN.mkdir(parents=True, exist_ok=True)
    lib = F.library()
    out = []
    for sid, label in EXAMPLES:
        info, z, paths = SM.load(sid)
        lab = z["lab"]
        t = SM.truth3(lab)
        tissue = (lab > 0) | z["mid"]
        e = F.source_e(lib, sid)
        truth = lab.copy()
        truth[truth == 7] = 5
        size = to_png(truth, PAN / f"{sid}_truth.png", codes=(2, 3, 4, 5))
        env = F.envelope_outline(tissue)
        E = SC.contour_cw(env)
        sd = F.seeds_from(env, E, np.ones(len(E), bool), [], tissue)
        Ln = SM.labels3(SM.depth_map(sd), tissue, *e)
        to_png(Ln, PAN / f"{sid}_none.png")
        Lo, io, xo = F.estimate(tissue, lib, sid, None, e)
        to_png(Lo, PAN / f"{sid}_outline.png", lines=xo["lines"])
        rng = np.random.default_rng(zlib.crc32(sid.encode()) % 1000)
        ev = F.degraded_egl(lab, z["Q"], z["cs"], rng, frac=FRAC)
        to_png(np.where(tissue, 1, 0).astype(np.uint8), PAN / f"{sid}_stain.png", ev=ev)
        Lm, im_, xm = F.estimate(tissue, lib, sid, ev, e)
        to_png(Lm, PAN / f"{sid}_model.png", lines=xm["lines"])
        Ls, _, xs = F.estimate(tissue, lib, sid, ev, e, prior=False)
        to_png(Ls, PAN / f"{sid}_stainonly.png", lines=xs["lines"])
        sc = {k: SM.score(L, t) for k, L in (("none", Ln), ("outline", Lo), ("model", Lm), ("stainonly", Ls))}
        out.append(dict(id=sid, label=label, offset=info["offset_um"], size=size,
                        scores={k: dict(acc=round(v["acc"], 3), egl=round(v["egl"], 3), egl_dist=round(v.get("egl_dist_um", -1), 1))
                                for k, v in sc.items()},
                        templates=[[x["template"], x["offset"]] for x in im_["templates"]]))
        print(sid, {k: (round(v["acc"], 3), round(v.get("egl_dist_um", -1))) for k, v in sc.items()})
    return out


def _primary_one(sid):
    lib = F.library()
    info, z, paths = SM.load(sid)
    tissue = (z["lab"] > 0) | z["mid"]
    major, minor, base, fr = F.prior_fissures(tissue, lib, sid)
    if not major:
        return None
    p = max(major, key=lambda q: q["depth"])
    j, f = max([(j, f) for j, f in enumerate(info["fissures"]) if f["parent"] < 0], key=lambda x: x[1]["depth_um"])
    A = F.prior_arcs([p], fr)[0]
    P = paths[j]
    dd = np.min(np.linalg.norm(P[:, None, :] - A[None, :, :], axis=2), axis=1) * SC.GRID
    return info["source"], float(dd.mean()), float(np.linalg.norm(A[-1] - P[-1]) * SC.GRID), abs(F.adiff(p["theta"], f["theta"]))


def primary_error():
    """the deepest prior fissure against the section's own deepest fissure: mean distance from the real path to the
    prior arc, end-point distance, mouth angle error (medians per source; Allen within 900 um of the midline)."""
    from multiprocessing import Pool
    rows = SM.rows()
    ids = [k for k, r in rows.items() if r["source"] != "Allen P7"] + \
          [k for k, r in rows.items() if r["source"] == "Allen P7" and abs(r["offset_um"]) <= 900]
    with Pool(8) as pool:
        out = [o for o in pool.map(_primary_one, ids) if o]
    res = {}
    for src in ("Allen P7", "IF 20x", "IF 10x"):
        rr = np.array([o[1:] for o in out if o[0] == src])
        res[src] = dict(n=len(rr), path_um=float(np.median(rr[:, 0])), end_um=float(np.median(rr[:, 1])),
                        angle_deg=float(np.median(rr[:, 2])))
    return res


def clean(o):
    """JSON-safe: NaN / inf -> None, numpy scalars -> Python."""
    if isinstance(o, dict):
        return {k: clean(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [clean(v) for v in o]
    if isinstance(o, (np.floating, float)):
        return None if not np.isfinite(o) else float(o)
    if isinstance(o, np.integer):
        return int(o)
    return o


def table(res, keys, metrics=("acc", "egl", "ml", "core", "mean_dice", "egl_dist_um")):
    out = {}
    for src in ("Allen P7", "IF 20x", "IF 10x"):
        rr = [r for r in res if r["source"] == src]
        out[src] = {k: {m: float(np.median([r[k][m] for r in rr if m in r[k]])) for m in metrics} for k in keys}
        out[src]["n"] = len(rr)
    return out


def main():
    atlas = json.loads((OUT / "atlas.json").read_text())
    cap = json.loads((OUT / "capacity.json").read_text())
    fit = json.loads((OUT / "fit_eval.json").read_text())
    rows = SM.rows()
    ex = panels()
    # fissure map points: every top-level fissure >= 150 um of every section (angle, offset, depth / S, cluster id)
    pts = []
    for c_i, c in enumerate(atlas["canonical"]):
        for th, off, dp in c["points"]:
            pts.append([round(th % 360, 1), off, dp, c_i])
    for th, off, dp in atlas["noise"]:
        pts.append([round(th % 360, 1), off, dp, -1])
    ifrows = []
    for sid, r in rows.items():
        if r["source"] == "Allen P7":
            continue
        S = np.sqrt(r["env_area_mm2"]) * 1000
        pl = atlas["if_placement"][sid]
        ifrows.append(dict(id=sid, source=r["source"], genotype=r["genotype"],
                           fis=[[round(f["theta"], 1), round(f["depth_um"] / S, 3)] for f in r["fissures"]
                                if f["parent"] < 0 and f["depth_um"] >= 150],
                           off_fis=pl["abs_offset_fissures"], off_prof=pl["abs_offset_profile"],
                           near=[x[0] for x in pl["fissure_nearest"][:3]], area=r["env_area_mm2"]))
    ifrows.sort(key=lambda r: (r["source"], r["id"]))
    data = dict(
        canonical=[{k: v for k, v in c.items() if k != "points"} for c in atlas["canonical"]],
        envelope=dict(mean=atlas["envelope"]["mean"], by_offset=atlas["envelope"]["by_offset"], var=atlas["envelope"]["var"],
                      modes=atlas["envelope"]["modes"], sd=atlas["envelope"]["sd"]),
        sizes=atlas["sizes"], points=pts, ifrows=ifrows,
        capacity=table(cap, ("line", "paths", "arcs", "arcs_top", "none")),
        fit=table(fit, ("none", "prior", "outline", "stain50", "model50", "stain80", "model80")),
        stain_egl={src: {k: float(np.median([r[k] for r in fit if r["source"] == src])) for k in ("stain_egl50", "stain_egl80")}
                   for src in ("Allen P7", "IF 20x", "IF 10x")},
        examples=ex, frac=FRAC, scale_um=SCALE_UM, primary=primary_error())
    (PAGE / "data.json").write_text(json.dumps(clean(data), allow_nan=False))
    print("data.json", (PAGE / "data.json").stat().st_size // 1024, "kB")


if __name__ == "__main__":
    main()
