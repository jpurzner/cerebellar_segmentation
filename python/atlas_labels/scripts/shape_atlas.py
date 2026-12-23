"""
Shape atlas of the P7 cerebellum from the corpus (2026-11-27): what the sections have in common.

    python3 scripts/shape_atlas.py            # -> outputs/shape_model/atlas.json

1. Canonical fissures: top-level fissures >= 150 um deep of the Allen series, clustered on (angle about the envelope
   centre, mediolateral offset) with DBSCAN (8 deg x 120 um units, eps 1, >= 6 sections); clusters seen in >= 15
   sections are the base structure; each gets median angle, depth, chord, tilt, bend (relative to sqrt(area)).
2. Envelope: polar radius r(phi) / sqrt(area) at 72 angles; PCA over all sections; median profile per 400 um of |offset|.
3. IF placement: each IF section's nearest Allen sections by (a) envelope profile and (b) fissure pattern (every
   canonical-zone fissure's angle matched to the nearest; mean angle error + depth error); estimated |offset|.
4. Sizes and layer depths by source.
"""
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import shape_fit as F  # noqa: E402
import shape_model as SM  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/shape_model"


def unwrap(th):
    return th - 360 if th >= 320 else th


def canonical(rows):
    from sklearn.cluster import DBSCAN
    pts = []
    for r in rows:
        if r["source"] != "Allen P7":
            continue
        S = np.sqrt(r["env_area_mm2"]) * 1000
        for f in r["fissures"]:
            if f["parent"] < 0 and f["depth_um"] >= 150:
                pts.append(dict(theta=unwrap(f["theta"]), off=r["offset_um"], depth=f["depth_um"] / S,
                                chord=f["chord_um"] / S, tilt=f["tilt_deg"], bend=f["bend"], open=f["open_frac"],
                                id=r["id"]))
    X = np.array([[p["theta"] / 8.0, p["off"] / 120.0] for p in pts])
    lab = DBSCAN(eps=1.0, min_samples=6).fit_predict(X)
    cl = []
    for k in range(lab.max() + 1):
        m = [p for p, l in zip(pts, lab) if l == k]
        if len({p["id"] for p in m}) < 15:
            continue
        a = lambda key: np.array([p[key] for p in m])
        off = a("off")
        cl.append(dict(theta=round(float(np.median(a("theta"))) % 360, 1), theta_sd=round(float(a("theta").std()), 1),
                       depth=round(float(np.median(a("depth"))), 3), depth_sd=round(float(a("depth").std()), 3),
                       chord=round(float(np.median(a("chord"))), 3), tilt=round(float(np.median(a("tilt"))), 1),
                       tilt_sd=round(float(a("tilt").std()), 1), bend=round(float(np.median(a("bend"))), 3),
                       open=round(float(np.median(a("open"))), 2), n=len({p["id"] for p in m}),
                       off_min=float(off.min()), off_max=float(off.max()),
                       zone="vermis + paravermis" if off.min() < -500 and off.max() > 500 or (abs(off).max() <= 1300) else
                       ("left hemisphere" if off.max() < 0 else "right hemisphere"),
                       points=[[round(p["theta"], 1), p["off"], round(p["depth"], 3)] for p in m]))
    cl.sort(key=lambda c: (c["zone"], c["theta"]))
    noise = [[round(p["theta"], 1), p["off"], round(p["depth"], 3)] for p, l in zip(pts, lab) if l < 0]
    return cl, noise


def envelope_stats(lib, rows):
    ids = list(lib)
    P = np.array([lib[i]["prof"] for i in ids])
    mu = P.mean(0)
    U, s, Vt = np.linalg.svd(P - mu, full_matrices=False)
    var = (s ** 2) / np.sum(s ** 2)
    scores = (P - mu) @ Vt[:3].T
    bins = {}
    for i, sid in enumerate(ids):
        r = rows[sid]
        if r["source"] != "Allen P7":
            continue
        b = int(min(abs(r["offset_um"]) // 400, 4))
        bins.setdefault(b, []).append(P[i])
    med = {f"{b * 400}-{b * 400 + 400}": np.median(np.array(v), axis=0).round(4).tolist() for b, v in sorted(bins.items())}
    return dict(mean=mu.round(4).tolist(), modes=Vt[:3].round(4).tolist(), sd=(s[:3] / np.sqrt(len(ids))).round(4).tolist(),
                var=var[:5].round(3).tolist(), scores={sid: scores[i].round(4).tolist() for i, sid in enumerate(ids)},
                by_offset=med)


def place_if(lib, rows, canon):
    """nearest Allen sections for each IF section by envelope profile and by fissure pattern."""
    allen = [i for i in lib if rows[i]["source"] == "Allen P7"]
    out = {}
    for sid, r in rows.items():
        if r["source"] == "Allen P7":
            continue
        prof = lib[sid]["prof"]
        dprof = sorted((min(np.sqrt(np.mean((np.roll(lib[a]["prof"], s) - prof) ** 2)) for s in range(-3, 4)), a) for a in allen)
        S = np.sqrt(r["env_area_mm2"]) * 1000
        mine = [(f["theta"], f["depth_um"] / S) for f in r["fissures"] if f["parent"] < 0 and f["depth_um"] >= 150]
        dfis = []
        for a in allen:
            ra = rows[a]
            Sa = np.sqrt(ra["env_area_mm2"]) * 1000
            theirs = [(f["theta"], f["depth_um"] / Sa) for f in ra["fissures"] if f["parent"] < 0 and f["depth_um"] >= 150]
            if not theirs or not mine:
                continue
            best = None
            for sh in range(-15, 16, 5):
                cost = 0.0
                for th, dp in mine:
                    e = min((abs(F.adiff(th, t2 + sh)) / 10.0) ** 2 + ((dp - d2) / 0.1) ** 2 for t2, d2 in theirs)
                    cost += min(e, 4.0)
                for t2, d2 in theirs:
                    e = min((abs(F.adiff(t2 + sh, th)) / 10.0) ** 2 + ((d2 - dp) / 0.1) ** 2 for th, dp in mine)
                    cost += min(e, 4.0)
                cost /= (len(mine) + len(theirs))
                if best is None or cost < best:
                    best = cost
            dfis.append((best, a))
        dfis.sort()
        offs_p = [abs(rows[a]["offset_um"]) for _, a in dprof[:5]]
        offs_f = [abs(rows[a]["offset_um"]) for _, a in dfis[:5]]
        out[sid] = dict(profile_nearest=[[a, round(float(d), 4), rows[a]["offset_um"]] for d, a in dprof[:5]],
                        fissure_nearest=[[a, round(float(d), 3), rows[a]["offset_um"]] for d, a in dfis[:5]],
                        abs_offset_profile=float(np.median(offs_p)), abs_offset_fissures=float(np.median(offs_f)))
    return out


def sizes(rows, cap):
    out = {}
    for src in ("Allen P7", "IF 20x", "IF 10x"):
        rr = [r for r in rows.values() if r["source"] == src]
        a = lambda k: np.array([r[k] for r in rr], float)
        out[src] = dict(n=len(rr), env_area_mm2=np.percentile(a("env_area_mm2"), [10, 50, 90]).round(2).tolist(),
                        env_major_um=np.percentile(a("env_major_um"), [10, 50, 90]).round(0).tolist(),
                        env_minor_um=np.percentile(a("env_minor_um"), [10, 50, 90]).round(0).tolist(),
                        line_len_mm=(np.percentile(a("line_len_um"), [10, 50, 90]) / 1000).round(1).tolist(),
                        n_fis_top=np.percentile(a("n_fis_top"), [10, 50, 90]).round(0).tolist(),
                        e1_um=float(np.median([cap[r["id"]]["paths"]["e1"] for r in rr])),
                        e2_um=float(np.median([cap[r["id"]]["paths"]["e2"] for r in rr])),
                        egl_um=np.median([r["layers_um"]["egl"][2] for r in rr]).round(1).tolist(),
                        ml_um=np.median([r["layers_um"]["ml"][2] for r in rr]).round(1).tolist(),
                        igl_um=np.median([r["layers_um"]["igl"][2] for r in rr]).round(1).tolist())
    return out


def main():
    rows = SM.rows()
    lib = F.library()
    cap = {r["id"]: r for r in json.loads((OUT / "capacity.json").read_text())}
    canon, noise = canonical(rows.values())
    env = envelope_stats(lib, rows)
    place = place_if(lib, rows, canon)
    sz = sizes(rows, cap)
    atlas = dict(canonical=canon, noise=noise, envelope=env, if_placement=place, sizes=sz)
    (OUT / "atlas.json").write_text(json.dumps(atlas, indent=0, default=float))
    print("canonical fissures:")
    for c in canon:
        print(f"  {c['zone']:20s} theta {c['theta']:6.1f} (sd {c['theta_sd']:4.1f})  depth/S {c['depth']:.3f}  chord/S {c['chord']:.3f}"
              f"  tilt {c['tilt']:6.1f} (sd {c['tilt_sd']:4.1f})  bend {c['bend']:5.2f}  open {c['open']:.2f}  n {c['n']:3d}"
              f"  offset {c['off_min']:.0f}..{c['off_max']:.0f}")
    print("envelope PCA variance:", env["var"])
    print("IF placement (median |offset| of the 5 nearest Allen sections):")
    for sid, p in sorted(place.items()):
        print(f"  {sid}: by outline {p['abs_offset_profile']:.0f} um, by fissures {p['abs_offset_fissures']:.0f} um   "
              f"nearest by fissures {[x[0] for x in p['fissure_nearest'][:3]]}")
    for src, v in sz.items():
        print(src, v)


if __name__ == "__main__":
    main()
