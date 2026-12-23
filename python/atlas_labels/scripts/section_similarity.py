"""
How alike two sections are in shape (2026-12-15, for picking the cKO section shown beside the WT one in R5f; the user:
"we are going to need a more similar cko slide"). On the pipeline's cleaned 4 um label grids, coarsened to 8 um: each
section is centred on its tissue centroid, scaled to the reference's tissue area, and turned (every 5 deg) and mirrored
for the best fit; the score is the mean Dice of tissue, IGL and white matter (the arbor vitae carries the folia).

    python3 scripts/section_similarity.py s1_3        # every other 20x section against s1_3
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402

F = 2                                  # 4 um grid -> 8 um


def masks(id_):
    g = np.load(CP.OUT / f"{id_}.npz")["grid_labels"]
    g = g[: g.shape[0] // F * F, : g.shape[1] // F * F]
    co = lambda m: m.reshape(m.shape[0] // F, F, m.shape[1] // F, F).mean((1, 3)) > 0.5
    return {"tissue": co(g > 0), "IGL": co(g == 4), "WM": co(g == 5)}


def place(M, angle, flip, scale, shape):
    """M centred on its tissue centroid in a canvas of `shape`, mirrored, scaled and turned about that centre."""
    cy, cx = ndi.center_of_mass(M["tissue"])
    H, W = shape
    th = np.radians(angle)
    R = np.array([[np.cos(th), -np.sin(th)], [np.sin(th), np.cos(th)]]) / scale
    if flip:
        R = R @ np.diag([1, -1])
    off = np.array([cy, cx]) - R @ np.array([H / 2, W / 2])
    return {k: ndi.affine_transform(v.astype(np.float32), R, offset=off, output_shape=shape, order=1) > 0.5 for k, v in M.items()}


def dice(a, b):
    return 2 * (a & b).sum() / max(a.sum() + b.sum(), 1)


def compare(ref, ids):
    R0 = masks(ref)
    shape = (int(max(R0["tissue"].shape) * 1.6),) * 2
    Rc = place(R0, 0, False, 1.0, shape)
    rows = []
    for id_ in ids:
        M = masks(id_)
        scale = np.sqrt(R0["tissue"].sum() / M["tissue"].sum())
        best = None
        for flip in (False, True):
            for ang in range(0, 360, 5):
                P = place(M, ang, flip, scale, shape)
                d = {k: dice(P[k], Rc[k]) for k in Rc}
                sc = np.mean(list(d.values()))
                if best is None or sc > best[0]:
                    best = (sc, ang, flip, d)
        for ang in np.arange(best[1] - 4, best[1] + 5, 1.0):       # refine the angle
            P = place(M, ang, best[2], scale, shape)
            d = {k: dice(P[k], Rc[k]) for k in Rc}
            sc = np.mean(list(d.values()))
            if sc > best[0]:
                best = (sc, ang, best[2], d)
        s = CP.meta(id_)
        rows.append(dict(section=id_, genotype=s["genotype"], animal=s["animal"], score=round(best[0], 3), angle=best[1], mirrored=best[2],
                         area_ratio=round(1 / scale ** 2, 3), **{f"dice_{k}": round(v, 3) for k, v in best[3].items()}))
        print(rows[-1], flush=True)
    return pd.DataFrame(rows).sort_values("score", ascending=False)


if __name__ == "__main__":
    ref = sys.argv[1]
    sec = pd.read_csv(CP.OUT / "sections.csv")
    ids = [i for i in sorted(sec[sec.imaging == "20x"].section) if i != ref]
    d = compare(ref, ids)
    d.to_csv(CP.OUT / "quant" / f"similarity_{ref}.csv", index=False)
    print(d.to_string(index=False))
