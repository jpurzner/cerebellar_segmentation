"""
What the hand-marked Purkinje cells look like (2026-12-13): radial profiles of DAPI, NeuN and p27 around each mark on
the 20x WT sections, against ML nuclei near the IGL and IGL points, plus the ML nucleus calls that sit on each marked
cell. Marks: outputs/purkinje_label/marks_v1.json (from the labelling page's db, purkinje_marks_v1).

    python3 scripts/purkinje_marks.py        # -> outputs/purkinje_label/marks_features.csv, marks_profiles.csv
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402

OUTD = CP.ROOT / "outputs/purkinje_label"
MARGIN_UM, RMAX_UM = 30.0, 16.0


def window(A, g, px, r0, c0, size, m):
    """stains and labels of a tile plus margin m px; labels by nearest grid cell; signed distance (um) from the IGL
    (+ on the non-IGL side)."""
    rs, cs = slice(r0 - m, r0 + size + m), slice(c0 - m, c0 + size + m)
    W = A[:, rs, cs]
    rr, cc = np.mgrid[rs, cs]
    sc = px / CP.GRID
    L = g[np.clip((rr * sc).astype(int), 0, g.shape[0] - 1), np.clip((cc * sc).astype(int), 0, g.shape[1] - 1)]
    igl = L == 4
    sd = np.where(igl, -ndi.distance_transform_edt(igl), ndi.distance_transform_edt(~igl)) * px
    return W, L, sd


def norms(W, L, px):
    """DAPI on a granule-cell scale (0 = ML background, 1 = granule nuclei), NeuN and p27 on tile percentiles."""
    D = ndi.gaussian_filter(W[2], 0.4 / px)
    gc = np.percentile(D[L == 4], 90)
    bg = np.percentile(D[L == 3], 20) if (L == 3).any() else np.percentile(D, 5)
    out = {"dapi": (D - bg) / max(gc - bg, 1)}
    for k, i in (("neun", 1), ("p27", 0)):
        a = ndi.gaussian_filter(W[i], 0.4 / px)
        lo, hi = np.percentile(a, (2, 99.5))
        out[k] = (a - lo) / max(hi - lo, 1)
    return out, gc, bg


def profile(S, y, x, px, rmax=RMAX_UM):
    """mean of each stain in 1-um rings around (y, x); share of DAPI-bright (> 0.5 granule level) pixels per ring."""
    h = int(np.ceil(rmax / px)) + 1
    yy, xx = np.mgrid[-h:h + 1, -h:h + 1]
    rad = np.hypot(yy, xx) * px
    iy, ix = int(round(y)), int(round(x))
    rows = []
    for k in range(int(rmax)):
        m = (rad >= k) & (rad < k + 1)
        py, pxx = iy + yy[m], ix + xx[m]
        ok = (py >= 0) & (pxx >= 0) & (py < S["dapi"].shape[0]) & (pxx < S["dapi"].shape[1])
        d = S["dapi"][py[ok], pxx[ok]]
        rows.append(dict(r_um=k + 0.5, dapi=d.mean(), dapi_bright=(d > 0.5).mean(),
                         neun=S["neun"][py[ok], pxx[ok]].mean(), p27=S["p27"][py[ok], pxx[ok]].mean()))
    return rows


def nucleus_extent(S, y, x, px, rmax_um=9.0):
    """the marked nucleus: connected pixels around the mark brighter than half its centre (1.5 um disc) DAPI, within
    rmax_um -> area (um2), equivalent diameter, and whether it hit the rmax limit."""
    h = int(np.ceil(rmax_um / px))
    iy, ix = int(round(y)), int(round(x))
    sub = S["dapi"][iy - h:iy + h + 1, ix - h:ix + h + 1]
    yy, xx = np.mgrid[-h:h + 1, -h:h + 1]
    rad = np.hypot(yy, xx) * px
    cen = sub[rad <= 1.5].mean()
    m = (sub > cen / 2) & (rad <= rmax_um)
    lab, _ = ndi.label(m)
    k = lab[h, h]
    if k == 0:
        return dict(nuc_area_um2=np.nan, nuc_diam_um=np.nan, nuc_hits_edge=False, centre_dapi=cen)
    obj = lab == k
    a = obj.sum() * px ** 2
    return dict(nuc_area_um2=a, nuc_diam_um=2 * np.sqrt(a / np.pi), nuc_hits_edge=bool((obj & (rad > rmax_um - 1)).any()), centre_dapi=cen)


def main():
    M = json.loads((OUTD / "marks_v1.json").read_text())["tiles"]
    feats, profs = [], []
    for sec in sorted({k.rsplit("_t", 1)[0] for k in M}):
        s = CP.meta(sec)
        px = s["px"]
        A, _ = CP.read(s)
        g = np.load(CP.OUT / f"{sec}.npz")["grid_labels"]
        N = pd.read_csv(CP.OUT / "quant" / f"ml_nuclei_{sec}.csv.gz")
        m = int(round(MARGIN_UM / px))
        for tid, t in M.items():
            if not tid.startswith(sec + "_t"):
                continue
            size = 274
            W, L, sd = window(A, g, px, t["r0"], t["c0"], size, m)
            S, gc, bg = norms(W, L, px)
            pts = [(y + m, x + m, "mark", i) for i, (x, y) in enumerate(t["points"])]
            # controls: ML nucleus calls within 15 um of the IGL and > 12 um from any mark; IGL points 2-10 um deep
            mk = np.array([(p[0], p[1]) for p in pts])
            inside = (N.r > t["r0"]) & (N.r < t["r0"] + size) & (N.c > t["c0"]) & (N.c < t["c0"] + size)
            for j, n in N[inside].iterrows():
                y, x = n.r - t["r0"] + m, n.c - t["c0"] + m
                if n.d_igl_um < 15 and np.min(np.hypot(*(mk - (y, x)).T)) * px > 12:
                    pts.append((y, x, "ML call near IGL", j))
            rng = np.random.default_rng(hash(tid) % 2 ** 32)
            cand = np.argwhere((sd < -2) & (sd > -10))
            cand = cand[(cand[:, 0] > m) & (cand[:, 0] < m + size) & (cand[:, 1] > m) & (cand[:, 1] < m + size)]
            for y, x in cand[rng.choice(len(cand), min(8, len(cand)), replace=False)]:
                if np.min(np.hypot(*(mk - (y, x)).T)) * px > 12:
                    pts.append((y, x, "IGL point", -1))
            for y, x, kind, i in pts:
                f = dict(section=sec, tile=tid, kind=kind, idx=i, r=t["r0"] - m + y, c=t["c0"] - m + x,
                         sd_igl_um=float(sd[int(round(y)), int(round(x))]), gc=gc, bg=bg)
                f.update(nucleus_extent(S, y, x, px))
                P = profile(S, y, x, px)
                for p in P:
                    profs.append(dict(f, **p))
                pr = pd.DataFrame(P)
                f.update(dapi_c=pr.dapi[:3].mean(), dapi_ring=pr.dapi[6:10].mean(), bright_ring=pr.dapi_bright[6:10].mean(),
                         neun_c=pr.neun[:3].mean(), neun_ring=pr.neun[6:10].mean(), p27_c=pr.p27[:3].mean(), p27_ring=pr.p27[6:10].mean())
                if kind == "mark":   # ML nucleus calls on / around the marked cell
                    d = np.hypot(N.r - f["r"], N.c - f["c"]) * px
                    near = N[d < 10].assign(dist_um=d[d < 10])
                    f.update(calls_within5=int((near.dist_um < 5).sum()), calls_within10=len(near),
                             calls_list=";".join(f"{q.dist_um:.1f}um ecc{q.eccentricity:.2f} a{q.angle_igl_deg:.0f} "
                                                 f"{'N+' if q.neun_positive else 'N-'} {q.area_um2:.0f}um2" for q in near.itertuples()))
                feats.append(f)
        del A
    F, P = pd.DataFrame(feats), pd.DataFrame(profs)
    F.to_csv(OUTD / "marks_features.csv", index=False)
    P.to_csv(OUTD / "marks_profiles.csv", index=False)
    pd.set_option("display.width", 220)
    cols = ["sd_igl_um", "centre_dapi", "nuc_diam_um", "dapi_c", "dapi_ring", "bright_ring", "neun_c", "neun_ring", "p27_c", "p27_ring"]
    print(F.groupby("kind")[cols].describe().T.loc[(slice(None), ["count", "25%", "50%", "75%"]), :].round(2).to_string())
    print("\nmean radial profile (DAPI on granule scale; share of granule-bright pixels; NeuN; p27)")
    print(P.groupby(["kind", "r_um"])[["dapi", "dapi_bright", "neun", "p27"]].mean().unstack(0).round(2).to_string())
    mk = F[F.kind == "mark"]
    print("\nmarks: nuclei calls within 5 um", mk.calls_within5.value_counts().sort_index().to_dict(),
          "within 10 um", mk.calls_within10.value_counts().sort_index().to_dict())
    for q in mk.itertuples():
        print(f"{q.tile} #{q.idx} sd={q.sd_igl_um:+.1f}um diam={q.nuc_diam_um:.1f}{'+' if q.nuc_hits_edge else ''} "
              f"cDAPI={q.centre_dapi:.2f} ring={q.dapi_ring:.2f}/{q.bright_ring:.2f} NeuN {q.neun_c:.2f}/{q.neun_ring:.2f} "
              f"p27 {q.p27_c:.2f}/{q.p27_ring:.2f} | {q.calls_list}")


if __name__ == "__main__":
    main()
