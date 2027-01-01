"""
Review page for the ML nucleus calls next to Purkinje cells (2026-12-13): the twenty tiles of the Purkinje review page
(twelve WT tiles on the ML/IGL border, two from each cKO mouse) with every ML nucleus call of the whole-section
analysis (ml_radial tables) drawn as a see-through fill: kept by the core-ML rule (>= PCL_UM from the IGL and >= EGL_UM
from the EGL; NeuN+ and NeuN- coloured apart) or dropped by it. The hand-marked Purkinje cells (marks_v1.json) are
yellow rings; the 15 um line from the IGL is drawn. Click a kept call that sits on or against a Purkinje cell to flag
it; click a Purkinje cell with no ring to add one. Saved in the page's db (collection ml_calls_review_v1, one doc per
tile: flagged call labels, added Purkinje points in tile pixels, tile origin in native pixels).

The nucleus masks come from re-running ml_nuclei.segment_arrays on the section (same parameters and labels as
cerebellum_pipeline.nuclei, so the label ids match the tables; checked by centroid).

    python3 scripts/ml_calls_review_page.py      # -> outputs/purkinje_label/ml_calls/ (index.html, img/, tiles.json)
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree
from skimage import measure

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import ml_core_orientation as MC  # noqa: E402
import ml_nuclei as MN  # noqa: E402

OUTD = CP.ROOT / "outputs/purkinje_label"
SRC = OUTD / "review"                              # tiles and images of the Purkinje review page
PAGE = OUTD / "ml_calls"
COLLECTION = "ml_calls_review_v1"


def field_lines(F, lab_ml, r0, c0, size, px, level):
    """contour F == level (F on the 4 um label grid, um) inside the ML, in tile pixels."""
    yy, xx = np.mgrid[r0:r0 + size, c0:c0 + size] * px / MN.G
    f = ndi.map_coordinates(F, [yy, xx], order=1, mode="nearest")
    m = ndi.map_coordinates(lab_ml.astype(float), [yy, xx], order=1, mode="nearest") > 0.2
    return [np.round(cn[::3], 1).tolist() for cn in measure.find_contours(f, level, mask=m) if len(cn) > 15]


def main():
    (PAGE / "img").mkdir(parents=True, exist_ok=True)
    tiles = json.loads((SRC / "tiles.json").read_text())
    marks = json.loads((OUTD / "marks_v1.json").read_text())["tiles"]
    summary = []
    for sec in sorted({t["section"] for t in tiles}):
        s = CP.meta(sec)
        px = s["px"]
        A, _ = CP.read(s)
        St = dict(p27=A[0], neun=A[1], nuclei=A[2])
        del A
        lab = np.load(CP.OUT / f"{sec}.npz")["grid_labels"]
        _, keep, extra = MN.segment_arrays(St, px, lab, MN.PRM, 1.0)
        del St
        lbl = extra["lbl"]
        d_igl, d_egl, _, _ = MN.fields_from_labels(lab, MN.PRM, 1.0)
        N = pd.read_csv(CP.OUT / "quant/ml_radial" / f"{sec}.csv.gz")
        N = N[N.angle_lap_deg.notna()].set_index("label")
        # the re-run must give the same objects as the tables
        cen = ndi.center_of_mass(np.ones_like(lbl, np.uint8), lbl, N.index.to_numpy())
        off = np.hypot(*(np.array(cen) - N[["r", "c"]].to_numpy()).T)
        print(sec, "objects", int(keep.sum()), "table", len(N), "max centroid offset px", round(float(off.max()), 3), flush=True)
        assert off.max() < 0.01
        sl = ndi.find_objects(lbl)
        for t in [t for t in tiles if t["section"] == sec]:
            r0, c0, n = t["r0"], t["c0"], t["size"]
            pts = [dict(x=x, y=y) for x, y in marks.get(t["id"], {"points": []})["points"]]
            mk = np.array([[r0 + p["y"], c0 + p["x"]] for p in pts]) if pts else np.zeros((0, 2))
            if pts:                                   # distance of each mark to the IGL, as for the calls
                di = ndi.map_coordinates(d_igl, (mk * px / MN.G).T, order=1, mode="nearest")
                for p, v in zip(pts, di):
                    p["di"] = round(float(v), 1)
            tree = cKDTree(mk) if len(mk) else None
            sub = N[(N.r >= r0 - 10) & (N.r < r0 + n + 10) & (N.c >= c0 - 10) & (N.c < c0 + n + 10)]
            calls = []
            for lid, q in sub.iterrows():
                o = sl[lid - 1]
                m = np.pad(lbl[o] == lid, 1)
                cs = measure.find_contours(m.astype(float), 0.5)
                if not cs:
                    continue
                cn = max(cs, key=len)
                poly = np.round(cn + [o[0].start - 1 - r0, o[1].start - 1 - c0], 1)
                if (poly[:, 0].max() < 0) or (poly[:, 1].max() < 0) or (poly[:, 0].min() >= n) or (poly[:, 1].min() >= n):
                    continue
                zone = "pcl" if q.d_igl_um < MC.PCL_UM else ("egl" if q.d_egl_um < MC.EGL_UM else "core")
                dpk = float(tree.query([q.r, q.c])[0] * px) if tree is not None else None
                calls.append(dict(id=int(lid), p=poly[::2].tolist() if len(poly) > 24 else poly.tolist(), zone=zone,
                                  pos=bool(q.neun_positive), ecc=round(float(q.eccentricity), 3), ang=round(float(q.angle_lap_deg), 1),
                                  di=round(float(q.d_igl_um), 1), de=round(float(q.d_egl_um), 1), x=round(q.c - c0, 1), y=round(q.r - r0, 1),
                                  o=round(float(q.orientation), 3), maj=round(float(q.major_um / px), 1),
                                  dpk=None if dpk is None else round(dpk, 1)))
            t.update(prev=pts, calls=calls, line15=field_lines(d_igl, lab == 3, r0, c0, n, px, MC.PCL_UM),
                     line8=field_lines(d_egl, lab == 3, r0, c0, n, px, MC.EGL_UM))
            t.pop("dets", None)
            for f in SRC.glob(f"img/{t['id']}_*.png"):
                shutil.copy(f, PAGE / "img" / f.name)
            core = [c for c in calls if c["zone"] == "core"]
            summary.append(dict(tile=t["id"], genotype=t["genotype"], calls=len(calls), core=len(core),
                                core_pos=sum(c["pos"] for c in core), marks=len(pts),
                                core_within10_of_mark=sum(1 for c in core if c["dpk"] is not None and c["dpk"] <= 10)))
        del lbl
    (PAGE / "tiles.json").write_text(json.dumps(tiles))
    tpl = (Path(__file__).parent / "ml_calls_review_template.html").read_text()
    data = dict(collection=COLLECTION, pcl_um=MC.PCL_UM, egl_um=MC.EGL_UM, ecc=MC.ECC, tiles=tiles)
    (PAGE / "index.html").write_text(tpl.replace("/*DATA*/null", json.dumps(data, separators=(",", ":")).replace("<", "\\u003c")))
    S = pd.DataFrame(summary)
    print(S.to_string(index=False))
    print(len(tiles), "tiles ->", PAGE, "html", round((PAGE / "index.html").stat().st_size / 1e6, 2), "MB")


if __name__ == "__main__":
    main()
