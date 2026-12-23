"""
The 43 straight lobule crops of the earlier analysis (~/Dropbox/images/edu_repeat/p27/pieces), re-segmented with
Cellpose (2026-12-14), written in the earlier analysis's table format (R segment_ml_nuclei.R -> batch_ml_nuclei.csv)
so response_neun.py and ml_core_orientation.py read either.

Same regions as before: segment_ml_nuclei.R's two ML bands per crop (ml_core_orientation.r_bounds, its .ml_bounds port;
TIFF columns are the depth axis). The segmentation and filters are the whole-section ones (cerebellum_pipeline.py
nuclei, 20x): Cellpose-SAM objects on DAPI (cellpose_ml.py --crops) cut to the DAPI foreground (ml_nuclei.foreground
with the two bands as the ML), kept if 14-120 um2, solidity >= 0.7, >= 80% inside the band, centre >= 3 um from both
band boundaries. NeuN+ as in R: >= 30% of the nucleus above the Otsu level of NeuN over the band. The R step instead
thresholded and watershed-split the band alone (objects cut at the band edge) and kept any object of 60-1500 px.

Angle: R's theta, the long axis from the depth axis (0 = radial, 90 = along the surface); abs_theta_deg = |theta|.

    python3 scripts/ml_crops_cellpose.py --plan                      # -> outputs/cellpose/plan_crops.json
    ~/envs/cellpose/bin/python scripts/cellpose_ml.py --crops        # -> outputs/cellpose/crops/<name>.npz
    python3 scripts/ml_crops_cellpose.py                             # -> outputs/pipeline/quant/ml_crops_cellpose.csv
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu
from skimage.measure import regionprops_table

sys.path.insert(0, str(Path(__file__).parent))
import cellpose_ml as CPL  # noqa: E402
import cerebellum_pipeline as CP  # noqa: E402
import ml_core_orientation as MC  # noqa: E402
import ml_nuclei as MN  # noqa: E402
import response_neun as RN  # noqa: E402

TABLE = CP.OUT / "quant" / "ml_crops_cellpose.csv"
PX = RN.PX


def names():
    return sorted(pd.read_csv(RN.BATCH_R).image_name.unique())


def plan():
    P = {nm: dict(path=str(RN.PIECES / nm), page=2) for nm in names()}         # pages: p27, NeuN, DAPI
    CPL.OUT.mkdir(parents=True, exist_ok=True)
    (CPL.OUT / "plan_crops.json").write_text(json.dumps(P, indent=1))
    print(len(P), "crops ->", CPL.OUT / "plan_crops.json")


def crop(nm, genotype, prm=MN.PRM_CP):
    A = tifffile.imread(RN.PIECES / nm).astype(np.float32)
    neun, dapi = A[1], A[2]
    H, W = dapi.shape
    bd = MC.r_bounds(dapi)
    band = np.zeros(W, np.int8)                       # region of each TIFF column (0 = outside both bands)
    for reg, b in bd.items():
        band[b["start"]:b["end"] + 1] = reg
    ml = np.broadcast_to(band > 0, (H, W))
    fg, _ = MN.foreground(dapi, ml, PX, prm)
    lbl = MN.instances_on_fg(np.load(CPL.crop_mask_path(nm))["masks"], fg)
    thr = {reg: threshold_otsu(neun[:, b["start"]:b["end"] + 1]) for reg, b in bd.items()}
    regimg = np.broadcast_to(band, (H, W)).astype(np.float32)
    q = pd.DataFrame(regionprops_table(lbl, intensity_image=np.stack([regimg, neun], -1),
                                       properties=("label", "area", "centroid", "eccentricity", "orientation", "solidity",
                                                   "axis_major_length", "axis_minor_length", "coords")))
    rows = []
    for r in q.itertuples():
        tcol = r[q.columns.get_loc("centroid-1") + 1]
        trow = r[q.columns.get_loc("centroid-0") + 1]
        reg = int(band[int(round(min(max(tcol, 0), W - 1)))])
        if reg == 0:
            continue
        b = bd[reg]
        cc = r.coords
        in_band = float(np.mean(band[cc[:, 1]] == reg))
        nf = float(np.mean(neun[cc[:, 0], cc[:, 1]] > thr[reg]))
        th = np.arctan2(np.cos(r.orientation), np.sin(r.orientation))       # from the depth axis toward the surface axis
        th = (th + np.pi / 2) % np.pi - np.pi / 2
        d_igl, d_egl = abs(tcol - b["igl"]) * PX, abs(tcol - b["egl"]) * PX
        a_um = r.area * PX * PX
        keep = (prm["area_um2"][0] <= a_um <= prm["area_um2"][1] and r.solidity >= prm["min_solidity"]
                and in_band >= prm["in_ml_frac"] and min(d_igl, d_egl) >= prm["edge_um"])
        if not keep:
            continue
        start1 = b["start"] + 1                       # R, 1-based
        row_px = tcol - start1 + 2                    # R: tcol = row_px + region_row_start - 2
        rows.append(dict(ml_region=reg, region_row_start=start1, area_px=int(r.area), row_px=row_px, col_px=trow + 1,
                         major_px=r.axis_major_length, minor_px=r.axis_minor_length, eccentricity=r.eccentricity,
                         theta_rad=th, neun_frac=nf, neun_positive=nf >= prm["neun_frac"], area_um2=a_um,
                         major_um=r.axis_major_length * PX, minor_um=r.axis_minor_length * PX, theta_deg=np.degrees(th),
                         abs_theta_deg=abs(np.degrees(th)), polarization_score=abs(np.cos(th)),
                         ml_depth_frac=row_px / (b["end"] - b["start"] + 1), depth_from_pia_um=(tcol + 1) * PX,
                         width_um=(trow + 1) * PX, solidity=r.solidity, d_igl_um=d_igl, d_egl_um=d_egl,
                         image_name=nm, genotype=genotype, seg="cellpose_dapi"))
    return rows


def build():
    G = pd.read_csv(RN.BATCH_R).groupby("image_name").genotype.first()
    rows = []
    for nm in names():
        r = crop(nm, G[nm])
        rows += r
        print(nm, G[nm], len(r), "nuclei", flush=True)
    T = pd.DataFrame(rows)
    T.insert(0, "nucleus_id", np.arange(1, len(T) + 1))
    T.to_csv(TABLE, index=False)
    old = pd.read_csv(RN.BATCH_R)
    for nm_, d in (("earlier (R)", old), ("Cellpose", T)):
        p = d[d.neun_positive]
        print(f"{nm_:12s} nuclei {len(d):5d}  NeuN+ {d.neun_positive.mean():.3f}  NeuN+ ecc {p.eccentricity.mean():.3f}  "
              f"elongated {(p.eccentricity > 0.85).mean():.3f}  radial30 {(p.abs_theta_deg < 30).mean():.3f}")
    print("->", TABLE)


if __name__ == "__main__":
    if sys.argv[1:] == ["--plan"]:
        plan()
    else:
        build()
