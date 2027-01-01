"""
ML nucleus orientation on the core of the molecular layer (2026-12-12), after reviewing what is called at the ML
edges. Neither the earlier R analysis (segment_ml_nuclei.R) nor the pipeline (ml_nuclei.py) calls Purkinje cells.

  * Purkinje cell layer (PCL) zone: the bottom of the ML next to the IGL holds the Purkinje cell layer at P7; nuclei
    there are round or lie along the layer (tangential), not torpedo-shaped. Left out: nuclei < PCL_UM from the ML/IGL
    boundary.
  * EGL edge: nuclei < EGL_UM from the EGL/ML boundary (inner EGL cells, which move tangentially).
  * The R code segments the image cut to its ML band (img_dapi[ml_row_start:ml_row_end, ]) and keeps objects that
    touch the cut, so nuclei straddling the band edge become tangential slivers. Both margins above lie beyond the
    band edges (the band is 2.6 um inside each boundary), so those slivers are left out too.

Orientation classes of NeuN+ nuclei (eccentricity >= 0.85 = elongated): radial, long axis within 30 deg of the
EGL-IGL axis; tangential, more than 60 deg from it (lying along the layers); oblique, between. EGL-IGL axis: the
crop's depth axis (straight crops) or the Laplace field line (whole sections, ml_radial.py).

    python3 scripts/ml_core_orientation.py     # -> outputs/pipeline/quant/ml_core/, figures/response/R5e_ml_core
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import response_neun as RN  # noqa: E402

PCL_UM, EGL_UM = 15.0, 8.0
ECC = 0.85
TRIM = 5                                   # R: rows trimmed at each band boundary
OUTC = CP.OUT / "quant" / "ml_core"


def r_bounds(dapi, k=15):
    """segment_ml_nuclei.R .ml_bounds for both regions (0-based TIFF columns): region 1 from the first-quarter DAPI
    peak, region 2 from the last-quarter peak; on the lobule crops both peaks are IGL, so each region runs IGL ->
    EGL (region 1) or EGL -> IGL (region 2). Returns per region the IGL-side and EGL-side boundary columns."""
    v = (dapi - dapi.min()) / (dapi.max() - dapi.min() + 1e-9)
    sm = pd.Series(v.mean(0)).rolling(k, center=True).mean().ffill().bfill().to_numpy()
    n = len(sm)
    top = np.arange(n // 4)
    p1 = int(top[np.argmax(sm[top])])
    v1 = sm[p1]
    a = np.arange(p1, n)
    w = a[sm[a] < v1 * 0.55]
    s1 = int(w[0]) if len(w) else p1 + 39
    srch = np.arange(s1 + 15, min(n, s1 + 400))
    w = srch[sm[srch] >= v1 * 0.70]
    e1 = int(w[0]) if len(w) else min(n - 1, s1 + 150)
    r2 = RN.ml_bounds(dapi, k)
    s2, e2 = r2["egl_ml"], r2["ml_igl"]
    if s2 <= e1:                                             # R's sanity rule
        s2 = e1 + 10
    return {1: dict(igl=s1, egl=e1, start=s1 + TRIM, end=e1 - TRIM), 2: dict(egl=s2, igl=e2, start=s2 + TRIM, end=e2 - TRIM)}


def crop_nuclei():
    B = pd.read_csv(RN.BATCH)
    rows = []
    for nm, d in B.groupby("image_name"):
        A = tifffile.imread(RN.PIECES / nm)
        bd = r_bounds(A[2].astype(np.float32))
        for reg, dd in d.groupby("ml_region"):
            b = bd[reg]
            if int(dd.region_row_start.iloc[0]) != b["start"] + 1:
                print("  region start differs:", nm, reg, int(dd.region_row_start.iloc[0]), b["start"] + 1)
            tcol = dd.row_px + dd.region_row_start - 2
            x = dd.copy()
            x["d_igl_um"] = (tcol - b["igl"]).abs() * RN.PX
            x["d_egl_um"] = (tcol - b["egl"]).abs() * RN.PX
            x["d_band_edge_um"] = np.minimum(tcol - b["start"], b["end"] - tcol) * RN.PX
            rows.append(x)
    C = pd.concat(rows, ignore_index=True)
    C["section"] = C.image_name.str.extract(r"_(s\d_\d)_")[0]
    C["animal"] = "2018-" + C.section.str[-1]
    C["genotype"] = np.where(C.genotype == "WT", "WT", "cKO")
    C["unit"] = C.image_name
    C["angle"] = C.abs_theta_deg
    return C


def section_nuclei():
    N = pd.concat([pd.read_csv(f) for f in sorted((CP.OUT / "quant" / "ml_radial").glob("s*.csv.gz"))], ignore_index=True)
    N = N[N.angle_lap_deg.notna()].copy()
    N["unit"] = N.section
    N["angle"] = N.angle_lap_deg
    return N


def zone(d, pcl=PCL_UM, egl=EGL_UM):
    return np.select([d.d_igl_um < pcl, d.d_egl_um < egl], ["PCL zone", "EGL edge"], "core")


def per_unit(d, pcl=PCL_UM, egl=EGL_UM):
    d = d.assign(zone=zone(d, pcl, egl))
    rows = []
    for (u, a, g, z), x in d.groupby(["unit", "animal", "genotype", "zone"]):
        p = x[x.neun_positive]
        el = p.eccentricity >= ECC
        rows.append(dict(unit=u, animal=a, genotype=g, zone=z, n=len(x), n_pos=len(p), neun_frac=x.neun_positive.mean(),
                         elong=el.mean(), radial=(el & (p.angle < 30)).mean(), tangential=(el & (p.angle > 60)).mean(),
                         oblique=(el & (p.angle >= 30) & (p.angle <= 60)).mean(),
                         tang_of_elong=(p[el].angle > 60).mean(), radial_of_elong=(p[el].angle < 30).mean()))
    return pd.DataFrame(rows)


def run():
    OUTC.mkdir(parents=True, exist_ok=True)
    C, N = crop_nuclei(), section_nuclei()
    C.to_csv(OUTC / "crop_nuclei.csv.gz", index=False)
    out = []
    for src, d in (("crops", C), ("sections", N)):
        for pcl in (10.0, 15.0, 20.0):
            pu = per_unit(d, pcl)
            if pcl == PCL_UM:
                pu.to_csv(OUTC / f"{src}_units.csv", index=False)
            m = pu.groupby(["animal", "genotype", "zone"], as_index=False).mean(numeric_only=True)
            for z in ("core", "PCL zone"):
                mm = m[m.zone == z]
                for col in ("tangential", "radial", "elong", "tang_of_elong", "neun_frac"):
                    wt = mm[mm.genotype == "WT"][col].iloc[0]
                    ko = mm[mm.genotype == "cKO"][col]
                    t, _, p = RN.crawford_howell(wt, ko)
                    out.append(dict(source=src, pcl_um=pcl, zone=z, measure=col, wt=wt, cko_min=ko.min(), cko_max=ko.max(), p=p))
    st = pd.DataFrame(out)
    st.to_csv(OUTC / "stats.csv", index=False)
    pd.set_option("display.width", 200)
    print(st[st.pcl_um == PCL_UM].round(3).to_string(index=False))
    print("\nsensitivity, core ML, tangential and radial (share of NeuN+):")
    print(st[(st.zone == "core") & st.measure.isin(["tangential", "radial"])].pivot_table(index=["source", "measure"], columns="pcl_um", values="p").round(3))
    for src, d in (("crops", C), ("sections", N)):
        z = pd.Series(zone(d)).value_counts(normalize=True).round(3).to_dict()
        print(src, "nuclei by zone:", z)
    return C, N, st


if __name__ == "__main__":
    run()
