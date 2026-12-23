"""
Whole-section viewer of the ML nucleus calls (2026-12-13): pan and zoom over a 20x section from the whole section down
to single nuclei, with every ML call of the analysis (ml_radial tables) and every object the segmentation found in the
ML but threw out (too big or irregular = probably merged cells, too small, on the layer edge, partly outside the ML),
drawn on the DAPI image, the NeuN image or both merged. The ML label is shaded in two tones: the core the core-ML rule measures (>= PCL_UM from the
IGL, >= EGL_UM from the EGL) and the margins it leaves out. Click to drop a flag where the calls are wrong (saved in the
page's db, collection ml_calls_section_v1, one doc per section, points in native pixels).

2026-12-14: four segmentations, v1 (ml_nuclei.PRM, the analysis so far), v2 (ml_nuclei.PRM2: split pieces of one
nucleus rejoined, solidity >= 0.7) and Cellpose-SAM on DAPI and on DAPI + NeuN (scripts/cellpose_ml.py, cut to the
DAPI foreground, ml_nuclei.PRM_CP) and StarDist (scripts/stardist_ml.py, same cut and filters); objects that cover
>= 2 v1 pieces are marked. Per section the core-ML measures
under each are written to seg_versions.csv. Run scripts/cellpose_ml.py and scripts/stardist_ml.py first.

Sections: the three WT sections and one section of each cKO mouse. Per section and channel (DAPI, NeuN): an overview
JPEG (4x down), native blocks of BLOCK px (only blocks that hold ML), data/<id>.json (calls as polygons, ML zone mask on the 4 um grid).

    python3 scripts/ml_calls_section_page.py      # -> outputs/purkinje_label/ml_sections/
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage as ndi
from skimage import measure

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import ml_core_orientation as MC  # noqa: E402
import ml_nuclei as MN  # noqa: E402
import ml_radial as MR  # noqa: E402
import cellpose_ml as CPL  # noqa: E402
import stardist_ml as SDL  # noqa: E402

PAGE = CP.ROOT / "outputs/purkinje_label/ml_sections"
COLLECTION = "ml_calls_section_v1"
SECTIONS = ("s1_3", "s2_3", "s3_3", "s1_2", "s2_1", "s3_4", "s2_5")   # WT x3, then cKO mice 2018-2, -1, -4, -5
BLOCK, OV = 2048, 4
DEPTH_BINS = (0, 5, 15, 30, 60, 1e9)


def poly_of(lbl, sl, lid):
    m = np.pad(lbl[sl] == lid, 1)
    cs = measure.find_contours(m.astype(float), 0.5)
    if not cs:
        return None
    cn = max(cs, key=len)
    cn = cn[::2] if len(cn) > 24 else cn
    p = np.round(cn + [sl[0].start - 1, sl[1].start - 1]).astype(int)
    return p[:, ::-1].ravel().tolist()                  # x, y, x, y ... native px


def reason(q, prm=MN.PRM):
    lo, hi = prm["area_um2"]
    if q.area_um2 > hi:
        return "big"
    if q.solidity < prm["min_solidity"]:
        return "irregular"
    if q.area_um2 < lo:
        return "small"
    if q.in_ml < prm["in_ml_frac"]:
        return "outside"
    return "edge"


def call_lists(df, keep, N, lbl, prm, pieces=None):
    """page arrays: calls = the analysis's calls (N, with the field angle), rej = in-ML objects thrown out."""
    sl = ndi.find_objects(lbl)
    calls, rej = [], []
    for lid, q in N.iterrows():
        p = poly_of(lbl, sl[lid - 1], lid)
        if p is None:
            continue
        z = "pcl" if q.d_igl_um < MC.PCL_UM else ("egl" if q.d_egl_um < MC.EGL_UM else "core")
        row = [int(lid), round(q.c, 1), round(q.r, 1), {"core": 0, "pcl": 1, "egl": 2}[z], int(q.neun_positive),
               round(q.eccentricity, 2), round(q.angle_lap_deg), round(q.d_igl_um, 1), round(q.d_egl_um, 1), round(q.neun_pos_frac, 2)]
        calls.append(row + ([int(pieces.get(lid, 1))] if pieces is not None else []) + [p])
    R = df[~keep & (df.in_ml >= 0.5)]
    why = [reason(q, prm) for q in R.itertuples()]
    for q, w in zip(R.itertuples(), why):
        p = poly_of(lbl, sl[q.label - 1], q.label)
        if p is None:
            continue
        row = [int(q.label), round(q.c, 1), round(q.r, 1), w, round(q.area_um2), round(q.solidity, 2), round(q.d_igl_um, 1), round(q.d_egl_um, 1)]
        rej.append(row + ([int(pieces.get(q.label, 1))] if pieces is not None else []) + [p])
    return calls, rej, R.assign(why=why)


def core_measures(N, id_, s, ver):
    k = N[N.neun_positive & (N.d_igl_um >= MC.PCL_UM) & (N.d_egl_um >= MC.EGL_UM)]
    e = k[k.eccentricity >= MC.ECC]
    return dict(section=id_, genotype=s["genotype"], animal=s["animal"], version=ver, neun_pos_core=len(k),
                elongated=round((k.eccentricity >= MC.ECC).mean(), 3), radial_of_elongated=round((e.angle_lap_deg < 30).mean(), 3),
                tangential_of_elongated=round((e.angle_lap_deg > 60).mean(), 3), major_um_median=round(k.major_um.median(), 2))


VERS = (("v1", "Old (v1)", None, None), ("v2", "Rules (v2)", "PRM2", None),
        ("cp", "Cellpose, DAPI", "PRM_CP", "dapi"), ("cpn", "Cellpose, DAPI + NeuN", "PRM_CP", "dapi_neun"),
        ("sd", "StarDist", "PRM_CP", "stardist"))


def load_inst(id_, cfg):
    return SDL.load(id_) if cfg == "stardist" else CPL.load(id_, cfg)


def section(id_, crowd, comp):
    s = CP.meta(id_)
    px = s["px"]
    A, _ = CP.read(s)
    St = dict(p27=A[0], neun=A[1], nuclei=A[2])
    dapi = A[2]
    lab = np.load(CP.OUT / f"{id_}.npz")["grid_labels"]
    df, keep, extra = MN.segment_arrays(St, px, lab, MN.PRM, 1.0)
    lbl = extra["lbl"]
    d_igl, d_egl, _, _ = MN.fields_from_labels(lab, MN.PRM, 1.0)
    F = MR.section_field(id_)
    N = MR.nuclei_angles(id_, F, df[keep])        # v1 recomputed (the analysis tables are Cellpose-based from 2026-12-14)
    N = N[N.angle_lap_deg.notna()].set_index("label")
    H, W = dapi.shape
    # the other segmentations, their field angles, and how many v1 pieces each of their objects covers
    seg = {"v1": (df, keep, N, lbl, MN.PRM, None, extra)}
    for key, _, prm_name, cfg in VERS[1:]:
        prm = getattr(MN, prm_name)
        d2, k2, e2 = MN.segment_arrays(St, px, lab, prm, 1.0, inst=load_inst(id_, cfg) if cfg else None)
        N2 = MR.nuclei_angles(id_, F, d2[k2])
        N2 = N2[N2.angle_lap_deg.notna()].set_index("label")
        l2 = e2["lbl"]
        both = (lbl > 0) & (l2 > 0)                    # a v1 piece counts when >= half of it lies in the object
        ov = pd.DataFrame(dict(a=lbl[both], b=l2[both])).groupby(["a", "b"]).size().rename("n").reset_index()
        ov = ov[ov.n >= 0.5 * np.bincount(lbl.ravel())[ov.a.to_numpy()]]
        pieces = ov.groupby("b").size().to_dict()
        seg[key] = (d2, k2, N2, l2, prm, pieces, dict(merges=e2.get("merges", 0)))

    # DAPI for display: scaled on the ML (background p5 -> 0, ML nuclei p99.5 -> 1), IGL saturates
    ml_n = extra["Ln"] == 3
    lo, hi = np.percentile(dapi[ml_n], (5, 99.5))
    g8 = (np.clip((dapi - lo) / (hi - lo), 0, 1) ** 0.8 * 255).astype(np.uint8)
    # NeuN for display: linear (so the NeuN+ cut-off is one grey level), background p5 -> 0, ML p99.5 -> 1, IGL saturates
    neun = St["neun"]
    nlo, nhi = np.percentile(neun[ml_n], (5, 99.5))
    n8 = (np.clip((neun - nlo) / (nhi - nlo), 0, 1) * 255).astype(np.uint8)
    cut = float(np.clip((extra["neun_thr"] - nlo) / (nhi - nlo), 0, 1))
    out = PAGE / "img" / id_
    out.mkdir(parents=True, exist_ok=True)
    Image.fromarray(g8).reduce(OV).save(out / "overview.jpg", quality=85)
    Image.fromarray(n8).reduce(OV).save(out / "overview_neun.jpg", quality=85)
    near = ndi.binary_dilation(ml_n[::8, ::8], iterations=6)
    blocks = []
    for r in range(0, H, BLOCK):
        for c in range(0, W, BLOCK):
            if not near[r // 8:(r + BLOCK) // 8, c // 8:(c + BLOCK) // 8].any():
                continue
            Image.fromarray(g8[r:r + BLOCK, c:c + BLOCK]).save(out / f"b{r}_{c}.jpg", quality=82)
            Image.fromarray(n8[r:r + BLOCK, c:c + BLOCK]).save(out / f"n{r}_{c}.jpg", quality=82)
            blocks.append([r, c, min(BLOCK, H - r), min(BLOCK, W - c)])

    # ML zones on the label grid: 1 = margin (PCL zone / EGL edge), 2 = core
    zone = np.where(lab == 3, np.where((d_igl >= MC.PCL_UM) & (d_egl >= MC.EGL_UM), 2, 1), 0).astype(np.uint8)
    rgba = np.zeros(zone.shape + (4,), np.uint8)
    rgba[zone == 2] = (255, 214, 102, 255)
    rgba[zone == 1] = (180, 120, 255, 255)
    Image.fromarray(rgba).save(out / "zones.png", optimize=True)

    data, vinfo = {}, {}
    for key, (d_, k_, N_, l_, prm, pieces, e_) in seg.items():
        c_, r_, RR_ = call_lists(d_, k_, N_, l_, prm, pieces)
        mg_ = RR_[RR_.why.isin(["big", "irregular"])]
        data[key] = dict(calls=c_, rej=r_)
        vinfo[key] = dict(n_calls=len(c_), n_core=sum(c[3] == 0 for c in c_), n_rej=len(r_), n_merged=int(len(mg_)),
                          n_joined=sum(c[10] >= 2 for c in c_) if pieces is not None else 0)
        comp.append(core_measures(N_, id_, s, key))
        if key == "v1":
            mg = mg_

    # crowding (v1) by depth from the IGL: ML area, kept calls and objects thrown out as big / irregular
    dig = np.digitize(d_igl[lab == 3], DEPTH_BINS) - 1
    area = np.bincount(dig, minlength=len(DEPTH_BINS) - 1)[:len(DEPTH_BINS) - 1] * MN.G ** 2
    kc = np.bincount(np.digitize(N.d_igl_um, DEPTH_BINS) - 1, minlength=len(DEPTH_BINS))[:len(DEPTH_BINS) - 1]
    mc = np.bincount(np.digitize(mg.d_igl_um, DEPTH_BINS) - 1, minlength=len(DEPTH_BINS))[:len(DEPTH_BINS) - 1]
    for i in range(len(DEPTH_BINS) - 1):
        crowd.append(dict(section=id_, genotype=s["genotype"], depth=f"{DEPTH_BINS[i]:g}-{DEPTH_BINS[i + 1]:g}",
                          ml_area_um2=area[i], kept=kc[i], merged=mc[i]))
    info = dict(id=id_, genotype=s["genotype"], animal=s["animal"], px=px, H=H, W=W, ov=OV, grid=MN.G / px,
                blocks=blocks, ml_mm2=extra["ml_area_mm2"], neun_cut=round(cut, 3), vinfo=vinfo)
    (PAGE / "data" / id_).mkdir(parents=True, exist_ok=True)       # one file per segmentation, loaded when shown
    for key, d_ in data.items():
        (PAGE / "data" / id_ / f"{key}.json").write_text(json.dumps(d_, separators=(",", ":")))
    print(id_, f"{H}x{W}", len(blocks), "blocks;", "; ".join(
        f"{k} {v['n_calls']} calls, {v['n_merged']} big/irregular, {v['n_joined']} cover >=2 v1 pieces" for k, v in vinfo.items()), flush=True)
    return info


def main():
    PAGE.mkdir(parents=True, exist_ok=True)
    crowd, infos, comp = [], [], []
    for id_ in SECTIONS:
        infos.append(section(id_, crowd, comp))
    Cv = pd.DataFrame(comp)
    Cv.to_csv(PAGE / "seg_versions.csv", index=False)
    print(Cv.to_string(index=False))
    print(Cv.groupby(["version", "genotype"], sort=False)[["elongated", "radial_of_elongated", "tangential_of_elongated", "major_um_median"]]
          .agg(["min", "max"]).round(3).to_string())
    C = pd.DataFrame(crowd)
    C.to_csv(PAGE / "crowding.csv", index=False)
    g = C.groupby(["genotype", "depth"], sort=False)[["ml_area_um2", "kept", "merged"]].sum()
    g["kept_per_1000um2"] = (g.kept / g.ml_area_um2 * 1000).round(2)
    g["merged_per_1000um2"] = (g.merged / g.ml_area_um2 * 1000).round(2)
    g["merged_share"] = (g.merged / (g.merged + g.kept)).round(3)
    print(g.to_string())
    tpl = (Path(__file__).parent / "ml_calls_section_template.html").read_text()
    data = dict(collection=COLLECTION, pcl_um=MC.PCL_UM, egl_um=MC.EGL_UM, ecc=MC.ECC, sections=infos,
                versions=[dict(key=k, label=lb) for k, lb, _, _ in VERS], default="cp")
    (PAGE / "index.html").write_text(tpl.replace("/*DATA*/null", json.dumps(data, separators=(",", ":")).replace("<", "\\u003c")))
    tot = sum(f.stat().st_size for f in PAGE.rglob("*") if f.is_file())
    print(len(list(PAGE.rglob("*.*"))), "files,", round(tot / 1e6, 1), "MB ->", PAGE)


if __name__ == "__main__":
    main()
