"""
Single NeuN+ cells at the inner EGL / ML junction: how many line up at the bottom of the EGL and how many have moved out
into the ML (2026-12-31; the user: "can you attempt single cell segmentation of the neun + cells in the inner egl to
estimate the number that are lining up versus that are moving out into the ML").

Three steps, two Pythons (the cellpose venv has no project code):

    python3 scripts/junction_cells.py prep [--pilot]        # main env: straightened junction bands -> outputs/pipeline/junction/cells/strips_<id>.npz
    ~/envs/cellpose/bin/python scripts/junction_cells.py seg [--pilot]   # venv: Cellpose-SAM on DAPI -> cells/masks_<id>.npz
    python3 scripts/junction_cells.py measure [--pilot]     # main env: nuclei with NeuN, depth, place -> cells/cells_<id>.csv.gz, cells/sections.csv

Why the band is resampled: at 20x a granule nucleus is ~11 px across and Cellpose found only about a third of the
nuclei in the dense EGL on the native image (junction_neun.py docstring). Here the band from 25 um above to 50 um below
the DAPI line is resampled along the measuring columns at 0.25 um (2x the native pixel), so nuclei are ~22 px across,
and the band comes out straightened (depth from the DAPI line on one axis, distance along the surface on the other).
Columns as junction_neun.py (counted, not damaged, >= 10 um EGL, >= 20 um ML); DAPI line as junction_row.py (the DAPI
edge's +-25 um running line). --pilot: only the 100 um windows of the close-up sheet (closeup_windows.csv).
"""
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUTC = ROOT / "outputs/pipeline/junction/cells"
STEP_UM = 0.25
DZ = np.arange(-25.0, 50.0 + 1e-9, STEP_UM)


def tag(pilot):
    return "_pilot" if pilot else ""


# ---------------------------------------------------------------------------------------------- prep (main env)
def prep(pilot=False):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import pandas as pd
    from scipy import ndimage as ndi
    import cerebellum_pipeline as CP
    import junction_closeups as JC
    import junction_row as R
    import junction_shape as JS
    import ml_nuclei as MN
    OUTC.mkdir(parents=True, exist_ok=True)
    q = pd.read_csv(CP.QOUT / "sections.csv")
    ids = list(q[q.imaging == "20x"].section)
    if pilot:
        W = pd.read_csv(JC.OUT / "closeup_windows.csv", index_col=0).windows_cols.apply(eval).to_dict()
        ids = list(W)
    plan = []
    for id_ in ids:
        D = JC.section_data(id_)                                  # strip, blocks + residuals, DAPI line, curated, images
        T, ref = D["T"], D["ref"]
        kap, _ = JS.column_shape(T, id_)
        if pilot:
            runs = W[id_]
        else:
            runs = R.runs(T["use"] & np.isfinite(ref), T["piece"])
        Z = T["Z"]
        X = Z["X"].astype(np.float64)
        fy, fx = MN.grid_per_px(Z["grid_labels"].shape, D["rel"].shape)
        out = dict(dz=DZ, step_um=STEP_UM)
        for k, (j0, j1) in enumerate(runs):
            jj = np.arange(j0, j1 - 1 + 1e-9, STEP_UM / CP.STEP)
            r = np.interp(jj, np.arange(j0, j1), ref[j0:j1]) / CP.STEP
            K = r[None, :] + DZ[:, None] / CP.STEP
            Jm = np.broadcast_to(jj[None, :], K.shape)
            gr = ndi.map_coordinates(X[..., 0], [Jm, K], order=1) / fy
            gc = ndi.map_coordinates(X[..., 1], [Jm, K], order=1) / fx
            for nm, im in (("dapi", D["drel"]), ("neun", D["rel"])):
                out[f"s{k}_{nm}"] = ndi.map_coordinates(im, [gr, gc], order=1).astype(np.float16)
            out[f"s{k}_cols"] = np.array([j0, j1])
            out[f"s{k}_native_rc"] = np.stack([gr[::8, ::8], gc[::8, ::8]]).astype(np.float32)   # for drawing on the panorama
        # per column: segmented EGL border, NeuN edge (per block), curated flag, curvature, all relative to the DAPI line
        d = D["d"]
        e_cols = np.full(len(ref), np.nan)
        e_line = np.full(len(ref), np.nan)
        for _, b in d.dropna(subset=["NeuN_edge"]).iterrows():
            c0 = int(b.col) - 3
            e_cols[c0:c0 + 6] = b.NeuN_edge
            e_line[c0:c0 + 6] = b.NeuN_edge - b.NeuN_res if np.isfinite(b.NeuN_res) else np.nan
        out.update(ref=ref, eb_rel=T["eb"] * CP.STEP - ref, ebs_rel=T["ebs"] * CP.STEP - ref, neun_edge_rel=e_cols - ref,
                   neun_line_rel=e_line - ref, curated=D["cur"], kappa=kap, use=T["use"])
        np.savez_compressed(OUTC / f"strips_{id_}{tag(pilot)}.npz", **out)
        n_px = sum(out[f"s{k}_dapi"].size for k in range(len(runs)))
        plan.append(dict(id=id_, file=str(OUTC / f"strips_{id_}{tag(pilot)}.npz"), stretches=len(runs)))
        print(f"{id_}: {len(runs)} stretches, {n_px / 1e6:.1f} Mpx", flush=True)
        del D
    (OUTC / f"plan{tag(pilot)}.json").write_text(json.dumps(plan, indent=1))


# ---------------------------------------------------------------------------------------------- seg (cellpose venv)
CFGS = ("dapi", "dapi_neun", "neun")


def seg(pilot=False, cfg="dapi"):
    """Cellpose-SAM on the band: DAPI alone, NeuN + DAPI (two channels), or NeuN alone."""
    import time
    from cellpose import models
    plan = json.loads((OUTC / f"plan{tag(pilot)}.json").read_text())
    model = models.CellposeModel(gpu=True)
    sfx = "" if cfg == "dapi" else f"_{cfg}"
    for p in plan:
        outp = OUTC / f"masks_{p['id']}{tag(pilot)}{sfx}.npz"
        if outp.exists():
            continue
        Z = np.load(p["file"])
        t = time.time()
        M, n = {}, 0
        for k in range(p["stretches"]):
            d_ = Z[f"s{k}_dapi"].astype(np.float32)
            n_ = Z[f"s{k}_neun"].astype(np.float32)
            if cfg == "dapi":
                x, ca = d_, None
            elif cfg == "neun":
                x, ca = n_, None
            else:
                x, ca = np.stack([n_, d_, np.zeros_like(d_)], -1), -1
            m, _, _ = model.eval(x, channel_axis=ca, diameter=None, batch_size=16)
            M[f"s{k}"] = m.astype(np.uint32)
            n += int(m.max())
        np.savez_compressed(outp, **M)
        print(p["id"], n, "objects", f"{(time.time() - t) / 60:.1f} min", flush=True)


# ---------------------------------------------------------------------------------------------- measure (main env)
NEUN_THR = 1.44              # the nucleus cut-off of the paper (ml_nuclei.PRM_CP2): >= 30 % of the nucleus above 1.44 x bg
AREA_UM2 = (8.0, 90.0)


def measure(pilot=False):
    import pandas as pd
    from skimage.measure import regionprops_table
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import cerebellum_pipeline as CP
    plan = json.loads((OUTC / f"plan{tag(pilot)}.json").read_text())
    rows = []
    for p in plan:
        id_ = p["id"]
        s = CP.meta(id_)
        Z = np.load(p["file"])
        Mk = np.load(OUTC / f"masks_{id_}{tag(pilot)}.npz")
        cells = []
        for k in range(p["stretches"]):
            m = Mk[f"s{k}"]
            neun = Z[f"s{k}_neun"].astype(np.float32)
            dapi = Z[f"s{k}_dapi"].astype(np.float32)
            j0, j1 = Z[f"s{k}_cols"]
            if m.max() == 0:
                continue
            t = pd.DataFrame(regionprops_table(m, intensity_image=np.stack([neun, dapi, (neun >= NEUN_THR).astype(np.float32)], -1),
                                               properties=("label", "area", "centroid", "eccentricity", "orientation",
                                                           "axis_major_length", "axis_minor_length", "solidity", "intensity_mean")))
            t = t.rename(columns={"intensity_mean-0": "neun_rel", "intensity_mean-1": "dapi_rel", "intensity_mean-2": "neun_pos_frac",
                                  "centroid-0": "rr", "centroid-1": "cc"})
            t["area_um2"] = t.area * STEP_UM ** 2
            t["z_um"] = DZ[0] + t.rr * STEP_UM                                 # depth from the DAPI line (+ = towards the ML)
            t["col"] = np.clip(np.round(j0 + t.cc * STEP_UM / CP.STEP).astype(int), j0, j1 - 1)
            t["x_um"] = j0 * CP.STEP + t.cc * STEP_UM                          # along the surface
            t["stretch"] = k
            # touches the band's top or bottom: cut, not counted
            H = m.shape[0]
            top = np.unique(m[0]); bot = np.unique(m[H - 1])
            t["edge_cut"] = t.label.isin(np.r_[top, bot][np.r_[top, bot] > 0])
            cells.append(t)
        c = pd.concat(cells, ignore_index=True)
        c["eb_rel"] = Z["eb_rel"][c.col]                       # segmented EGL / ML border, um below the DAPI line
        c["neun_edge_rel"] = Z["neun_edge_rel"][c.col]          # NeuN edge of the column's 12 um block
        c["neun_line_rel"] = Z["neun_line_rel"][c.col]
        c["curated"] = Z["curated"][c.col]
        c["kappa"] = Z["kappa"][c.col]
        c["neun_pos"] = c.neun_pos_frac >= 0.3
        c["kept"] = (c.area_um2 >= AREA_UM2[0]) & (c.area_um2 <= AREA_UM2[1]) & ~c.edge_cut & (c.solidity >= 0.7)
        c = c.assign(section=id_, animal=s["animal"], genotype=s["genotype"])
        c.to_csv(OUTC / f"cells_{id_}{tag(pilot)}.csv.gz", index=False)
        length_mm = sum((Z[f"s{k}_dapi"].shape[1]) * STEP_UM for k in range(p["stretches"])) / 1000
        k_ = c[c.kept]
        r = dict(section=id_, animal=s["animal"], genotype=s["genotype"], length_mm=round(length_mm, 3), objects=len(c), kept=len(k_))
        for lo, hi in ((-25, -12), (-12, 0), (0, 6), (6, 15), (15, 25), (25, 40)):
            b = k_[(k_.z_um >= lo) & (k_.z_um < hi)]
            band_mm2 = length_mm * (hi - lo) / 1000
            r[f"dens_{lo}_{hi}"] = len(b) / band_mm2
            r[f"area_{lo}_{hi}"] = b.area_um2.median()
            r[f"pos_{lo}_{hi}"] = b.neun_pos.mean()
        rows.append(r)
        print(f"{id_} {s['genotype']:3s} {length_mm:6.2f} mm  kept {len(k_)}/{len(c)}  density (k/mm2) by depth from the DAPI line "
              + " ".join(f"[{a},{b}) {r[f'dens_{a}_{b}'] / 1000:5.1f}" for a, b in ((-25, -12), (-12, 0), (0, 6), (6, 15), (15, 25), (25, 40)))
              + "  | median area " + " ".join(f"{r[f'area_{a}_{b}']:.0f}" for a, b in ((-25, -12), (-12, 0), (6, 15)))
              + "  | NeuN+ share " + " ".join(f"{r[f'pos_{a}_{b}']:.2f}" for a, b in ((-25, -12), (-12, 0), (0, 6), (6, 15), (15, 25))),
              flush=True)
    import pandas as pd
    pd.DataFrame(rows).to_csv(OUTC / f"sections{tag(pilot)}.csv", index=False)


# ================================================================================================ nuclear centres (main method)
# Cellpose on the band (DAPI, NeuN + DAPI or NeuN alone) still merged the dense EGL nuclei (pilot: 7-16k / mm2 in the EGL,
# median 32-64 um2, larger in the cKO), so nuclei are found as centres instead: blobs of DAPI at the nuclear scale
# (Laplacian of Gaussian, sigma 1.5 um, peaks >= 3.5 um apart), kept if DAPI at the centre is >= 1.5 x the local ML
# background and the blob response >= 0.3 (the pilot: spots inside Cellpose nuclei in the ML have DAPI 2.9 x and
# response 0.9; neuropil maxima 0.8 x and 0.02). EGL: ~30k / mm2, nearest neighbour 6.4 um, alike in WT and cKO.
# NeuN+: the paper's rule on a disk of 2 um radius at the centre (>= 30 % of it >= 1.44 x the local ML background).
SIG_UM, MIN_SEP_UM, DAPI_MIN, LOG_MIN, DISK_UM = 1.5, 3.5, 1.5, 0.3, 2.0
ZONES = {"row": "the bottom 10 um of the dense EGL (-10 to 0 um from the DAPI line)",
         "trans": "the rest of the segmented EGL (0 um to the EGL / ML border)",
         "ml": "the first 25 um of the ML (below the segmented EGL / ML border)"}


def disk(r_px):
    y, x = np.mgrid[-r_px:r_px + 1, -r_px:r_px + 1]
    k = (x * x + y * y <= r_px * r_px).astype(np.float32)
    return k / k.sum()


def centres(dapi, neun):
    from scipy import ndimage as ndi
    from skimage.feature import peak_local_max
    s = SIG_UM / STEP_UM
    L = -ndi.gaussian_laplace(dapi, s) * s * s
    pk = peak_local_max(L, min_distance=int(MIN_SEP_UM / STEP_UM), threshold_abs=LOG_MIN, exclude_border=False)
    ds = ndi.gaussian_filter(dapi, 0.75 / STEP_UM)
    kd = disk(int(round(DISK_UM / STEP_UM)))
    pos = ndi.convolve((neun >= NEUN_THR).astype(np.float32), kd, mode="nearest")
    nm = ndi.convolve(neun, kd, mode="nearest")
    r, c = pk[:, 0], pk[:, 1]
    ok = ds[r, c] >= DAPI_MIN
    r, c = r[ok], c[ok]
    return dict(rr=r, cc=c, dapi=ds[r, c], log=L[r, c], neun_frac=pos[r, c], neun_mean=nm[r, c])


def run():
    import pandas as pd
    from scipy import ndimage as ndi
    from scipy.spatial import cKDTree
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import cerebellum_pipeline as CP
    import junction_closeups as JCl
    import junction_row as R
    import junction_shape as JS
    import ml_nuclei as MN
    OUTC.mkdir(parents=True, exist_ok=True)
    q = pd.read_csv(CP.QOUT / "sections.csv")
    rows, H = [], {}
    zb = np.arange(-20, 36.1, 2.0)
    for id_ in list(q[q.imaging == "20x"].section):
        s = CP.meta(id_)
        D = JCl.section_data(id_)
        T, ref = D["T"], D["ref"]
        kap, _ = JS.column_shape(T, id_)
        Z = T["Z"]
        X = Z["X"].astype(np.float64)
        fy, fx = MN.grid_per_px(Z["grid_labels"].shape, D["rel"].shape)
        eb_rel = T["eb"] * CP.STEP - ref
        cells, length = [], 0.0
        covered = np.zeros(len(ref), bool)                     # columns actually searched (inside a straightened run,
        for k, (j0, j1) in enumerate(R.runs(T["use"] & np.isfinite(ref), T["piece"])):   # minus 4 um at each end)
            covered[j0 + 2:j1 - 3] = True
            jj = np.arange(j0, j1 - 1 + 1e-9, STEP_UM / CP.STEP)
            r = np.interp(jj, np.arange(j0, j1), ref[j0:j1]) / CP.STEP
            K = r[None, :] + DZ[:, None] / CP.STEP
            Jm = np.broadcast_to(jj[None, :], K.shape)
            gr = ndi.map_coordinates(X[..., 0], [Jm, K], order=1) / fy
            gc = ndi.map_coordinates(X[..., 1], [Jm, K], order=1) / fx
            dap = ndi.map_coordinates(D["drel"], [gr, gc], order=1)
            neu = ndi.map_coordinates(D["rel"], [gr, gc], order=1)
            c = centres(dap, neu)
            t = pd.DataFrame(c)
            t["z_um"] = DZ[0] + t.rr * STEP_UM
            t["col"] = np.clip(np.round(j0 + t.cc * STEP_UM / CP.STEP).astype(int), j0, j1 - 1)
            t["x_um"] = j0 * CP.STEP + t.cc * STEP_UM
            t["stretch"] = k
            t["native_r"], t["native_c"] = gr[t.rr, t.cc], gc[t.rr, t.cc]
            m_ = (t.z_um >= DZ[0] + 4) & (t.z_um <= DZ[-1] - 4) & (t.cc * STEP_UM >= 4) & (t.cc * STEP_UM <= (dap.shape[1] - 1) * STEP_UM - 4)
            t = t[m_]
            if len(t) > 1:
                t["nn_um"] = cKDTree(np.c_[t.z_um, t.x_um]).query(np.c_[t.z_um, t.x_um], k=2)[0][:, 1]
            cells.append(t)
            length += (dap.shape[1] * STEP_UM - 8) / 1000
        c = pd.concat(cells, ignore_index=True)
        c["eb_rel"] = eb_rel[c.col]
        c["curated"] = D["cur"][c.col]
        c["kappa"] = kap[c.col]
        c["neun_pos"] = c.neun_frac >= 0.3
        c["zone"] = np.select([(c.z_um >= -10) & (c.z_um < 0), (c.z_um >= 0) & (c.z_um < c.eb_rel),
                               (c.z_um >= c.eb_rel) & (c.z_um < c.eb_rel + 25)], ["row", "trans", "ml"], "")
        # the ML zone needs the band to reach 25 um below the border: columns whose border is deeper are not counted there
        c.loc[(c.zone == "ml") & (c.eb_rel + 25 > DZ[-1] - 4), "zone"] = "ml_cut"
        c = c.assign(section=id_, animal=s["animal"], genotype=s["genotype"])
        c.to_csv(OUTC / f"centres_{id_}.csv.gz", index=False)
        # per section, for all measured columns and for the curated crops
        # lengths (and counts) over the searched columns only: the earlier version divided by every measured column,
        # including those outside the >= 100 um runs, which inflated the length more in the more fragmented sections
        c = c[covered[c.col]]
        for subset, cm in (("all", covered.copy()), ("curated", covered & D["cur"])):
            cc = c[cm[c.col]]
            Lmm = cm.sum() * CP.STEP / 1000
            if Lmm < 0.3:
                continue
            ml_ok = (eb_rel + 25 <= DZ[-1] - 4) & cm
            Lml = ml_ok.sum() * CP.STEP / 1000
            r_ = dict(section=id_, animal=s["animal"], genotype=s["genotype"], imaging="20x", subset=subset, length_mm=round(Lmm, 3),
                      ml_length_mm=round(Lml, 3), border_below_dapi_um=float(np.nanmedian(eb_rel[cm])))
            for zn in ("row", "trans", "ml"):
                z = cc[cc.zone == zn]
                L_ = Lml if zn == "ml" else Lmm
                r_[f"{zn}_nuclei_per_mm"] = len(z) / L_
                r_[f"{zn}_pos_per_mm"] = z.neun_pos.sum() / L_
                r_[f"{zn}_pos_share"] = z.neun_pos.mean()
            # NeuN+ in the ML per mm relative to all NeuN+ near the junction, each zone per mm of its own length
            tot = r_["row_pos_per_mm"] + r_["trans_pos_per_mm"] + r_["ml_pos_per_mm"]
            r_["out_fraction"] = r_["ml_pos_per_mm"] / tot
            r_["below_row_fraction"] = (r_["trans_pos_per_mm"] + r_["ml_pos_per_mm"]) / tot
            egl = cc[(cc.z_um >= -20) & (cc.z_um < 0)]
            r_["egl_density_k_mm2"] = len(egl) / (Lmm * 20 / 1000) / 1000
            r_["egl_nn_um"] = egl.nn_um.median()
            mlc = cc[(cc.zone == "ml")]
            r_["ml_density_k_mm2"] = len(mlc) / (Lml * 25 / 1000) / 1000
            rows.append(r_)
            # depth histograms (per mm of surface per 2 um): NeuN+ and all, from the DAPI line and from the border
            for nm_, v in (("dapi", cc.z_um), ("border", cc.z_um - cc.eb_rel)):
                H[f"{id_}_{subset}_{nm_}_pos"] = np.histogram(v[cc.neun_pos], zb)[0] / Lmm
                H[f"{id_}_{subset}_{nm_}_all"] = np.histogram(v, zb)[0] / Lmm
        a = [x for x in rows if x["section"] == id_ and x["subset"] == "all"][0]
        print(f"{id_} {s['genotype']:3s} {a['length_mm']:5.1f} mm  EGL {a['egl_density_k_mm2']:.1f}k/mm2 nn {a['egl_nn_um']:.1f}  ML {a['ml_density_k_mm2']:.1f}k/mm2 | "
              f"NeuN+ per mm: row {a['row_pos_per_mm']:.0f} ({a['row_pos_share']:.2f} of nuclei)  rest of EGL {a['trans_pos_per_mm']:.0f} "
              f"({a['trans_pos_share']:.2f})  ML 0-25 {a['ml_pos_per_mm']:.0f} ({a['ml_pos_share']:.2f})  out fraction {a['out_fraction']:.3f}", flush=True)
        del D
    pd.DataFrame(rows).to_csv(OUTC / "centres_sections.csv", index=False)
    np.savez_compressed(OUTC / "centres_hist.npz", zb=zb, **H)


CMEAS = [("row_pos_per_mm", "NeuN+ nuclei in the row (bottom 10 um of the dense EGL), per mm"),
         ("trans_pos_per_mm", "NeuN+ nuclei in the rest of the segmented EGL, per mm"),
         ("ml_pos_per_mm", "NeuN+ nuclei in the first 25 um of the ML, per mm"),
         ("out_fraction", "share of the junction's NeuN+ nuclei that are in the ML"),
         ("below_row_fraction", "share of the junction's NeuN+ nuclei below the row"),
         ("row_pos_share", "NeuN+ share of the row's nuclei"), ("trans_pos_share", "NeuN+ share, rest of the EGL"),
         ("ml_pos_share", "NeuN+ share, first 25 um of the ML"),
         ("row_nuclei_per_mm", "nuclei in the row, per mm"), ("trans_nuclei_per_mm", "nuclei in the rest of the EGL, per mm"),
         ("ml_nuclei_per_mm", "nuclei in the first 25 um of the ML, per mm"),
         ("egl_density_k_mm2", "EGL nuclear density (k / mm2), detection check"), ("egl_nn_um", "EGL nearest-neighbour distance (um)"),
         ("ml_density_k_mm2", "ML nuclear density (k / mm2)"), ("border_below_dapi_um", "segmented border below the DAPI line (um)")]


def stats():
    import pandas as pd
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import figstyle as S
    from ml_radial import crawford_howell
    d = pd.read_csv(OUTC / "centres_sections.csv")
    d["slide"] = d.section.str[1]
    out = []
    for sub, q in d.groupby("subset"):
        for m, lab in CMEAS:
            am = S.animal_means(q, m)
            w = am[am.genotype == "WT"][m].iloc[0]
            k = am[am.genotype == "cKO"][m]
            n_above = sum(int((g[g.genotype == "cKO"][m] > g[g.genotype == "WT"][m].iloc[0]).sum()) for _, g in q.groupby("slide")
                          if (g.genotype == "WT").any())
            out.append(dict(subset=sub, measure=m, label=lab, wt=w, cko_min=k.min(), cko_max=k.max(), cko_mean=k.mean(),
                            p_ch=crawford_howell(w, k.values)[1], same_slide=f"{n_above}/{int((q.genotype == 'cKO').sum())}"))
    o = pd.DataFrame(out)
    o.to_csv(OUTC / "centres_stats.csv", index=False)
    with pd.option_context("display.width", 220, "display.max_colwidth", 70):
        print(o.round(4).to_string(index=False))
    return o


def figure():
    import matplotlib.pyplot as plt
    import pandas as pd
    from scipy import ndimage as ndi
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    import figstyle as S
    import junction_closeups as JCl
    import junction_row as R
    from ml_radial import crawford_howell
    S.FIG = JCl.FIGD
    d = pd.read_csv(OUTC / "centres_sections.csv")
    Hh = np.load(OUTC / "centres_hist.npz")
    W = pd.read_csv(JCl.OUT / "closeup_windows.csv", index_col=0).windows_cols.apply(eval).to_dict()
    fig = plt.figure(figsize=(7.1, 9.8))
    gs = fig.add_gridspec(4, 1, height_ratios=[2.6, 1.25, 1.45, 1.45], hspace=0.62, left=0.08, right=0.98, top=0.95, bottom=0.045)
    ga = gs[0].subgridspec(2, 2, hspace=0.32, wspace=0.1)
    zcol = {"row": "#ffc800", "trans": "#ff8c00", "ml": "#ff4fd8"}
    dz = np.arange(-25.0, 40.01, 0.5)
    img_axes = []
    for i, (id_, gt) in enumerate((("s3_3", "WT"), ("s3_5", "cKO"))):
        D = JCl.section_data(id_)
        j0, j1 = W[id_][0]
        (nr, dr), jj = R.straighten(D["T"], D["ref"], j0, j1, (D["rel"], D["drel"]), D["rel"].shape, dz)
        nr, dr = ndi.zoom(nr, 2, order=1), ndi.zoom(dr, 2, order=1)
        c = pd.read_csv(OUTC / f"centres_{id_}.csv.gz")
        c = c[(c.col >= j0) & (c.col < j1 - 1)]
        x = c.x_um - j0 * 2.0
        w_ = nr.shape[1] * 0.25
        eb = D["T"]["eb"][j0:j1] * 2.0 - D["ref"][j0:j1]
        for r, (img, rng, nm) in enumerate(((nr, (0.8, 2.6), "NeuN"), (dr, (0.5, np.percentile(dr, 99.5)), "DAPI"))):
            ax = fig.add_subplot(ga[r, i])
            img_axes.append(ax)
            ax.imshow(img, cmap="gray", vmin=rng[0], vmax=rng[1], extent=(0, w_, dz[-1], dz[0]), interpolation="bilinear", aspect="equal")
            ax.axhline(0, color="#00e5ff", lw=0.6, ls=(0, (1, 1.2)))
            ax.plot((np.arange(j1 - j0) * 2.0), eb, color="white", lw=0.7, ls=(0, (3, 2)))
            if nm == "NeuN":
                neg = c[~c.neun_pos]
                ax.scatter(neg.x_um - j0 * 2.0, neg.z_um, s=3, facecolor="none", edgecolor="#9fd3ff", linewidths=0.4)
                for zn, col in zcol.items():
                    q = c[c.neun_pos & (c.zone == zn)]
                    ax.scatter(q.x_um - j0 * 2.0, q.z_um, s=9, facecolor="none", edgecolor=col, linewidths=0.8)
            else:
                ax.scatter(x, c.z_um, s=2.5, color="#ff3b30", linewidths=0)
            ax.set_xlim(0, w_)
            ax.set_ylim(dz[-1], dz[0])
            ax.set_xticks([])
            ax.set_yticks([-20, -10, 0, 10, 20, 30])
            ax.tick_params(labelsize=5.5, length=2)
            ax.grid(False)
            ax.set_ylabel("µm from DAPI line" if i == 0 else "", fontsize=5.5)
            ax.set_title(f"{'ABCD'[2 * r + i]}  {gt} {id_}: {nm}" + (" with NeuN+ / NeuN− centres" if nm == "NeuN" else ", every nuclear centre found"),
                         loc="left", fontsize=6.3, color=S.COL[gt], pad=2)
        del D
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], marker="o", ls="", mfc="none", mec=zcol["row"], label="NeuN+ in the row (bottom 10 µm of dense EGL)"),
                        Line2D([], [], marker="o", ls="", mfc="none", mec=zcol["trans"], label="NeuN+, rest of segmented EGL"),
                        Line2D([], [], marker="o", ls="", mfc="none", mec=zcol["ml"], label="NeuN+ in the ML (0–25 µm)"),
                        Line2D([], [], marker="o", ls="", mfc="none", mec="#9fd3ff", ms=3, label="NeuN−"),
                        Line2D([], [], color="#00e5ff", ls=":", label="DAPI line"), Line2D([], [], color=S.MUTED, ls="--", label="segmented EGL/ML border")],
               loc="upper center", bbox_to_anchor=(0.5, min(a.get_position().y0 for a in img_axes) - 0.003), ncol=3, fontsize=5.8)
    # E, F: depth profiles of NeuN+ nuclei per mm
    gb = gs[1].subgridspec(1, 2, wspace=0.3)
    zb = Hh["zb"]
    zc = 0.5 * (zb[1:] + zb[:-1])
    for i, (ref, ttl) in enumerate((("dapi", "E  NeuN+ nuclei by depth from the DAPI line"), ("border", "F  … and from the segmented EGL/ML border"))):
        ax = fig.add_subplot(gb[i])
        for a, g in d[d.subset == "all"].groupby("animal"):
            ax.plot(zc, np.mean([Hh[f"{sid}_all_{ref}_pos"] for sid in g.section], 0) / 2.0, color=S.COL[g.genotype.iloc[0]], lw=1.0)
        ax.axvline(0, color=S.MUTED, lw=0.6, ls=":")
        ax.set_xlabel("µm (− EGL, + towards the ML)")
        ax.set_ylabel("NeuN+ nuclei per mm per µm")
        ax.set_title(ttl, loc="left", fontweight="bold")
    pan = [("row_pos_per_mm", "G  NeuN+ in the row", "per mm of surface", "{:.0f}"),
           ("trans_pos_per_mm", "H  NeuN+, rest of EGL", "per mm of surface", "{:.0f}"),
           ("ml_pos_per_mm", "I  NeuN+ in the ML (0–25 µm)", "per mm of surface", "{:.0f}"),
           ("out_fraction", "J  Share in the ML", "ML / (row + rest + ML)", "{:.2f}"),
           ("row_pos_share", "K  NeuN+ share of the row", "share of nuclei", "{:.2f}"),
           ("egl_density_k_mm2", "L  EGL nuclei found (check)", "thousand per mm²", "{:.0f}")]
    q = d[d.subset == "curated"]
    for r in range(2):
        gr = gs[2 + r].subgridspec(1, 3, wspace=0.55)
        for cidx in range(3):
            m, ttl, yl, fm = pan[3 * r + cidx]
            ax = fig.add_subplot(gr[cidx])
            S.group_dots(ax, q, m, ylabel=yl, title=ttl, fmt=fm, pooled=True, test=False)
            am = S.animal_means(q, m)
            p = crawford_howell(am[am.genotype == "WT"][m].iloc[0], am[am.genotype == "cKO"][m].values)[1]
            y0, y1 = ax.get_ylim()
            ax.set_ylim(y0, y1 + 0.18 * (y1 - y0))
            ax.text(0.5, 0.98, f"C–H {S.fmt_p(p)}", transform=ax.transAxes, ha="center", va="top", fontsize=6, color=S.INK2)
    fig.text(0.08, 0.008, "G–L: curated straight crops (20x, 1 WT mouse, 4 cKO mice); E, F: all measured columns.", fontsize=6.3, color=S.INK2)
    S.legend_groups(fig, y=0.997, litters=("20x",))
    S.save(fig, "junction_cells", dpi=300)


if __name__ == "__main__":
    a = sys.argv[1:]
    pilot = "--pilot" in a
    if a[0] == "seg":
        seg(pilot, next((c for c in CFGS if f"--{c}" in a), "dapi"))
    elif a[0] in ("run", "stats", "figure"):
        {"run": run, "stats": stats, "figure": figure}[a[0]]()
    else:
        {"prep": prep, "measure": measure}[a[0]](pilot)
