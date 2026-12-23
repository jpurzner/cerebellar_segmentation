"""
"Metaneuron" for the NeuN response figure (2026-12-15; the user: "for the neun figure can you generate a metaneuron that
shows many of the neurons plus the orientation").

Every NeuN+ nucleus of the core ML (d_igl >= 15 um, d_egl >= 8 um, where the Laplace field is defined) on the 20x whole
sections is cut out of the raw image and turned into the local radial frame: the field line of the ML's Laplace field
(ml_radial.py) points straight up, towards the EGL / pia, and down towards the IGL. In that frame:
  - a gallery of single nuclei (DAPI + NeuN, the nucleus outline);
  - many outlines laid over each other;
  - the metaneuron: the share of nuclei covering each point (mean of the turned nucleus masks), per mouse, so its
    shape carries both the elongation and the orientation of the nuclei (radial elongated nuclei -> a tall shape,
    round or randomly turned ones -> a round one);
  - the long-axis angle to radial of the elongated nuclei (eccentricity >= 0.85), as a rose.

Nuclei: Cellpose-SAM on DAPI cut to the DAPI foreground (cellpose_ml.py, ml_nuclei.PRM_CP), the pipeline's tables
(outputs/pipeline/quant/ml_radial/<id>.csv.gz, label ids = ml_nuclei.instances_on_fg numbering).

    python3 scripts/metaneuron.py collect      # -> outputs/pipeline/quant/metaneuron/<id>.npz  (~1 min per section)
    python3 scripts/metaneuron.py figure       # -> figures/response/R5e_metaneuron.png|pdf|svg, R5e_stats.csv
    python3 scripts/metaneuron.py figure-neun  # -> figures/response/R5e_metaneuron_neun (the same nuclei, NeuN alone; mean NeuN)
"""
import sys
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402

OUT = CP.OUT / "quant" / "metaneuron"
HALF_UM, STEP_UM = 10.0, 0.25          # crop: +-10 um around the centroid, sampled every 0.25 um
NC = int(round(2 * HALF_UM / STEP_UM)) + 1
CORE_IGL, CORE_EGL, ECC = 15.0, 8.0, 0.85
KEEP_CROPS = 80                        # nuclei per section kept whole (gallery, outlines)


def frame(n):
    """offsets (um) of the crop grid: rows = along the field line (down = towards the IGL), columns = across it."""
    o = (np.arange(NC) - (NC - 1) / 2) * STEP_UM
    return np.meshgrid(o, o, indexing="ij")


def collect(ids=None):
    import cellpose_ml as CPL
    import ml_nuclei as MN
    import ml_radial as MR
    OUT.mkdir(parents=True, exist_ok=True)
    sec = pd.read_csv(CP.OUT / "sections.csv")
    ids = ids or sorted(sec[sec.imaging == "20x"].section)
    Y, X = frame(NC)
    for id_ in ids:
        s = CP.meta(id_)
        px = s["px"]
        A, _ = CP.read(s)
        lab = np.load(CP.OUT / f"{id_}.npz")["grid_labels"]
        ml, fg, lbl = MN.pipeline_instances(id_, A, lab, px)     # as the pipeline made them (same label ids)
        T = pd.read_csv(CP.OUT / "quant" / "ml_radial" / f"{id_}.csv.gz")
        # the table's label ids must be this numbering: centroids agree
        chk = T.sample(min(200, len(T)), random_state=0)
        cm = np.array(ndi.center_of_mass(np.ones_like(lbl), lbl, chk.label.to_numpy()))
        err = float(np.nanmax(np.hypot(cm[:, 0] - chk.r, cm[:, 1] - chk.c)))
        assert err < 0.01, (id_, err)
        T = T[T.neun_positive & (T.d_igl_um >= CORE_IGL) & (T.d_egl_um >= CORE_EGL) & T.angle_lap_deg.notna()].reset_index(drop=True)
        F = MR.section_field(id_)
        kr, kc = MR.fine_per_px(id_)
        fy, fx = T.r.to_numpy() * kr, T.c.to_numpy() * kc
        samp = lambda a: ndi.map_coordinates(np.nan_to_num(a), [fy, fx], order=0, mode="nearest")
        dr, dc = samp(F["ny"]), samp(F["nx"])                  # unit field line, EGL -> IGL, (row, col)
        nn = np.maximum(np.hypot(dr, dc), 1e-9)
        dr, dc = dr / nn, dc / nn
        pr, pc = -dc, dr                                       # across the field line (a proper rotation, not a mirror)
        dapi_ml, neun_ml = np.median(A[2][ml]), np.median(A[1][ml])
        n = len(T)
        sums = {k: np.zeros((2, NC, NC)) for k in ("mask", "dapi", "neun")}   # [all, elongated]
        cnt = np.zeros(2)
        ang = np.full(n, np.nan)
        rng = np.random.default_rng(zlib.crc32(id_.encode()))      # reproducible (str hash() changes per process)
        keep_idx = np.sort(rng.choice(n, min(KEEP_CROPS, n), replace=False))
        crops = {k: np.zeros((len(keep_idx), NC, NC), np.float16) for k in ("mask", "dapi", "neun")}
        for b0 in range(0, n, 400):
            sl = slice(b0, min(n, b0 + 400))
            k = np.arange(n)[sl]
            R = T.r.to_numpy()[sl, None, None] + (Y[None] * dr[sl, None, None] + X[None] * pr[sl, None, None]) / px
            C = T.c.to_numpy()[sl, None, None] + (Y[None] * dc[sl, None, None] + X[None] * pc[sl, None, None]) / px
            co = [R.ravel(), C.ravel()]
            L = ndi.map_coordinates(lbl, co, order=0, mode="constant").reshape(R.shape)
            M = (L == T.label.to_numpy()[sl, None, None]).astype(np.float32)
            D = ndi.map_coordinates(A[2], co, order=1, mode="constant").reshape(R.shape) / dapi_ml
            Nn = ndi.map_coordinates(A[1], co, order=1, mode="constant").reshape(R.shape) / neun_ml
            el = T.eccentricity.to_numpy()[sl] >= ECC
            for j, sel in enumerate((np.ones(len(k), bool), el)):
                sums["mask"][j] += M[sel].sum(0)
                sums["dapi"][j] += D[sel].sum(0)
                sums["neun"][j] += Nn[sel].sum(0)
                cnt[j] += sel.sum()
            # long-axis angle in the turned frame, from the mask itself: phi from the row (radial) axis, + towards +columns
            w = M.sum((1, 2))
            rb = (M * Y[None]).sum((1, 2)) / w
            cb = (M * X[None]).sum((1, 2)) / w
            vr = (M * (Y[None] - rb[:, None, None]) ** 2).sum((1, 2))
            vc = (M * (X[None] - cb[:, None, None]) ** 2).sum((1, 2))
            cv = (M * (Y[None] - rb[:, None, None]) * (X[None] - cb[:, None, None])).sum((1, 2))
            ang[k] = np.degrees(0.5 * np.arctan2(2 * cv, vr - vc))
            hit = np.isin(keep_idx, k)
            pos = keep_idx[hit] - b0
            for nm, arr in (("mask", M), ("dapi", D), ("neun", Nn)):
                crops[nm][hit] = arr[pos].astype(np.float16)
        T["angle_frame_deg"] = ang
        dev = np.abs(np.abs(ang) - T.angle_lap_deg.to_numpy())
        print(id_, s["genotype"], n, "core NeuN+;", int(cnt[1]), "elongated;", f"| |frame angle| vs field angle: median diff {np.median(dev[T.eccentricity >= ECC]):.2f} deg",
              flush=True)
        np.savez_compressed(OUT / f"{id_}.npz", **{f"sum_{k}": v for k, v in sums.items()}, count=cnt, keep_idx=keep_idx,
                            **{f"crop_{k}": v for k, v in crops.items()}, step_um=STEP_UM, half_um=HALF_UM)
        T[["label", "r", "c", "eccentricity", "major_um", "minor_um", "angle_lap_deg", "angle_frame_deg", "section", "animal", "genotype"]].to_csv(
            OUT / f"{id_}.csv.gz", index=False)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "collect"
    if what == "collect":
        collect(sys.argv[2:] or None)
    elif what == "figure":
        import metaneuron_figure as MF
        MF.main()
    elif what == "figure-neun":
        import metaneuron_figure as MF
        MF.neun_only()
