"""
Outline of every metaneuron nucleus (2026-12-20), in the metaneuron's turned frame, for the "all nuclei overlapping"
panel. metaneuron.py kept whole crops for 80 nuclei per section only; this traces every nucleus of its table
(outputs/pipeline/quant/metaneuron/<id>.csv.gz: core-ML NeuN+ nuclei, 20x) from the same Cellpose objects and turns
it the same way (local field line vertical, EGL up), as a polygon in um:

    Y = offset . field line (down = towards the IGL), X = offset . across it   (metaneuron.collect's frame)

    python3 scripts/metaneuron_outlines.py [ids...]   # -> outputs/pipeline/quant/metaneuron/outlines_<id>.npz

Check: the polygons of the 80 kept nuclei are filled on the crop grid and compared with metaneuron's crop masks
(IoU per nucleus, printed).
"""
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import metaneuron as MT  # noqa: E402


def trace(id_):
    import ml_nuclei as MN
    import ml_radial as MR
    from skimage.measure import find_contours
    t0 = time.time()
    s = CP.meta(id_)
    px = s["px"]
    A, _ = CP.read(s)
    lab = np.load(CP.OUT / f"{id_}.npz")["grid_labels"]
    _, _, lbl = MN.pipeline_instances(id_, A, lab, px)
    del A
    T = pd.read_csv(MT.OUT / f"{id_}.csv.gz")
    F = MR.section_field(id_)
    kr, kc = MR.fine_per_px(id_)
    fy, fx = T.r.to_numpy() * kr, T.c.to_numpy() * kc
    samp = lambda a: ndi.map_coordinates(np.nan_to_num(a), [fy, fx], order=0, mode="nearest")
    dr, dc = samp(F["ny"]), samp(F["nx"])
    nn = np.maximum(np.hypot(dr, dc), 1e-9)
    dr, dc = dr / nn, dc / nn
    pr, pc = -dc, dr
    objs = ndi.find_objects(lbl)
    xy, start = [], [0]
    for i, (lb, r0, c0) in enumerate(zip(T.label.to_numpy(), T.r.to_numpy(), T.c.to_numpy())):
        sl = objs[lb - 1]
        reg = np.pad(lbl[sl] == lb, 1).astype(float)
        cs = find_contours(reg, 0.5)
        cc = max(cs, key=len)
        rr = cc[:, 0] + sl[0].start - 1 - r0
        cl = cc[:, 1] + sl[1].start - 1 - c0
        Y = (rr * dr[i] + cl * dc[i]) * px
        X = (rr * pr[i] + cl * pc[i]) * px
        xy.append(np.stack([X, Y], 1))
        start.append(start[-1] + len(cc))
    xy = np.concatenate(xy).astype(np.float32)
    start = np.array(start)
    # check against metaneuron's kept crop masks
    from matplotlib.path import Path as MPath
    Z = np.load(MT.OUT / f"{id_}.npz")
    Yo, Xo = MT.frame(MT.NC)
    pts = np.stack([Xo.ravel(), Yo.ravel()], 1)
    iou = []
    for j, k in enumerate(Z["keep_idx"]):
        poly = xy[start[k]:start[k + 1]]
        m = MPath(poly).contains_points(pts).reshape(Xo.shape)
        c = Z["crop_mask"][j] > 0.5
        iou.append((m & c).sum() / max((m | c).sum(), 1))
    iou = np.array(iou)
    np.savez_compressed(MT.OUT / f"outlines_{id_}.npz", xy=xy, start=start, genotype=s["genotype"], animal=T.animal.iloc[0])
    print(f"{id_} {s['genotype']} {len(T)} outlines; IoU with kept crops: median {np.median(iou):.3f}, min {iou.min():.3f}, "
          f"< 0.8: {(iou < 0.8).sum()}/{len(iou)}; {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    sec = pd.read_csv(CP.OUT / "sections.csv")
    ids = sys.argv[1:] or sorted(sec[sec.imaging == "20x"].section)
    for id_ in ids:
        trace(id_)
