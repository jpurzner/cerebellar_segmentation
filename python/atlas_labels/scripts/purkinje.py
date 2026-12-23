"""
Purkinje cell somata on 20x p27 / NeuN / DAPI images (2026-12-12), ported from the original MATLAB segmentation
(~/Dropbox/imaging_analysis/cerebellar_segmentation/cerebellum_threshold_segment20x_with_dcn_anomaly.m, lines
103-129 and 474-486). Purkinje cells are p27+ and NeuN-, with a clear, DAPI-free cell body around a large pale
nucleus, so the MATLAB score

    pk = (p27 - DAPI) * (p27 - NeuN) * p27        (each channel locally contrast-equalised, 0-1)

is high on their somata and low on granule cells (DAPI- and NeuN-bright) and in the empty ML. MATLAB thresholded the
equalised score at 0.1, filled holes and kept round blobs; here the blobs are also held to Purkinje soma size
(12-28 um across, 110-620 um2), roundish, and to the Purkinje cell layer: within PCL_REACH_UM of the IGL edge.
"""
import numpy as np
from scipy import ndimage as ndi
from skimage import exposure, measure, morphology

PRM = dict(tile_um=50.0, clip=0.01, smooth_um=1.0, thr=0.10, area_um2=(110.0, 620.0), min_circ=0.45, min_solidity=0.8,
           open_um=1.5, pcl_reach_um=30.0)


def equalise(a, px, tissue, prm=PRM):
    """MATLAB adapthisteq(mat2gray(a), clipLimit 0.01) over ~50 um tiles."""
    lo, hi = np.percentile(a[tissue], [0.5, 99.8]) if tissue.any() else (a.min(), a.max())
    b = np.clip((a - lo) / max(hi - lo, 1e-9), 0, 1)
    k = max(8, int(round(prm["tile_um"] / px)))
    return exposure.equalize_adapthist(b, kernel_size=k, clip_limit=prm["clip"])


def score(p27, neun, dapi, px, prm=PRM):
    tissue = ndi.gaussian_filter(dapi, 3 / px) > np.percentile(dapi, 20)
    p, n, d = (equalise(x, px, tissue, prm) for x in (p27, neun, dapi))
    pk = np.clip(p - d, 0, None) * np.clip(p - n, 0, None) * p
    pk = ndi.gaussian_filter(pk, prm["smooth_um"] / px)
    return pk / max(np.percentile(pk[tissue], 99.5), 1e-9), tissue


def somata(p27, neun, dapi, px, d_igl_um=None, prm=PRM):
    """labelled Purkinje somata and their table. d_igl_um: distance (um) of each pixel from the IGL on the ML side
    (NaN / inf where not ML-side), restricting the somata to the Purkinje cell layer."""
    pk, tissue = score(p27, neun, dapi, px, prm)
    m = pk > prm["thr"]
    m = ndi.binary_fill_holes(m)
    m = morphology.binary_opening(m, morphology.disk(max(1, int(round(prm["open_um"] / px)))))
    lab = measure.label(m)
    rows, keep = [], np.zeros(lab.max() + 1, bool)
    lo, hi = (a / px ** 2 for a in prm["area_um2"])
    for r in measure.regionprops(lab):
        circ = 4 * np.pi * r.area / max(r.perimeter, 1) ** 2
        cy, cx = r.centroid
        dig = float(d_igl_um[int(cy), int(cx)]) if d_igl_um is not None else 0.0
        ok = lo <= r.area <= hi and circ >= prm["min_circ"] and r.solidity >= prm["min_solidity"] and dig <= prm["pcl_reach_um"]
        keep[r.label] = ok
        rows.append(dict(label=r.label, r=cy, c=cx, area_um2=r.area * px ** 2, circ=circ, solidity=r.solidity, d_igl_um=dig, kept=ok))
    lab = np.where(keep[lab], lab, 0)
    return lab, rows, pk
