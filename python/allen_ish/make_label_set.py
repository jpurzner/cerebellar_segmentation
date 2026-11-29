"""
Pick a P4 hand-label set from the downloaded crops and write it out ready for napari.

    python make_label_set.py                     # default: 12 crops
    python make_label_set.py --n-midline 8 --n-lateral 2 --n-nissl 2

Selection (deterministic) favours variety, so a model trained on the set learns layer shape and
not one gene's signal:
  - near-midline ISH sections (vermis, <= --midline-um from the midline), one per brain, cycling
    through different genes, with the negative control (Chat) first: in it the layers are visible
    from the yellow counterstain alone;
  - lateral ISH sections (hemisphere, --lateral-range), from brains not used above where possible;
  - near-midline Nissl sections of other brains.

Output (under <data>/label_set/):
  images/<id>.tif             RGB crop, 0.99 um/px (copied from the JPEG crop)
  prelabels/<id>_prelabel.tif rough starting labels (see `prelabel`); edit these, do not trust them
  label_set.json              which crop each id came from, with its manifest row
Hand-corrected labels go to label_set/labels/<id>_labels.tif (written by label_napari.py).

Label values follow the main pipeline (README.md), with one P4 convention: the yellow counterstain
and Nissl do not separate inner from outer EGL, so paint the whole EGL as 3 and leave 2 (iEGL)
for places where the inner zone is clearly visible. The inner/outer split is derived later from
depth within the EGL and checked against Atoh1 / Cntn2 / Nhlh1.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image
from scipy import ndimage as ndi
from skimage.filters import threshold_multiotsu, threshold_otsu

sys.path.insert(0, str(Path(__file__).resolve().parent))
from download_p4 import DEFAULT_OUT  # noqa: E402
from stain import nuclear_density  # noqa: E402

NEGATIVE_CONTROLS = ["Chat"]


def prelabel(rgb: np.ndarray, um_per_px: float = 0.99, treatment: str = "ISH",
             min_tissue_um2: float = 50_000, min_egl_um2: float = 2_000) -> np.ndarray:
    """Rough starting labels from nuclear density (the counterstain, never the ISH signal).

    1 = tissue (layer not assigned), 3 = EGL candidate: the densest of three density classes
    (multi-Otsu) inside the tissue. At P4 the EGL is the densest layer and the fissures are
    closed, so the EGL lining a fissure lies far below the outer surface; depth from the surface
    does not separate EGL from IGL here, density does. Density is read from the unmixed yellow
    counterstain (stain.py), so a strongly expressed gene does not pull its own pattern into the
    mask. IGL, ML, PCL, white matter, nuclei and the cerebellum/brainstem boundary are left for
    the person labelling. A time saver, not a segmentation: expect dense non-cerebellar tissue
    (ventricle linings) in class 3 too.
    """
    od = nuclear_density(rgb, treatment)
    s = ndi.gaussian_filter(od, 4 / um_per_px)
    tissue = s > max(0.15, 0.5 * threshold_otsu(s))
    tissue = ndi.binary_closing(tissue, iterations=int(10 / um_per_px))
    tissue = ndi.binary_fill_holes(tissue)
    lab, n = ndi.label(tissue)
    if n:
        sizes = ndi.sum(tissue, lab, range(1, n + 1)) * um_per_px ** 2
        tissue = np.isin(lab, 1 + np.nonzero(sizes >= min_tissue_um2)[0])
    out = np.zeros(od.shape, np.uint8)
    out[tissue] = 1
    if not tissue.any():
        return out
    dens = ndi.gaussian_filter(od, 8 / um_per_px)
    t_hi = threshold_multiotsu(dens[tissue], classes=3)[-1]
    dense = ndi.binary_opening(tissue & (dens > t_hi), iterations=int(4 / um_per_px))
    lab, n = ndi.label(dense)
    if n:
        sizes = ndi.sum(dense, lab, range(1, n + 1)) * um_per_px ** 2
        dense = np.isin(lab, 1 + np.nonzero(sizes >= min_egl_um2)[0])
    out[dense] = 3
    return out


def choose(rows: list[dict], n_mid: int, n_lat: int, n_nissl: int, mid_um: float,
           lat_range: tuple[float, float]) -> list[dict]:
    ish = [r for r in rows if r["treatment"] == "ISH"]
    nissl = [r for r in rows if r["treatment"] == "NISSL"]
    picked, used_specimens, used_genes = [], set(), set()

    def best_per_series(cands, key):
        out = {}
        for r in cands:
            k = r["dataset_id"]
            if k not in out or key(r) < key(out[k]):
                out[k] = r
        return sorted(out.values(), key=lambda r: (r["gene"] not in NEGATIVE_CONTROLS, r["gene"], r["dataset_id"]))

    mid = best_per_series([r for r in ish if r["from_midline_um"] <= mid_um], key=lambda r: r["from_midline_um"])
    for r in mid:
        if len(picked) >= n_mid:
            break
        if r["specimen_id"] in used_specimens or r["gene"] in used_genes:
            continue
        picked.append(r); used_specimens.add(r["specimen_id"]); used_genes.add(r["gene"])

    centre = sum(lat_range) / 2
    lat = best_per_series([r for r in ish if lat_range[0] <= r["from_midline_um"] <= lat_range[1]],
                          key=lambda r: abs(r["from_midline_um"] - centre))
    lat.sort(key=lambda r: (r["specimen_id"] in used_specimens, r["gene"] in used_genes, r["gene"]))
    for r in lat[:n_lat]:
        picked.append(r); used_specimens.add(r["specimen_id"]); used_genes.add(r["gene"])

    nis = best_per_series([r for r in nissl if r["from_midline_um"] <= mid_um], key=lambda r: r["from_midline_um"])
    nis.sort(key=lambda r: (r["specimen_id"] in used_specimens, r["specimen_id"]))
    picked += nis[:n_nissl]
    return picked


def crop_id(r: dict) -> str:
    return f"{r['gene']}_{r['specimen_id']}_s{r['section_number']:03d}"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--n-midline", type=int, default=8)
    ap.add_argument("--n-lateral", type=int, default=2)
    ap.add_argument("--n-nissl", type=int, default=2)
    ap.add_argument("--midline-um", type=float, default=300.0)
    ap.add_argument("--lateral-range", type=float, nargs=2, default=(900.0, 1700.0))
    ap.add_argument("--no-prelabel", action="store_true")
    args = ap.parse_args()

    rows = json.loads((args.data / "manifest.json").read_text())
    sel = choose(rows, args.n_midline, args.n_lateral, args.n_nissl, args.midline_um, tuple(args.lateral_range))
    ls = args.data / "label_set"
    for sub in ("images", "prelabels", "labels"):
        (ls / sub).mkdir(parents=True, exist_ok=True)
    listing = []
    for r in sel:
        cid = crop_id(r)
        rgb = np.asarray(Image.open(args.data / r["file"]).convert("RGB"))
        tifffile.imwrite(ls / "images" / f"{cid}.tif", rgb, compression="zlib",
                         resolution=(1e4 / r["resolution_um"], 1e4 / r["resolution_um"]), resolutionunit="CENTIMETER")
        if not args.no_prelabel:
            pl = prelabel(rgb, r["resolution_um"], r["treatment"])
            tifffile.imwrite(ls / "prelabels" / f"{cid}_prelabel.tif", pl, compression="zlib")
        listing.append(dict(id=cid, **r))
        print(f"{cid:28s} {r['treatment']:5s} {r['from_midline_um']:6.0f} um from midline  {rgb.shape[1]}x{rgb.shape[0]} px")
    (ls / "label_set.json").write_text(json.dumps(listing, indent=1))
    print(f"{len(listing)} crops -> {ls}")


if __name__ == "__main__":
    main()
