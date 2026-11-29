"""
Allen Developing Mouse Brain Atlas (developingmouse.brain-map.org) access for the P4 pilot.

Everything here goes through the public RMA API at api.brain-map.org; no key is needed.

What this module provides
-------------------------
- `rma(criteria)`            : paged RMA query -> list of rows
- `p4_datasets(...)`         : every non-failed P4 SectionDataSet with genes / plane / treatment
- `dataset_sections(id)`     : a series' section images with their 2-D alignment, plus its 3-D alignment
- `SectionTransform`         : exact pixel -> P4 reference-space (um) mapping for one section image
- `P4Annotation`             : the P4 reference annotation volume, with the cerebellum candidate mask
- `cerebellum_box(...)`      : crop box (section pixels) around the cerebellum in one section
- `download_crop(...)`       : full-resolution JPEG crop of a section image

The transform
-------------
For a section image pixel p = (x, y) (full-resolution pixels, relative to the section's own bounding
box on the slide, i.e. the frame the API's image_to_reference uses):

    (u, v) = A2 @ p + t2                 A2, t2 = alignment2d tsv_00..03, tsv_04..05 (row-major)
    w      = section_number * section_thickness
    ref    = A3 @ (u, v, w) + t3         A3, t3 = alignment3d tvr_00..08, tvr_09..11 (row-major)

`ref` is (X, Y, Z) in um: X anterior->posterior, Y dorsal->ventral, Z lateral->medial.
Checked against image_to_reference on 9 points in 3 sections: max error 0.0 um.

The download service wants left/top in *slide* pixels (section x/y + section-relative offset) and
width/height in pixels of the requested downsample level; it answers with a 302 that urllib follows.
"""
from __future__ import annotations

import io
import json
import time
import urllib.parse
import urllib.request
import zipfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

API = "http://api.brain-map.org/api/v2"
P4_REFERENCE_SPACE = 6
P4_ANNOTATION_FILE_ID = 263212138          # well_known_file: P4_DevMouse2012_annotation.zip
DEV_STRUCTURE_GRAPH = 17

# Level-5 labels of the P4 annotation whose territory holds the cerebellum. The P4 reference atlas
# is annotated only to ontology level 5, so there is no 'cerebellum' label as such: the vermis
# (CbV) sits under the isthmic alar plate, the hemispheres (CbH) under the r1 alar plate. These
# four labels also hold some non-cerebellar r1/isthmic tissue, which only makes the box generous.
CEREBELLUM_CANDIDATE_LABELS = {
    16811: "isR isthmic roof plate",
    16813: "isA isthmic alar plate",
    16916: "r1R r1 roof plate",
    16919: "r1A r1 alar plate",
}


# --------------------------------------------------------------------------------------- http
def fetch(url: str, tries: int = 5, timeout: int = 300) -> bytes:
    for k in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=timeout) as r:
                return r.read()
        except Exception:  # noqa: BLE001 - network errors of every kind get the same retry
            if k == tries - 1:
                raise
            time.sleep(2 * (k + 1))
    raise RuntimeError("unreachable")


def get_json(path: str) -> dict:
    d = json.loads(fetch(API + path))
    if not d.get("success", False):
        raise RuntimeError(f"API error for {path}: {str(d)[:300]}")
    return d


def rma(criteria: str, page: int = 2000) -> list[dict]:
    """Run an RMA query, following pages. `criteria` is the text after ?criteria=, without options."""
    rows, start = [], 0
    while True:
        crit = f"{criteria},rma::options[num_rows$eq{page}][start_row$eq{start}][order$eq'id']"
        d = get_json("/data/query.json?criteria=" + urllib.parse.quote(crit, safe="=:,[]()$'*"))
        rows += d["msg"]
        start += len(d["msg"])
        if start >= d["total_rows"] or not d["msg"]:
            return rows


# ------------------------------------------------------------------------------- datasets
def p4_datasets(cache: Path | None = None) -> list[dict]:
    """All non-failed P4 SectionDataSets of the developing atlas (ISH and Nissl, both planes)."""
    if cache is not None and cache.exists():
        return json.loads(cache.read_text())
    rows = rma("model::SectionDataSet,rma::criteria,[failed$eqfalse],products[abbreviation$eq'DevMouse'],"
               "specimen(donor(age[name$eq'P4'])),rma::include,genes,plane_of_section,treatments")
    if cache is not None:
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(json.dumps(rows))
    return rows


def treatment(ds: dict) -> str:
    return ",".join(t["name"] for t in ds["treatments"])


def gene_symbol(ds: dict) -> str:
    return ",".join(g["acronym"] for g in ds["genes"]) or treatment(ds)


def dataset_sections(ds_id: int, cache_dir: Path | None = None) -> dict:
    """SectionDataSet record with alignment3d and section_images(alignment2d), sorted by section."""
    p = cache_dir / f"dataset_{ds_id}.json" if cache_dir else None
    if p is not None and p.exists():
        return json.loads(p.read_text())
    d = get_json(f"/data/SectionDataSet/{ds_id}.json?include=alignment3d,section_images(alignment2d)")["msg"][0]
    d["section_images"] = sorted(d["section_images"], key=lambda i: i["section_number"])
    if p is not None:
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(json.dumps(d))
    return d


# ------------------------------------------------------------------------------ transform
@dataclass
class SectionTransform:
    A2: np.ndarray
    t2: np.ndarray
    A3: np.ndarray
    t3: np.ndarray
    w: float                                   # section_number * thickness (um)

    @classmethod
    def from_records(cls, dataset: dict, section_image: dict) -> "SectionTransform":
        a2, a3 = section_image["alignment2d"], dataset["alignment3d"]
        v2 = [a2[f"tsv_{k:02d}"] for k in range(6)]
        v3 = [a3[f"tvr_{k:02d}"] for k in range(12)]
        return cls(np.array(v2[:4], float).reshape(2, 2), np.array(v2[4:], float),
                   np.array(v3[:9], float).reshape(3, 3), np.array(v3[9:], float),
                   section_image["section_number"] * float(dataset["section_thickness"]))

    def to_reference(self, xy: np.ndarray) -> np.ndarray:
        """(N, 2) section pixels -> (N, 3) reference um (X, Y, Z)."""
        uv = np.asarray(xy, float) @ self.A2.T + self.t2
        uvw = np.column_stack([uv, np.full(len(uv), self.w)])
        return uvw @ self.A3.T + self.t3


# ----------------------------------------------------------------------------- annotation
class P4Annotation:
    """P4 reference annotation (16.752 x 16.752 x 20 um voxels, one hemisphere, Z offset -160 um)."""

    spacing = np.array([16.752, 16.752, 20.0])   # X, Y, Z (um)
    offset = np.array([0.0, 0.0, -160.0])
    shape_zyx = (398, 403, 724)

    def __init__(self, cache_dir: Path):
        zpath = cache_dir / "P4_DevMouse2012_annotation.zip"      # 1.5 MB; 464 MB unpacked
        if not zpath.exists():
            cache_dir.mkdir(parents=True, exist_ok=True)
            zpath.write_bytes(fetch(f"{API}/well_known_file_download/{P4_ANNOTATION_FILE_ID}"))
        with zipfile.ZipFile(zpath) as z:
            raw = z.read("annotation.raw")
        self.vol = np.frombuffer(raw, dtype="<u4").reshape(self.shape_zyx)
        zs = np.nonzero(self.vol.any(axis=(1, 2)))[0]
        # The volume holds one hemisphere; its last labelled plane is the midline.
        self.midline_z = (zs.max() + 0.5) * self.spacing[2] + self.offset[2]
        self.cb = np.isin(self.vol, list(CEREBELLUM_CANDIDATE_LABELS))

    def lookup(self, ref: np.ndarray, mask: np.ndarray | None = None) -> np.ndarray:
        """Values of `mask` (default: label volume) at (N, 3) reference points; Z mirrored at midline."""
        ref = np.array(ref, float)
        over = ref[:, 2] > self.midline_z
        ref[over, 2] = 2 * self.midline_z - ref[over, 2]
        idx = np.round((ref - self.offset) / self.spacing).astype(int)        # X, Y, Z indices
        src = self.vol if mask is None else mask
        out = np.zeros(len(ref), dtype=src.dtype)
        ok = ((idx >= 0) & (idx < np.array(self.shape_zyx[::-1]))).all(axis=1)
        out[ok] = src[idx[ok, 2], idx[ok, 1], idx[ok, 0]]
        return out

    def distance_from_midline(self, z_um: float) -> float:
        return abs(self.midline_z - z_um)


def cerebellum_box(dataset: dict, section_image: dict, ann: P4Annotation,
                   step_px: int = 32, margin_um: float = 300.0) -> dict | None:
    """Cerebellum candidate box in this section, in section-relative full-resolution pixels.

    Projects the annotation's cerebellum candidate mask into the section by mapping a pixel grid
    (every `step_px`) to reference space. Returns None when the section holds no candidate voxels.
    """
    T = SectionTransform.from_records(dataset, section_image)
    W, H = section_image["width"], section_image["height"]
    xs, ys = np.arange(0, W, step_px), np.arange(0, H, step_px)
    gx, gy = np.meshgrid(xs, ys)
    pts = np.column_stack([gx.ravel(), gy.ravel()])
    ref = T.to_reference(pts)
    hit = ann.lookup(ref, ann.cb).astype(bool)
    if hit.sum() < 20:
        return None
    m = int(round(margin_um / section_image["resolution"]))
    x0, y0 = pts[hit].min(0) - m
    x1, y1 = pts[hit].max(0) + step_px + m
    x0, y0 = max(int(x0), 0), max(int(y0), 0)
    x1, y1 = min(int(x1), W), min(int(y1), H)
    centre = T.to_reference(np.array([[(x0 + x1) / 2, (y0 + y1) / 2]]))[0]
    return dict(left=x0, top=y0, width=x1 - x0, height=y1 - y0, n_hits=int(hit.sum()),
                ref_z_um=float(centre[2]), from_midline_um=float(ann.distance_from_midline(centre[2])))


def download_crop(section_image: dict, box: dict, downsample: int = 0, quality: int = 100) -> bytes:
    """JPEG crop of a section image. `box` is section-relative full-resolution pixels."""
    f = 2 ** downsample
    q = urllib.parse.urlencode(dict(downsample=downsample, quality=quality,
                                    left=section_image["x"] + box["left"], top=section_image["y"] + box["top"],
                                    width=box["width"] // f, height=box["height"] // f))
    data = fetch(f"{API}/section_image_download/{section_image['id']}?{q}")
    if data[:2] != b"\xff\xd8":
        raise RuntimeError(f"section image {section_image['id']}: not a JPEG ({data[:80]!r})")
    return data


def download_whole(section_image: dict, downsample: int = 4, quality: int = 90) -> bytes:
    data = fetch(f"{API}/section_image_download/{section_image['id']}?downsample={downsample}&quality={quality}")
    if data[:2] != b"\xff\xd8":
        raise RuntimeError(f"section image {section_image['id']}: not a JPEG ({data[:80]!r})")
    return data
