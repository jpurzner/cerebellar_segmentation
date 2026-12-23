"""
Page for marking Purkinje cells by hand on 20x WT sections (2026-12-12): tiles centred on the ML/IGL border, five
views each (DAPI, DAPI with faint nuclei boosted, merge, p27, NeuN), click to mark a Purkinje nucleus. Marks are
saved in the page's db (collection purkinje_marks_v1, one doc per tile: points in tile pixels, tile origin in the
section's native pixels) and are test data for the Purkinje detector, not labels used directly.

    python3 scripts/purkinje_label_page.py      # -> outputs/purkinje_label/page/ (index.html, img/, tiles.json)
"""
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image
from scipy import ndimage as ndi
from skimage import measure

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402

SECTIONS = ("s1_3", "s2_3", "s3_3")          # the three 20x WT sections (mouse 2018-3)
PER_SECTION, TILE_UM, UPS = 4, 140.0, 2
PAGE = CP.ROOT / "outputs/purkinje_label/page"
COLLECTION = "purkinje_marks_v1"


def border_sites(id_, s, A, n):
    """tile centres on the ML/IGL border (native px): straight-ish border, both layers in the tile, < 2 % saturated
    DAPI, spread over the section by farthest-point picking."""
    g = np.load(CP.OUT / f"{id_}.npz")["grid_labels"]
    ml, igl = g == 3, g == 4
    edge = ml & ndi.binary_dilation(igl)
    ys, xs = np.nonzero(edge)
    half = TILE_UM / 2 / s["px"]
    sc = CP.GRID / s["px"]
    H, W = A.shape[1:]
    ok = []
    for y, x in zip(ys[::3], xs[::3]):
        r, c = y * sc, x * sc
        if r - half < 0 or c - half < 0 or r + half >= H or c + half >= W:
            continue
        gy, gx = slice(max(int(y - half / sc), 0), int(y + half / sc)), slice(max(int(x - half / sc), 0), int(x + half / sc))
        fm, fi = ml[gy, gx].mean(), igl[gy, gx].mean()
        if fm < 0.2 or fi < 0.2:
            continue
        box = A[2, int(r - half):int(r + half), int(c - half):int(c + half)]
        if (box >= 4095).mean() >= 0.02:
            continue
        ok.append((r, c))
    ok = np.array(ok)
    rng = np.random.default_rng(7)
    pick = [ok[rng.integers(len(ok))]]
    for _ in range(n - 1):
        d = np.min(np.linalg.norm(ok[:, None] - np.array(pick)[None], axis=2), 1)
        pick.append(ok[np.argmax(d)])
    return [(int(r), int(c)) for r, c in pick]


def views(T):
    """the five views of a tile (p27, NeuN, DAPI), uint8 RGB, upsampled UPS times."""
    def lev(a, q=(0.5, 99.7)):
        lo, hi = np.percentile(a, q)
        return np.clip((a - lo) / max(hi - lo, 1e-6), 0, 1)
    p, n, d = (lev(a) for a in T)
    lo, hi = np.percentile(T[2], (1, 99))
    faint = np.clip((T[2] - lo) / max(hi - lo, 1e-6), 0, 1) ** 0.45
    col = lambda h: np.array([int(h[i:i + 2], 16) / 255 for i in (1, 3, 5)])
    merge = np.clip(n[..., None] * col("#3fbf4a") + p[..., None] * col("#d64fd0") + d[..., None] * col("#4f8dff"), 0, 1)
    gray = lambda a: np.repeat(a[..., None], 3, -1)
    out = {"dapi": gray(d), "faint": gray(faint), "merge": merge, "p27": gray(p), "neun": gray(n)}
    res = {}
    for k, v in out.items():
        im = Image.fromarray((v * 255).astype(np.uint8))
        res[k] = im.resize((im.width * UPS, im.height * UPS), Image.LANCZOS)
    return res


def main():
    (PAGE / "img").mkdir(parents=True, exist_ok=True)
    tiles = []
    for id_ in SECTIONS:
        s = CP.meta(id_)
        A, _ = CP.read(s)
        g = np.load(CP.OUT / f"{id_}.npz")["grid_labels"]
        half = int(round(TILE_UM / 2 / s["px"]))
        for k, (r, c) in enumerate(border_sites(id_, s, A, PER_SECTION)):
            tid = f"{id_}_t{k + 1}"
            T = A[:, r - half:r + half, c - half:c + half]
            for nm, im in views(T).items():
                im.save(PAGE / "img" / f"{tid}_{nm}.png", optimize=True)
            # ML/IGL border inside the tile, from the pipeline labels (native px of the tile)
            sc = CP.GRID / s["px"]
            yy, xx = np.mgrid[r - half:r + half, c - half:c + half] / sc
            gi = ndi.map_coordinates((g == 4).astype(float), [yy, xx], order=1)
            lines = [np.round(cn[::4], 1).tolist() for cn in measure.find_contours(gi, 0.5) if len(cn) > 20]
            tiles.append(dict(id=tid, section=id_, r0=r - half, c0=c - half, size=2 * half, px=s["px"], ups=UPS, border=lines))
            print(tid, (r, c), flush=True)
        del A
    (PAGE / "tiles.json").write_text(json.dumps(tiles))
    tpl = (Path(__file__).parent / "purkinje_label_template.html").read_text()
    data = dict(collection=COLLECTION, tiles=tiles)
    (PAGE / "index.html").write_text(tpl.replace("/*DATA*/null", json.dumps(data).replace("<", "\\u003c")))
    print(len(tiles), "tiles ->", PAGE)


if __name__ == "__main__":
    main()
