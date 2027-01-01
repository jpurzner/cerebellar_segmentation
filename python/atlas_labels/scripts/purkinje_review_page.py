"""
Review page for the Purkinje detector (2026-12-13): the twelve WT tiles of the marking page plus two tiles from each
cKO mouse, with the detector's Purkinje centres drawn on them. Click a detection that is wrong to reject it, click a
missed Purkinje nucleus to add it, tick "All checked" when a tile is done. Earlier hand marks are shown and count as
Purkinje cells. Saved in the page's db (collection purkinje_review_v1, one doc per tile).

    python3 scripts/purkinje_review_page.py [THR]   # -> outputs/purkinje_label/review/
"""
import json
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage import measure

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import purkinje_label_page as LP  # noqa: E402

OUTD = CP.ROOT / "outputs/purkinje_label"
PAGE = OUTD / "review"
COLLECTION = "purkinje_review_v1"
THR = float(sys.argv[1]) if len(sys.argv) > 1 else 0.15
CKO = ("s1_2", "s2_1", "s3_4", "s2_5")         # one section of each cKO mouse (2018-2, -1, -4, -5)
PER_CKO = 2


def main():
    (PAGE / "img").mkdir(parents=True, exist_ok=True)
    D = pd.read_csv(OUTD / "purkinje_detections.csv")
    D = D[D.score >= THR]
    old = json.loads((OUTD / "page/tiles.json").read_text())
    marks = json.loads((OUTD / "marks_v1.json").read_text())["tiles"]
    tiles = []
    for t in old:
        for f in (OUTD / "page/img").glob(t["id"] + "_*.png"):
            shutil.copy(f, PAGE / "img" / f.name)
        tiles.append(dict(t, genotype="WT", prev=[dict(x=x, y=y) for x, y in marks.get(t["id"], {"points": []})["points"]]))
    for id_ in CKO:
        s = CP.meta(id_)
        A, _ = CP.read(s)
        g = np.load(CP.OUT / f"{id_}.npz")["grid_labels"]
        half = int(round(LP.TILE_UM / 2 / s["px"]))
        for k, (r, c) in enumerate(LP.border_sites(id_, s, A, PER_CKO)):
            tid = f"{id_}_t{k + 1}"
            T = A[:, r - half:r + half, c - half:c + half]
            for nm, im in LP.views(T).items():
                im.save(PAGE / "img" / f"{tid}_{nm}.png", optimize=True)
            sc = CP.GRID / s["px"]
            yy, xx = np.mgrid[r - half:r + half, c - half:c + half] / sc
            gi = ndi.map_coordinates((g == 4).astype(float), [yy, xx], order=1)
            lines = [np.round(cn[::4], 1).tolist() for cn in measure.find_contours(gi, 0.5) if len(cn) > 20]
            tiles.append(dict(id=tid, section=id_, r0=r - half, c0=c - half, size=2 * half, px=s["px"], ups=LP.UPS,
                              border=lines, genotype="cKO", prev=[]))
            print(tid, (r, c), flush=True)
        del A
    for t in tiles:
        d = D[(D.section == t["section"]) & (D.r >= t["r0"]) & (D.r < t["r0"] + t["size"]) & (D.c >= t["c0"]) & (D.c < t["c0"] + t["size"])]
        t["dets"] = [dict(id=f"d{int(q.y)}_{int(q.x)}", x=round(q.c - t["c0"], 1), y=round(q.r - t["r0"], 1), score=round(q.score, 3))
                     for q in d.itertuples()]
    (PAGE / "tiles.json").write_text(json.dumps(tiles))
    tpl = (Path(__file__).parent / "purkinje_review_template.html").read_text()
    data = dict(collection=COLLECTION, thr=THR, tiles=tiles)
    (PAGE / "index.html").write_text(tpl.replace("/*DATA*/null", json.dumps(data).replace("<", "\\u003c")))
    print(len(tiles), "tiles,", sum(len(t["dets"]) for t in tiles), "detections ->", PAGE)


if __name__ == "__main__":
    main()
