"""
Open one crop of the P4 label set in napari for hand labelling.

    python label_napari.py                 # list the label set
    python label_napari.py Chat_3731       # any unique substring of a crop id

Starts from, in order: your saved labels (label_set/labels/<id>_labels.tif), else the rough
prelabel, else an empty layer. Save with the dock button or Ctrl-S; it also saves on close.

Label values (same numbers as the main pipeline; P4 convention: whole EGL = 3):
  1 = cerebellum, layer not assigned    5 = ML
  2 = iEGL (only where clearly visible) 6 = white matter (DWL)
  3 = EGL (oEGL, or whole EGL at P4)    7 = PCL
  4 = IGL                               8 = deep cerebellar nuclei
  9 = anomaly (tear, fold, bubble, debris)
  0 = background, and also non-cerebellar tissue (brainstem, midbrain, choroid plexus)
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
import tifffile

sys.path.insert(0, str(Path(__file__).resolve().parent))
from download_p4 import DEFAULT_OUT  # noqa: E402

NAMES = {1: "cerebellum (unassigned)", 2: "iEGL", 3: "EGL / oEGL", 4: "IGL", 5: "ML",
         6: "white matter", 7: "PCL", 8: "DCN", 9: "anomaly"}


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("crop", nargs="?", help="unique substring of a crop id")
    ap.add_argument("--data", type=Path, default=DEFAULT_OUT)
    args = ap.parse_args()

    ls = args.data / "label_set"
    listing = json.loads((ls / "label_set.json").read_text())
    if not args.crop:
        for r in listing:
            done = (ls / "labels" / f"{r['id']}_labels.tif").exists()
            print(f"{'[saved]' if done else '       '} {r['id']:28s} {r['treatment']:5s} "
                  f"{r['from_midline_um']:5.0f} um from midline  ({r['expected']})")
        return
    hits = [r for r in listing if args.crop in r["id"]]
    if len(hits) != 1:
        sys.exit(f"'{args.crop}' matches {len(hits)} crops: {[r['id'] for r in hits]}")
    r = hits[0]
    img = tifffile.imread(ls / "images" / f"{r['id']}.tif")
    out_path = ls / "labels" / f"{r['id']}_labels.tif"
    pre_path = ls / "prelabels" / f"{r['id']}_prelabel.tif"
    if out_path.exists():
        init, src = tifffile.imread(out_path), "saved labels"
    elif pre_path.exists():
        init, src = tifffile.imread(pre_path), "prelabel"
    else:
        init, src = np.zeros(img.shape[:2], np.uint8), "empty"
    print(f"{r['id']}: {r['gene']} {r['treatment']}, {r['from_midline_um']:.0f} um from midline; starting from {src}")
    print("expected signal:", r["expected"] or "-")

    import napari
    from magicgui.widgets import PushButton

    viewer = napari.Viewer(title=f"{r['id']}  ({src})")
    viewer.add_image(img, name=f"{r['gene']} {r['treatment']}", rgb=True)
    layer = viewer.add_labels(init.astype(np.int32), name="labels", opacity=0.45)

    def save(_=None):
        lab = layer.data.astype(np.uint8)
        tifffile.imwrite(out_path, lab, compression="zlib")
        print(f"saved {out_path.name}; classes present {sorted(int(v) for v in np.unique(lab))}")

    btn = PushButton(text="Save labels (Ctrl-S)")
    btn.changed.connect(save)
    viewer.window.add_dock_widget(btn, area="left", name="save")
    viewer.bind_key("Ctrl-S", lambda v: save(), overwrite=True)

    print("\nlabels: " + ", ".join(f"{k}={v}" for k, v in NAMES.items()))
    print("napari: paint / fill / pick / erase from the layer controls; [ ] brush size; Ctrl-Z undo")
    try:
        napari.run()
    finally:
        save()


if __name__ == "__main__":
    main()
