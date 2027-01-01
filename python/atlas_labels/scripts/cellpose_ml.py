"""
Cellpose-SAM instance segmentation of the nuclei for the ML analysis (2026-12-14).

The threshold + distance-transform watershed of ml_nuclei.py (v1) cut single elongated nuclei into pieces and threw
out curved ones; v2 (ml_nuclei.PRM2) patches that with rules. This runs the lab's Cellpose install instead
(Vorpheus/microscopy 2_segment/cellpose: cellpose 4.2.1.1, torch 2.14.0, model cpsam_v2) on whole 20x sections, at
native size (nuclei ~14 px across; enlarging 2x gave the same answers on the flagged cells, 2.4x slower, and lost one
of them with DAPI + NeuN), default thresholds. Two inputs:

    dapi       DAPI alone
    dapi_neun  DAPI + NeuN as two channels (NeuN outlines the elongated NeuN+ cells)

Cellpose draws its outline at the half-maximum of the blurred nucleus, ~1 um outside the threshold edge every shape
measure here is based on (on the s1_3 test crop only 44-63% of a Cellpose mask was DAPI foreground, and the extra rim
made nuclei rounder). So Cellpose is used for which pixels belong together, and ml_nuclei.segment_arrays(...,
inst=masks) cuts each object to the DAPI foreground (largest piece) and measures and filters it as v2 does.

Two steps, two Pythons (the cellpose venv has no project code; TensorFlow/torch stay out of conda base):

    python3 scripts/cellpose_ml.py --plan s1_3 s2_3 ...      # main env: image paths -> outputs/cellpose/plan.json
    ~/envs/cellpose/bin/python scripts/cellpose_ml.py --run   # venv: -> outputs/cellpose/<id>_<cfg>.npz (masks)
    ~/envs/cellpose/bin/python scripts/cellpose_ml.py --crops # venv: the 43 straight crops of the earlier analysis
                                                              # (plan_crops.json from ml_crops_cellpose.py) -> crops/<name>.npz
"""
import json
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/cellpose"
CFGS = ("dapi", "dapi_neun")


def mask_path(id_, cfg):
    return OUT / f"{id_}_{cfg}.npz"


def load(id_, cfg):
    return np.load(mask_path(id_, cfg))["masks"]


def plan(ids):
    sys.path.insert(0, str(Path(__file__).parent))
    import cerebellum_pipeline as CP
    OUT.mkdir(parents=True, exist_ok=True)
    P = {}
    for id_ in ids:
        s = CP.meta(id_)
        assert s["imaging"] == "20x", id_          # 10x needs the camera offset of CP.read and is not used for shape
        P[id_] = dict(path=str(s["path"]), pages={k: int(s["pages"][k]) for k in ("dapi", "neun")}, px=s["px"])
    (OUT / "plan.json").write_text(json.dumps(P, indent=1))
    print(len(P), "sections ->", OUT / "plan.json")


def run(cfgs=CFGS):
    import tifffile
    from cellpose import models
    P = json.loads((OUT / "plan.json").read_text())
    model = models.CellposeModel(gpu=True)
    for id_, p in P.items():
        raw = None
        for cfg in cfgs:
            if mask_path(id_, cfg).exists():
                continue
            if raw is None:
                raw = tifffile.imread(p["path"])
                dapi = raw[p["pages"]["dapi"]].astype(np.float32)
                neun = raw[p["pages"]["neun"]].astype(np.float32)
            x = dapi if cfg == "dapi" else np.stack([dapi, neun, np.zeros_like(dapi)], -1)
            t = time.time()
            masks, _, _ = model.eval(x, channel_axis=None if cfg == "dapi" else -1, diameter=None, batch_size=16)
            np.savez_compressed(mask_path(id_, cfg), masks=masks.astype(np.uint32))
            print(id_, cfg, int(masks.max()), "objects", f"{(time.time() - t) / 60:.1f} min", flush=True)


def crop_mask_path(name):
    return OUT / "crops" / (Path(name).stem + ".npz")


def run_crops():
    import tifffile
    from cellpose import models
    P = json.loads((OUT / "plan_crops.json").read_text())
    (OUT / "crops").mkdir(parents=True, exist_ok=True)
    model = models.CellposeModel(gpu=True)
    for name, p in P.items():
        if crop_mask_path(name).exists():
            continue
        dapi = tifffile.imread(p["path"])[p["page"]].astype(np.float32)
        masks, _, _ = model.eval(dapi, diameter=None, batch_size=16)
        np.savez_compressed(crop_mask_path(name), masks=masks.astype(np.uint32))
        print(name, int(masks.max()), "objects", flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "--plan":
        plan(a[1:])
    elif a and a[0] == "--run":
        run(tuple(a[1:]) or CFGS)
    elif a and a[0] == "--crops":
        run_crops()
    else:
        sys.exit(__doc__)
