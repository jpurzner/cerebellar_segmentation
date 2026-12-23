"""
StarDist instance segmentation of the nuclei for the ML analysis (2026-12-14), to compare with Cellpose
(cellpose_ml.py) and the threshold + watershed of ml_nuclei.py. As the lab's nuclear pipeline (Vorpheus/microscopy
2_segment/stardist): pretrained 2D_versatile_fluo, default thresholds (prob 0.479, nms 0.3), DAPI scaled to its
1-99.8 percentiles, but taken over the ML (the IGL is far brighter and would squash the ML nuclei), native size.

On the s1_3 test crop it cut the flagged elongated nuclei into short round pieces (star-convex shapes from a model
trained mostly on round nuclei); shrinking the image (scale 0.75) lost half the ML nuclei, a looser nms changed
nothing. Run for the side-by-side viewer only.

Masks are cut to the DAPI foreground like Cellpose's: ml_nuclei.segment_arrays(..., inst=masks).

    python3 scripts/stardist_ml.py --plan s1_3 ...            # main env: paths + ML percentiles -> outputs/stardist/plan.json
    ~/envs/stardist/bin/python scripts/stardist_ml.py --run    # venv (TensorFlow 2.22, stardist 0.9.2) -> outputs/stardist/<id>_dapi.npz
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/stardist"


def mask_path(id_, cfg="dapi"):
    return OUT / f"{id_}_{cfg}.npz"


def load(id_, cfg="dapi"):
    return np.load(mask_path(id_, cfg))["masks"]


def plan(ids):
    sys.path.insert(0, str(Path(__file__).parent))
    import cerebellum_pipeline as CP
    import ml_nuclei as MN
    OUT.mkdir(parents=True, exist_ok=True)
    P = {}
    for id_ in ids:
        s = CP.meta(id_)
        assert s["imaging"] == "20x", id_
        A, _ = CP.read(s)
        lab = np.load(CP.OUT / f"{id_}.npz")["grid_labels"]
        ml = MN.native_labels(lab, A[2].shape, s["px"]) == 3
        lo, hi = np.percentile(A[2][ml], (1, 99.8))
        P[id_] = dict(path=str(s["path"]), page=int(s["pages"]["dapi"]), lo=float(lo), hi=float(hi))
    (OUT / "plan.json").write_text(json.dumps(P, indent=1))
    print(len(P), "sections ->", OUT / "plan.json")


def run():
    os.environ.setdefault("TF_CPP_MIN_LOG_LEVEL", "3")
    import tifffile
    from stardist.models import StarDist2D
    P = json.loads((OUT / "plan.json").read_text())
    model = StarDist2D.from_pretrained("2D_versatile_fluo")
    for id_, p in P.items():
        if mask_path(id_).exists():
            continue
        x = (tifffile.imread(p["path"])[p["page"]].astype(np.float32) - p["lo"]) / (p["hi"] - p["lo"])
        t = time.time()
        lab, _ = model.predict_instances(x, n_tiles=(4, 4), verbose=False)
        np.savez_compressed(mask_path(id_), masks=lab.astype(np.uint32))
        print(id_, "dapi", int(lab.max()), "objects", f"{(time.time() - t) / 60:.1f} min", flush=True)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a and a[0] == "--plan":
        plan(a[1:])
    elif a and a[0] == "--run":
        run()
    else:
        sys.exit(__doc__)
