"""
Results page for the layer segmentation network (2026-11-27).

    python3 scripts/seg_report.py        # -> outputs/seg/page/ (index.html, data.json, img/*.png)

Per held-out section: the nuclear stain (DAPI / Nissl), the labels, the network on the clean input and on the damaged
input (nuclei only, stain bleached over about half the tissue), each as a see-through fill over the stain.
Unlabelled 20x sections: the network with all channels and with nuclei only.
"""
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).parent))
import seg_unet as U  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/seg"
PAGE = OUT / "page"
IMG = PAGE / "img"
COL = {1: (232, 178, 0), 2: (52, 110, 235), 3: (0, 170, 145), 4: (228, 98, 30)}
DOWN = 1.5                       # page pixel = 6 um


def nissl_png(sec, tissue, path):
    """the Allen Nissl crop itself, outside the tissue transparent."""
    import tifffile
    rgb = tifffile.imread(ROOT / f"outputs/allen_p7/sections/sec{sec}_crop.tif")
    a = np.where(tissue, 255, 0).astype(np.uint8)
    return save(Image.fromarray(np.dstack([rgb, a]), "RGBA"), path, smooth=True)


def stain_png(x, tissue, path, invert=False):
    v = np.clip((x + 1.6) / 3.2, 0, 1)
    if invert:
        v = 1 - v
    g = (255 * v).astype(np.uint8)
    a = np.where(tissue, 255, 0).astype(np.uint8)
    im = Image.fromarray(np.dstack([g, g, g, a]), "RGBA")
    return save(im, path)


def label_png(L, path):
    H, W = L.shape
    a = np.zeros((H, W, 4), np.uint8)
    for k, c in COL.items():
        m = L == k
        a[m, :3] = c
        a[m, 3] = 255
    return save(Image.fromarray(a, "RGBA"), path)


def save(im, path, smooth=False):
    w, h = im.size
    im = im.resize((int(w / DOWN), int(h / DOWN)), Image.LANCZOS if smooth else Image.NEAREST)
    im.save(path, optimize=True)
    return im.size


def summarize(res):
    out = {}
    for src in ("IF 20x", "IF 10x", "Allen P7"):
        rr = [r for r in res if r["source"] == src]
        if not rr:
            continue
        out[src] = {"n": len(rr)}
        for kind in ("clean", "nuclei", "bleach", "bleach_noise"):
            v = [r[kind] for r in rr if kind in r]
            if v:
                out[src][kind] = {k: float(np.median([x[k] for x in v if k in x])) for k in v[0]}
    return out


def main():
    IMG.mkdir(parents=True, exist_ok=True)
    res = []
    for f in range(4):
        p = OUT / f"eval_fold{f}.json"
        if p.exists():
            res += json.loads(p.read_text())
    sections = []
    allen = sorted([r for r in res if r["source"].startswith("Allen")], key=lambda r: int(r["id"][1:]))
    allen_show = {r["id"] for r in allen[::4]}                   # every 4th Allen section (80 um apart)
    off = {m["id"]: m.get("offset_um") for m in U.meta()}
    for r in res:
        isif = r["source"].startswith("IF")
        if not isif and r["id"] not in allen_show:
            continue
        sid, tag = r["id"], r["tag"]
        Z = np.load(OUT / "data" / f"{sid}.npz")
        X, Y = Z["X"].astype(np.float32), Z["Y"]
        tissue = X[4] > 0.5
        Xd = U.damage(X, "bleach")
        if isif:
            size = stain_png(X[0], tissue, IMG / f"{sid}_stain.png")
            stain_png(Xd[0], tissue, IMG / f"{sid}_stain_bleach.png")
        else:                                                    # Nissl: the real image, and the damaged channel as Nissl-like grey
            size = nissl_png(int(sid[1:]), tissue, IMG / f"{sid}_stain.png")
            stain_png(Xd[0], tissue, IMG / f"{sid}_stain_bleach.png", invert=True)
        Yl = Y.copy()
        Yl[Yl == 255] = 0
        label_png(Yl, IMG / f"{sid}_labels.png")
        for kind in ("clean", "bleach"):
            P = np.load(OUT / "pred" / f"{tag}_{sid}_{kind}.npz")["pred"]
            label_png(P, IMG / f"{sid}_{kind}.png")
        kinds = [k for k in ("clean", "nuclei", "bleach", "bleach_noise") if k in r]
        sections.append(dict(id=sid, source=r["source"], genotype=r.get("genotype"), fold=r["fold"], size=size,
                             offset_um=off.get(sid) if not isif else None,
                             scores={k: {m: round(v, 3) for m, v in r[k].items()} for k in kinds}))
    new = []
    newmeta = OUT / "new" / "meta.json"
    if newmeta.exists() and (OUT / "models" / "fold0.pt").exists():
        nets = [U.load_net(OUT / "models" / f"fold{f}.pt") for f in range(4) if (OUT / "models" / f"fold{f}.pt").exists()]
        for m in json.loads(newmeta.read_text()):
            X = np.load(OUT / "new" / f"{m['id']}.npz")["X"].astype(np.float32)
            tissue = X[4] > 0.5
            size = stain_png(X[0], tissue, IMG / f"new_{m['id']}_stain.png")
            out = {}
            for kind in ("clean", "nuclei"):
                P = sum(U.predict(n, U.damage(X, kind)) for n in nets) / len(nets)       # ensemble of the fold models
                L = np.argmax(P, 0).astype(np.uint8)
                L[~tissue] = 0
                label_png(L, IMG / f"new_{m['id']}_{kind}.png")
                np.savez_compressed(OUT / "new" / f"{m['id']}_pred_{kind}.npz", pred=L, conf=np.max(P, 0).astype(np.float16))
                out[kind] = {c: round(float(np.mean(L[tissue] == i)), 3) for i, c in ((1, "egl"), (2, "ml"), (3, "igl"), (4, "wm"))}
            agree = float(np.mean(np.load(OUT / "new" / f"{m['id']}_pred_clean.npz")["pred"][tissue] ==
                                  np.load(OUT / "new" / f"{m['id']}_pred_nuclei.npz")["pred"][tissue]))
            new.append(dict(id=m["id"], size=size, fractions=out, agree_nuclei=round(agree, 3), n_models=len(nets)))
            print("new", m["id"], out, agree, flush=True)
    folds = sorted({r["fold"] for r in res})
    notes = []
    if len(folds) < 4:
        notes.append(f"Preliminary: {len(folds)} of 4 folds scored, so far {len(sections)} held-out IF sections and one "
                     "network for the unlabelled sections. The other folds are still training; this page will be updated in place.")
    notes += [
        "The labels the network is scored against are our own pipeline's (flat_fix v9 for IF, allen_flatten v10 for Allen), "
        "so agreement means 'reproduces the pipeline', including its mistakes. Where the network and the labels disagree, "
        "either can be wrong.",
        "The damage is simulated on good sections. The unlabelled sections below are the check on real, unseen data.",
        "White matter is the weakest class, as with every method so far: at P7 it is thin and its edge with the IGL is soft.",
        "Inputs are the nuclear stain normalised to the section median, its contrast to a 150 um neighbourhood, NeuN and p27 "
        "(when present) and a tissue mask, all on a 4 um grid. Training used rotations, 0.74-1.35x scaling, contrast and "
        "offset changes, blur, noise, bleached patches, dropped NeuN / p27 and tears.",
    ]
    data = dict(summary=summarize(res), sections=sections, new=new, down_um=4.0 * DOWN, notes=notes, folds=folds)
    (PAGE / "data.json").write_text(json.dumps(data))
    print("sections", len(sections), "new", len(new))


if __name__ == "__main__":
    main()
