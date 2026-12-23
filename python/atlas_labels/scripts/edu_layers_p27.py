"""
EdU-slide layers with p27 (2026-11-28; the user: "yes redo the layers with p27", after checking that the second page of the
EdU slides is p27, not NeuN).

The corpus network takes DAPI, NeuN and p27 (seg_new.channels: X = nuclei_med, nuclei_loc, neun_med, p27_med, tissue,
IF flag, Allen flag). It was trained with NeuN and p27 each dropped at times, so "DAPI + p27, no NeuN" is a case it knows:
X[2] = 0, X[3] = the p27 page, X[5] = 1.

    python3 scripts/edu_layers_p27.py heldout     # held-out labelled IF sections: DAPI only vs DAPI + p27 vs all stains
    python3 scripts/edu_layers_p27.py build       # EdU slides: 4-model ensemble on DAPI + p27 -> outputs/seg/edu_p27/<id>.npz
    python3 scripts/edu_layers_p27.py fix         # + L_fix: EGL needs dense nuclei (sparse_egl)

Held out (19 labelled IF sections, each fold's own network): DAPI + p27 beats DAPI alone on every section, 20x median
layer accuracy 0.851 -> 0.871 (all stains 0.884), mostly in the IGL (Dice 0.853 -> 0.887); EGL about the same.

With p27 the network calls sparse meninges at the surface "EGL" (on the EdU slides most of the rim the DAPI-only layers
called "ML"; on the labelled IF sections 0-2400 cells per section, almost none of them gold EGL; the gold leaves meninges
unscored, so the held-out scores miss it). Real EGL is the densest layer: sparse_egl turns EGL cells whose DAPI is under
exp(-1) of the local 150 um mean (X[1] < -1.0) into ML, which edu_flatten.trim then takes out where it lies outside the
EGL. That threshold catches a median 86% of the rim "EGL" on the EdU slides and 0.1% of the gold EGL (max 2.3%).
"""
import json
import sys
from pathlib import Path

import numpy as np
import tifffile

sys.path.insert(0, str(Path(__file__).parent))
import seg_new as SN  # noqa: E402
import seg_unet as U  # noqa: E402
import seg_edu as SE  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
EDU = ROOT / "outputs/seg/edu"
OUT = ROOT / "outputs/seg/edu_p27"


def mode(X, kind):
    """stain sets on network inputs: all, dapi (nuclei only), dapi_p27 (NeuN dropped), dapi_neun (p27 dropped)."""
    X = X.copy()
    if kind in ("dapi", "dapi_p27"):
        X[2] = 0
    if kind in ("dapi", "dapi_neun"):
        X[3] = 0
    if kind == "dapi":
        X[5] = 0
    return X


def heldout():
    """each fold's network on its own held-out IF sections, per stain set."""
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for fold in range(4):
        net = U.load_net(ROOT / f"outputs/seg/models/fold{fold}.pt")
        _, te = U.split(fold)
        for m in te:
            if not m["source"].startswith("IF"):
                continue
            X, Y = U.load(m["id"])
            r = dict(id=m["id"], source=m["source"], fold=fold)
            for kind in ("all", "dapi", "dapi_p27", "dapi_neun"):
                pred = np.argmax(U.predict(net, mode(X, kind)), 0).astype(np.uint8)
                r[kind] = U.scores(pred, Y)
            rows.append(r)
            print(m["id"], m["source"], {k: round(r[k]["acc_layers"], 3) for k in ("all", "dapi", "dapi_p27", "dapi_neun")},
                  "EGL dice", {k: round(r[k]["egl"], 3) for k in ("dapi", "dapi_p27")}, flush=True)
    (OUT / "heldout.json").write_text(json.dumps(rows, indent=0))
    for src in sorted({r["source"] for r in rows}):
        rr = [r for r in rows if r["source"] == src]
        print(src, len(rr), "sections, median:",
              {k: {q: round(float(np.median([r[k][q] for r in rr])), 3) for q in ("acc_layers", "egl", "ml", "igl", "wm")}
               for k in ("all", "dapi", "dapi_p27", "dapi_neun")})
    return rows


def inputs_p27(raw):
    """EdU slide pages (EdU, p27, DAPI) -> network inputs with p27 in its own channel and no NeuN."""
    fake = np.stack([raw[1], np.zeros_like(raw[1]), raw[2]])          # seg_new expects pages p27, NeuN, DAPI
    X, tg = SN.channels(fake)
    return mode(X, "dapi_p27"), tg


def sparse_egl(L, X1, t=-1.0):
    """EGL needs dense nuclei: EGL cells with X1 (log DAPI over its local 150 um mean) under t become ML."""
    L = L.copy()
    L[(L == 1) & (X1 < t)] = 2
    return L


def fix():
    for s in SE.sections():
        f = OUT / f"{s['id']}.npz"
        Z = dict(np.load(f))
        Z["L_fix"] = sparse_egl(Z["L"], Z["X"][1].astype(np.float32))
        np.savez_compressed(f, **Z)
        print(s["id"], "EGL -> ML", round(float(((Z["L"] == 1) & (Z["L_fix"] == 2)).sum() * 16e-6), 3), "mm2", flush=True)


def build():
    OUT.mkdir(parents=True, exist_ok=True)
    rows = []
    for s in SE.sections():
        raw = tifffile.imread(s["path"])
        X, tg = inputs_p27(raw)
        P = SE.ensemble(X)
        L = np.argmax(P, 0).astype(np.uint8)
        L[~tg] = 0
        Z = np.load(EDU / f"{s['id']}.npz")
        Ld = Z["L_dapi"]
        assert Ld.shape == L.shape, (Ld.shape, L.shape)
        np.savez_compressed(OUT / f"{s['id']}.npz", X=X.astype(np.float16), L=L, P=P.astype(np.float16), conf=P.max(0).astype(np.float16))
        t = tg & (Ld > 0)
        fr = lambda A: [round(float(np.mean(A[tg] == c)), 3) for c in (1, 2, 3, 4)]
        r = dict(id=s["id"], pos=s["pos"], agree_dapi=round(float(np.mean(L[t] == Ld[t])), 3),
                 conf_p27=round(float(P.max(0)[tg].mean()), 3), conf_dapi=round(float(Z["conf_dapi"].astype(np.float32)[tg].mean()), 3),
                 frac_p27=fr(L), frac_dapi=fr(Ld),
                 moved={f"{a}->{b}": round(float(np.mean((Ld[t] == i) & (L[t] == j))), 4)
                        for i, a in ((1, "EGL"), (2, "ML"), (3, "IGL"), (4, "WM")) for j, b in ((1, "EGL"), (2, "ML"), (3, "IGL"), (4, "WM")) if i != j})
        r["moved"] = {k: v for k, v in sorted(r["moved"].items(), key=lambda kv: -kv[1])[:4]}
        rows.append(r)
        print(json.dumps(r), flush=True)
    (OUT / "build.json").write_text(json.dumps(rows, indent=0))
    return rows


if __name__ == "__main__":
    {"heldout": heldout, "build": build, "fix": fix}[sys.argv[1]]()
