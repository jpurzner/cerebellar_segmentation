"""
Page for the EdU slides (2026-11-27), layers only. The user: "can you try without the edu, it is screwing things up".

The layers come from DAPI alone. The second page is p27 (the user, 2026-11-28: "it is P27 not neun"; it was first taken as
NeuN), and it is left out. No EdU overlay or counts on the page (the earlier counts stay in
outputs/seg/edu/edu_counts*.csv).

v4 (2026-11-28, "yes redo the layers with p27"): the network on DAPI + p27 (edu_layers_p27.py, L_fix), trimmed the same
way -> layers_p27.csv (with the DAPI-only areas beside). It flattened worse than DAPI alone (edu_flatten_p27: error left
0.51 -> 0.72 mm median, two WT sections +4-5 mm, sparse meninges called white matter), so the page's main layers stay
DAPI only (layers_dapi_only.csv); the p27 layers and the p27 image are a second view.

v3 (2026-11-28, "yes fix the layer areas"): the network calls the pia/meninges outside the EGL "ML". Flattening the
sections (scripts/edu_flatten.py) found it and takes it out (edu_flatten.trim: ML from which no straight ray meets IGL
or white matter before EGL or background, plus specks of debris and the crumbs the trim cuts off). The layer areas here
now use the same trim; the old areas are kept in layers_dapi_only_v1.csv. The overlay draws the rim taken out in magenta.

    python3 scripts/seg_edu_report.py      # -> outputs/seg/edu/layers_dapi_only.csv, outputs/seg/edu/page/ (data.json + img/)
"""
import csv
import json
import shutil
import sys
from pathlib import Path

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).parent))
import seg_report as SR  # noqa: E402
import seg_edu as SE  # noqa: E402
import edu_flatten as EF  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
EDU = ROOT / "outputs/seg/edu"
PAGE = EDU / "page"
IMG = PAGE / "img"
CSV = EDU / "layers_dapi_only.csv"
CSV_V1 = EDU / "layers_dapi_only_v1.csv"        # the areas before the trim
CSV_P27 = EDU / "layers_p27.csv"                 # DAPI + p27 layers (the page's main layers), with the DAPI-only ones beside
P27 = ROOT / "outputs/seg/edu_p27"
RIM_RGB = (214, 51, 168)
UM2 = 4.0 ** 2 * 1e-6                            # one 4 um grid cell in mm2
LAYERS = ("egl", "ml", "igl", "wm")


def layers_rim_png(L, removed, path):
    """layer fills (seg_report colours) with the area taken out in magenta."""
    H, W = L.shape
    a = np.zeros((H, W, 4), np.uint8)
    for k, c in SR.COL.items():
        m = L == k
        a[m, :3] = c
        a[m, 3] = 255
    a[removed, :3] = RIM_RGB
    a[removed, 3] = 255
    return SR.save(Image.fromarray(a, "RGBA"), path)


def areas(L, conf, tissue):
    n = np.bincount(L[tissue].ravel(), minlength=5)[1:5].astype(float)
    r = dict(tissue_mm2=round(tissue.sum() * UM2, 3), conf_dapi=round(float(conf[tissue].mean()), 3))
    r.update({f"{k}_mm2": round(n[i] * UM2, 3) for i, k in enumerate(LAYERS)})
    r.update({f"{k}_frac": round(n[i] / n.sum(), 3) for i, k in enumerate(LAYERS)})
    return r


def strips(flat_dir):
    """line length (summary.csv) and layer thickness (edu_profile.json) from a flattening run."""
    f, q = flat_dir / "summary.csv", flat_dir / "edu_profile.json"
    line = {r["id"]: float(r["length_mm"]) for r in csv.DictReader(open(f))} if f.exists() else {}
    prof = json.loads(q.read_text()) if q.exists() else {}
    return line, prof


def trimmed(L, conf):
    before = L > 0
    _, tis, rm = EF.trim(L)
    kept = tis & before
    Lc = np.where(kept, L, 0).astype(np.uint8)
    return Lc, kept, before & ~kept, rm, areas(Lc, conf, kept), areas(L, conf, before)


def main():
    IMG.mkdir(parents=True, exist_ok=True)
    for pat in ("*_edu.png", "*_layers_v1.png", "*_layers_2nd.png"):
        for f in IMG.glob(pat):
            f.unlink()
    if not CSV_V1.exists():
        shutil.copy(CSV, CSV_V1)
    meta = {m["id"]: m for m in json.loads((EDU / "meta.json").read_text())}
    line_d, prof_d = strips(ROOT / "outputs/edu_flatten")
    line_p, prof_p = strips(ROOT / "outputs/edu_flatten_p27")
    rows = list(csv.DictReader(open(CSV_V1)))
    secs, out_d, out_p = [], [], []
    for r in rows:
        id_ = r["id"]
        Z = np.load(EDU / f"{id_}.npz")
        Zp = np.load(P27 / f"{id_}.npz")
        X = Z["X"].astype(np.float32)
        tissue = X[4] > 0.5
        size = SR.stain_png(X[0], tissue, IMG / f"{id_}_dapi.png")
        SR.stain_png(Zp["X"][3].astype(np.float32), tissue, IMG / f"{id_}_p27.png")
        base = dict(id=id_, slide=int(r["slide"]), pos=int(r["pos"]), genotype=SE.POS_GENOTYPE[int(r["pos"])])
        # DAPI only (seg_edu L_dapi), the pia rim taken out
        Ld, kd, remd, rmd, ad, bd = trimmed(Z["L_dapi"], Z["conf_dapi"].astype(np.float32))
        layers_rim_png(Ld, remd, IMG / f"{id_}_layers.png")
        rd = dict(base, **ad, rim_mm2=round(rmd["outer_ml"].sum() * UM2, 3), other_removed_mm2=round((remd & ~rmd["outer_ml"]).sum() * UM2, 4),
                  ml_mm2_before=bd["ml_mm2"], ml_frac_before=bd["ml_frac"], tissue_mm2_before=bd["tissue_mm2"],
                  rim_share_of_ml=round(rmd["outer_ml"].sum() * UM2 / bd["ml_mm2"], 4))
        # DAPI + p27 (edu_layers_p27 L_fix: sparse "EGL" back to ML), the pia rim taken out
        Lp, kp, remp, rmp, ap, bp = trimmed(Zp["L_fix"], Zp["conf"].astype(np.float32))
        layers_rim_png(Lp, remp, IMG / f"{id_}_layers_p27.png")
        both = kd & kp
        rp = dict(base, **ap, rim_mm2=round(remp.sum() * UM2, 3), agree_dapi=round(float(np.mean(Lp[both] == Ld[both])), 3),
                  **{f"{k}_dapi": v for k, v in ad.items() if k != "conf_dapi"}, rim_mm2_dapi=rd["rim_mm2"])
        rp["conf_p27"] = ap["conf_dapi"]                 # areas() names its confidence conf_dapi
        rp["conf_dapi"] = ad["conf_dapi"]
        for rec, line, prof, a in ((rd, line_d, prof_d, ad), (rp, line_p, prof_p, ap)):
            p_, ln = prof.get(id_), line.get(id_)
            if p_ and ln:                          # the flattened strips: whole line length and layer thickness
                rec.update(line_mm=ln, egl_um=p_["egl_um"], ml_um=p_["ml_um"], igl_um=p_["igl_um"],
                           ml_area_per_line_um=round(1e3 * a["ml_mm2"] / ln, 1))
        if id_ in prof_d:
            rp.update(egl_um_dapi=prof_d[id_]["egl_um"], ml_um_dapi=prof_d[id_]["ml_um"], igl_um_dapi=prof_d[id_]["igl_um"])
        out_d.append(rd)
        out_p.append(rp)
        # the page's main layers stay DAPI only (the p27 layers flattened worse); the p27 ones ride along for comparison
        extra = {f"{k}_p27": rp[k] for k in ("egl_mm2", "ml_mm2", "igl_mm2", "wm_mm2", "egl_frac", "ml_frac", "igl_frac", "wm_frac", "rim_mm2", "tissue_mm2", "conf_p27")}
        extra.update({f"{k}_p27": rp[k] for k in ("egl_um", "ml_um", "igl_um") if k in rp})
        extra["conf_p27"] = extra.pop("conf_p27_p27")
        secs.append(dict(rd, **extra, agree_p27=rp["agree_dapi"], conf_dapi=ad["conf_dapi"], name=meta[id_]["name"], size=size))
        print(id_, "EGL/ML/IGL/WM dapi", [ad[k + "_mm2"] for k in LAYERS], "p27", [ap[k + "_mm2"] for k in LAYERS], "agree", rp["agree_dapi"], flush=True)
    for path, out in ((CSV, out_d), (CSV_P27, out_p)):
        with open(path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out[0]))
            w.writeheader()
            w.writerows(out)
    (PAGE / "data.json").write_text(json.dumps(dict(sections=secs, down_um=4.0 * SR.DOWN)))


if __name__ == "__main__":
    main()
