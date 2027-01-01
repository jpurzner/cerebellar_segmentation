"""
ML nucleus calls on and next to detected Purkinje cells (2026-12-13), on the 20x whole sections.

Purkinje centres: scripts/purkinje_detect.py run -> outputs/purkinje_label/purkinje_detections.csv (forest learnt from
the hand marks; score >= THR). Each ML nucleus call (ml_radial tables, angles from the Laplace field) gets its distance
to the nearest Purkinje centre: 'on' a Purkinje cell (<= ON_UM, the Purkinje nucleus itself), 'next to' one
(ON_UM-NEAR_UM, the soma rim where granule cells are pressed against it), or 'away'.

Per-mouse measures of NeuN+ calls (elongated = eccentricity >= 0.85; radial < 30 deg, tangential > 60 deg from the
EGL-IGL axis) under four rules: all calls; the fixed margins of ml_core_orientation.py (15 um from the IGL, 8 um from
the EGL); Purkinje-excluded (calls on / next to a Purkinje centre dropped, 8 um EGL margin kept); and both.

    python3 scripts/purkinje_nuclei.py [THR]
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import ml_core_orientation as MC  # noqa: E402
import response_neun as RN  # noqa: E402

OUTD = CP.ROOT / "outputs/purkinje_label"
THR = float(sys.argv[1]) if len(sys.argv) > 1 else 0.2
ON_UM, NEAR_UM = 5.0, 12.0


def with_pk(N, D):
    out = []
    for sec, d in N.groupby("section"):
        px = CP.meta(sec)["px"]
        k = D[(D.section == sec) & (D.score >= THR)]
        dist = cKDTree(np.c_[k.r, k.c]).query(np.c_[d.r, d.c])[0] * px if len(k) else np.full(len(d), np.inf)
        out.append(d.assign(d_pk_um=dist))
    N = pd.concat(out)
    N["pk"] = np.select([N.d_pk_um <= ON_UM, N.d_pk_um <= NEAR_UM], ["on", "next to"], "away")
    return N


def measures(x):
    p = x[x.neun_positive]
    el = p.eccentricity >= MC.ECC
    return dict(n=len(x), n_pos=len(p), neun_frac=x.neun_positive.mean(), elong=el.mean(),
                radial=(el & (p.angle < 30)).mean(), tangential=(el & (p.angle > 60)).mean(),
                tang_of_elong=(p[el].angle > 60).mean() if el.any() else np.nan)


RULES = {
    "all calls": lambda d: d,
    "fixed margins (IGL 15, EGL 8 um)": lambda d: d[(d.d_igl_um >= MC.PCL_UM) & (d.d_egl_um >= MC.EGL_UM)],
    "Purkinje-excluded (+ EGL 8 um)": lambda d: d[(d.pk == "away") & (d.d_egl_um >= MC.EGL_UM)],
    "Purkinje-excluded + IGL 5 um": lambda d: d[(d.pk == "away") & (d.d_egl_um >= MC.EGL_UM) & (d.d_igl_um >= 5)],
}


def main():
    N = MC.section_nuclei()
    N = N[N.imaging == "20x"]
    D = pd.read_csv(OUTD / "purkinje_detections.csv")
    N = with_pk(N, D)
    pd.set_option("display.width", 220)
    print(f"Purkinje score >= {THR}; detections per section:", D[D.score >= THR].groupby("section").size().to_dict())

    print("\n1) where the calls are: share of all calls / of NeuN+ calls on and next to Purkinje centres")
    rows = []
    for g, x in N.groupby("genotype"):
        for k in ("on", "next to", "away"):
            y = x[x.pk == k]
            m = measures(y)
            rows.append(dict(genotype=g, group=k, share_all=len(y) / len(x), share_neun=m["n_pos"] / x.neun_positive.sum(),
                             neun_frac=m["neun_frac"], elong_of_pos=m["elong"], tang_of_pos=m["tangential"],
                             tang_of_elong=m["tang_of_elong"], d_igl_med=y.d_igl_um.median(), n=len(y)))
    print(pd.DataFrame(rows).round(3).to_string(index=False))

    print("\n   same, only calls < 20 um from the IGL (the Purkinje cell region)")
    rows = []
    for g, x in N[N.d_igl_um < 20].groupby("genotype"):
        for k in ("on", "next to", "away"):
            y = x[x.pk == k]
            m = measures(y)
            rows.append(dict(genotype=g, group=k, n=len(y), neun_frac=m["neun_frac"], elong_of_pos=m["elong"],
                             tang_of_pos=m["tangential"], tang_of_elong=m["tang_of_elong"]))
    print(pd.DataFrame(rows).round(3).to_string(index=False))

    print("\n2) per-mouse NeuN+ measures under each rule (Crawford-Howell, 1 WT vs 4 cKO)")
    out = []
    for rule, f in RULES.items():
        per = pd.DataFrame([dict(section=s, animal=x.animal.iloc[0], genotype=x.genotype.iloc[0], **measures(f(x)))
                            for s, x in N.groupby("section")])
        mice = per.groupby(["animal", "genotype"], as_index=False).mean(numeric_only=True)
        kept = sum(len(f(x)) for _, x in N.groupby("section")) / len(N)
        for col in ("elong", "radial", "tangential", "tang_of_elong", "neun_frac"):
            wt = mice[mice.genotype == "WT"][col].iloc[0]
            ko = mice[mice.genotype == "cKO"][col]
            _, _, p = RN.crawford_howell(wt, ko)
            out.append(dict(rule=rule, kept=kept, measure=col, wt=wt, cko_min=ko.min(), cko_max=ko.max(), p=p))
    st = pd.DataFrame(out)
    st.to_csv(OUTD / f"nuclei_rules_thr{THR:g}.csv", index=False)
    print(st.round(3).to_string(index=False))
    N.to_csv(OUTD / f"nuclei_with_pk_thr{THR:g}.csv.gz", index=False)


if __name__ == "__main__":
    main()
