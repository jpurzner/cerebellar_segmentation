"""
The two versions of the 20x ML nucleus measures side by side (2026-12-13): all ML calls (as in R5c / R5d) and the core
ML (calls >= 15 um from the IGL and >= 8 um from the EGL, ml_core_orientation.py). Same NeuN+ nuclei, same measures,
same test (mouse means, Crawford-Howell, 1 WT vs 4 cKO); only the exclusion differs. Angles: crop depth axis (straight
crops), Laplace field line (whole sections).

    python3 scripts/ml_versions_compare.py      # -> figures/response/R5_versions.csv
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import ml_core_orientation as MC  # noqa: E402
import response_neun as RN  # noqa: E402

MEAS = [("neun_frac", "NeuN+ share of ML calls"), ("ecc", "mean eccentricity"), ("elong", "elongated (ecc >= 0.85)"),
        ("radial30", "within 30 deg of radial (any shape)"), ("radial", "elongated and radial"),
        ("tangential", "elongated and tangential"), ("tang_of_elong", "tangential share of elongated")]
VERSIONS = {"all ML calls": lambda d: d,
            "core ML": lambda d: d[(d.d_igl_um >= MC.PCL_UM) & (d.d_egl_um >= MC.EGL_UM)]}


def unit_measures(x):
    p = x[x.neun_positive]
    el = p.eccentricity >= MC.ECC
    return dict(n=len(x), neun_frac=x.neun_positive.mean(), ecc=p.eccentricity.mean(), elong=el.mean(),
                radial30=(p.angle < 30).mean(), radial=(el & (p.angle < 30)).mean(), tangential=(el & (p.angle > 60)).mean(),
                tang_of_elong=(p[el].angle > 60).mean() if el.any() else np.nan)


def main():
    C = pd.read_csv(MC.OUTC / "crop_nuclei.csv.gz")
    S = MC.section_nuclei()
    S = S[S.imaging == "20x"]
    rows = []
    for src, d in (("straight crops", C), ("whole sections", S)):
        for ver, f in VERSIONS.items():
            per = pd.DataFrame([dict(unit=u, animal=x.animal.iloc[0], genotype=x.genotype.iloc[0], **unit_measures(f(x)))
                                for u, x in d.groupby("unit")])
            mice = per.groupby(["animal", "genotype"], as_index=False).mean(numeric_only=True)
            kept = len(f(d)) / len(d)
            for col, lab in MEAS:
                wt = mice[mice.genotype == "WT"][col].iloc[0]
                ko = mice[mice.genotype == "cKO"][col]
                _, _, p = RN.crawford_howell(wt, ko)
                rows.append(dict(source=src, version=ver, calls_kept=kept, measure=lab, wt=wt, cko_min=ko.min(),
                                 cko_max=ko.max(), p=p))
    R = pd.DataFrame(rows)
    R.to_csv(CP.ROOT / "figures/response/R5_versions.csv", index=False)
    pd.set_option("display.width", 220)
    for src in ("straight crops", "whole sections"):
        x = R[R.source == src]
        print(f"\n{src}: calls kept, core ML {x[x.version == 'core ML'].calls_kept.iloc[0]:.0%}")
        w = x.pivot_table(index="measure", columns="version", values=["wt", "cko_min", "cko_max", "p"], sort=False)
        print(w.round(3).to_string())


if __name__ == "__main__":
    main()
