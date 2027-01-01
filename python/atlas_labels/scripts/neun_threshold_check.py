"""
NeuN+ cut-off check on the current pipeline tables (2026-12-20; reruns the v6 check of 2026-12-15, which used the
pre-v7 test tables in outputs/pipeline/quant/sparse_ml).

    python3 scripts/neun_threshold_check.py   # -> figures/neun/neun_threshold_check.{pdf,png},
                                              #    outputs/pipeline/quant/neun_threshold_check.csv

A nucleus is NeuN+ at cut-off t when >= 30% of its pixels exceed t x the local NeuN background, i.e. when its 70th
percentile (neun_q70_rel, stored per nucleus) is >= t; the figure uses t = 1.44. q70 >= 1.44 reproduces the tables'
neun_positive for 99.9% of nuclei (the rest sit within 0.005 of the cut-off: percentile interpolation).
For each t from 1.10 to 2.00:
  figure measures (Fig. X C-F; all kept ML nuclei, >= 3 um from the EGL and IGL; angle to the IGL perpendicular):
      NeuN+ share of ML nuclei, mean eccentricity of NeuN+, elongated share of NeuN+, mean angle of elongated NeuN+
  core-ML measures (>= 8 um from the EGL, >= 15 um from the IGL; angle to the Laplace field line):
      elongated share of NeuN+, radial (< 30 deg) and tangential (> 60 deg) share of elongated NeuN+
Section values -> mouse means -> the WT mouse vs the 4 cKO mice (Crawford & Howell). Also: the two-Gaussian 50% point
and the Otsu level of log q70 of the core-ML nuclei (the methods' justification of 1.44).
"""
import glob
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import ml_radial as MR  # noqa: E402
from ml_radial import crawford_howell  # noqa: E402

plt = S.plt
OUT = CP.ROOT / "figures/neun"
USED = 1.44
TH = np.round(np.arange(1.10, 2.001, 0.01), 2)
ECC = 0.85
MEASURES = [  # key, label, panel title, set
    ("neun_frac", "share of ML nuclei", "NeuN+ share (F)", "fig"),
    ("ecc", "mean eccentricity", "Eccentricity (C)", "fig"),
    ("elong", "share of NeuN+", "Elongated (D)", "fig"),
    ("angle", "angle to IGL perpendicular (°)", "Angle of elongated (E)", "fig"),
    ("c_elong", "share of NeuN+", "Core ML: elongated", "core"),
    ("c_radial", "share of elongated", "Core ML: radial (< 30°)", "core"),
    ("c_tang", "share of elongated", "Core ML: tangential (> 60°)", "core"),
]
plt.rcParams.update({"font.size": 7, "axes.titlesize": 7.5, "legend.fontsize": 6})


def load():
    T = pd.concat([pd.read_csv(f) for f in sorted(glob.glob(str(MR.OUTR / "s*.csv.gz")))], ignore_index=True)
    T["core"] = (T.d_igl_um >= 15) & (T.d_egl_um >= 8) & T.angle_lap_deg.notna()
    return T


def section_values(T, t):
    rows = []
    for (sec, a, g), d in T.groupby(["section", "animal", "genotype"]):
        pos = d[d.neun_q70_rel >= t]
        el = pos[pos.eccentricity >= ECC]
        c = pos[pos.core]
        ce = c[c.eccentricity >= ECC]
        rows.append(dict(t=t, section=sec, animal=a, genotype=g, neun_frac=(d.neun_q70_rel >= t).mean(), ecc=pos.eccentricity.mean(),
                         elong=(pos.eccentricity >= ECC).mean(), angle=el.angle_igl_deg.mean(), n_pos=len(pos),
                         c_elong=(c.eccentricity >= ECC).mean(), c_radial=(ce.angle_lap_deg < 30).mean(),
                         c_tang=(ce.angle_lap_deg > 60).mean(), n_core_pos=len(c)))
    return rows


def main():
    T = load()
    sec = pd.DataFrame([r for t in TH for r in section_values(T, t)])
    M = sec.groupby(["t", "animal", "genotype"], as_index=False).mean(numeric_only=True)
    rows = []
    for t, m in M.groupby("t"):
        wt, ko = m[m.genotype == "WT"].iloc[0], m[m.genotype == "cKO"]
        r = dict(t=t)
        for k, *_ in MEASURES:
            _, p = crawford_howell(wt[k], ko[k].to_numpy())
            r[f"{k}_wt"], r[f"{k}_ko_min"], r[f"{k}_ko_max"], r[f"{k}_p"] = wt[k], ko[k].min(), ko[k].max(), p
            r[f"{k}_outside"] = bool(wt[k] > ko[k].max() or wt[k] < ko[k].min())
        r["min_core_pos_per_section"] = int(sec[sec.t == t].n_core_pos.min())
        rows.append(r)
    R = pd.DataFrame(rows)
    R.to_csv(CP.OUT / "quant" / "neun_threshold_check.csv", index=False)

    # the cut-off itself: two-Gaussian 50% point and Otsu of log q70, core-ML nuclei
    from sklearn.mixture import GaussianMixture
    from skimage.filters import threshold_otsu
    x = np.log(T[T.core].neun_q70_rel.to_numpy())
    gm = GaussianMixture(2, random_state=0).fit(x[:, None])
    lo, hi = np.sort(gm.means_.ravel())
    grid = np.linspace(lo, hi, 4000)[:, None]
    post = gm.predict_proba(grid)[:, int(np.argmax(gm.means_.ravel()))]
    cross = float(np.exp(grid[np.argmin(np.abs(post - 0.5)), 0]))
    otsu = float(np.exp(threshold_otsu(x)))

    # ---- figure
    W, H = 8.5, 6.9
    fig = plt.figure(figsize=(W, H))
    ax_at = lambda x0, y0, w, h: fig.add_axes([x0 / W, 1 - (y0 + h) / H, w / W, h / H])
    pos = [(0.6, 0.45), (2.6, 0.45), (4.6, 0.45), (6.6, 0.45), (0.6, 2.55), (2.6, 2.55), (4.6, 2.55)]
    for (k, yl, title, _), (x0, y0) in zip(MEASURES, pos):
        ax = ax_at(x0, y0, 1.55, 1.45)
        for a, d in M.groupby("animal"):
            g = d.genotype.iloc[0]
            ax.plot(d.t, d[k], color=S.COL[g], lw=1.5 if g == "WT" else 0.8, alpha=1 if g == "WT" else 0.85, zorder=3 if g == "WT" else 2)
        sig = R[f"{k}_p"] < 0.05
        y0_, y1_ = ax.get_ylim()
        ax.fill_between(R.t, y0_, y1_, where=sig, color="0.92", lw=0, zorder=0, step="mid")
        ax.set_ylim(y0_, y1_)
        ax.axvline(USED, color=S.INK2, lw=0.7, ls=(0, (2, 2)))
        ax.set_xlim(TH[0], TH[-1])
        ax.set_xticks([1.2, 1.44, 1.6, 1.8, 2.0], ["1.2", "1.44", "1.6", "1.8", "2.0"])
        ax.set_title(title, loc="left", fontweight="bold")
        ax.set_ylabel(yl)
        ax.set_xlabel("cut-off (× local background)")
        ax.spines[["top", "right"]].set_visible(False)
    # p curves
    ax = ax_at(6.6, 2.55, 1.55, 1.45)
    cols = {"neun_frac": "0.55", "ecc": "#1b1b1b", "elong": "#7a4fbf", "angle": "#c47f00", "c_elong": "#7a4fbf", "c_radial": "#3fbf4a", "c_tang": "#ff5ad1"}
    for k, _, title, st in MEASURES:
        ax.plot(R.t, R[f"{k}_p"], color=cols[k], lw=1.0, ls="-" if st == "fig" else (0, (3, 1.5)), label=title.replace(" (", "\n(") if False else title)
    ax.axhline(0.05, color=S.INK2, lw=0.6)
    ax.axvline(USED, color=S.INK2, lw=0.7, ls=(0, (2, 2)))
    ax.set_yscale("log")
    ax.set_ylim(1e-3, 1)
    ax.set_xlim(TH[0], TH[-1])
    ax.set_xticks([1.2, 1.44, 1.6, 1.8, 2.0], ["1.2", "1.44", "1.6", "1.8", "2.0"])
    ax.set_title("p, WT vs 4 cKO", loc="left", fontweight="bold")
    ax.set_xlabel("cut-off (× local background)")
    ax.set_ylabel("p (Crawford & Howell)")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, -0.32), frameon=False, ncol=1, fontsize=5.5, handlelength=1.6)
    # q70 distribution
    ax = ax_at(0.6, 4.75, 3.0, 1.45)
    bins = np.exp(np.linspace(np.log(0.6), np.log(4.0), 80))
    for g in ("WT", "cKO"):
        v = T[T.core & (T.genotype == g)].neun_q70_rel
        h, e = np.histogram(v, bins, density=True)
        ax.plot(np.repeat(e, 2)[1:-1], np.repeat(h, 2), color=S.COL[g], lw=1.2, label=f"{'WT' if g == 'WT' else 'Ezh2 cKO'} ({len(v):,} core-ML nuclei)")
    for v, nm, ls in ((USED, "1.44 used", "-"), (cross, f"two-Gaussian 50%: {cross:.3f}", (0, (2, 2))), (otsu, f"Otsu: {otsu:.3f}", (0, (4, 1.5)))):
        ax.axvline(v, color=S.INK2, lw=0.7, ls=ls, label=nm)
    ax.set_xscale("log")
    ax.set_xticks([0.75, 1, 1.44, 2, 3, 4], ["0.75", "1", "1.44", "2", "3", "4"])
    ax.minorticks_off()
    ax.set_xlim(0.6, 4)
    ax.set_xlabel("nucleus NeuN / local background (70th percentile)")
    ax.set_ylabel("density")
    ax.set_title("Where the cut-off sits", loc="left", fontweight="bold")
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(loc="upper left", bbox_to_anchor=(1.03, 1.0), frameon=False)
    fig.text(0.6 / W, 1 - 6.55 / H,
             "One line per mouse: WT (thick blue, 1 mouse, 3 sections), Ezh2 cKO (thin orange, 4 mice); each the mean of its sections. Grey band: p < 0.05.\n"
             "Dashed line: the cut-off used (1.44). C–F: the figure's measures (all kept ML nuclei; angle to the IGL perpendicular). Core ML: ≥ 8 µm from the EGL,\n"
             "≥ 15 µm from the IGL; angle to the Laplace field line.", fontsize=6, color=S.INK2, va="top")
    fig.canvas.draw()
    probs = S.qa(fig)
    fig.savefig(OUT / "neun_threshold_check.pdf", dpi=300)
    fig.savefig(OUT / "neun_threshold_check.png", dpi=int(S.MAX_PX / W))
    plt.close(fig)
    print("neun_threshold_check: layout problems:", len(probs))
    for p_ in probs:
        print("   ", p_)

    # ---- numbers
    print(f"core-ML nuclei {int(T.core.sum()):,}: two-Gaussian 50% point {cross:.3f}; Otsu of log q70 {otsu:.3f}")
    print("min core NeuN+ nuclei per section at 1.10 / 1.44 / 2.00:", R.set_index("t").min_core_pos_per_section.loc[[1.10, 1.44, 2.00]].tolist())

    def runs(mask):
        out, start = [], None
        for t, m in zip(R.t, mask):
            if m and start is None:
                start = t
            if not m and start is not None:
                out.append((start, prev))
                start = None
            prev = t
        if start is not None:
            out.append((start, prev))
        return out
    for k, _, title, _ in MEASURES:
        r = R.set_index("t").loc[USED]
        print(f"{title:28s} at 1.44: WT {r[f'{k}_wt']:.3f} cKO {r[f'{k}_ko_min']:.3f}-{r[f'{k}_ko_max']:.3f} p {r[f'{k}_p']:.3f} | "
              f"WT outside cKO range: {runs(R[f'{k}_outside'])} | p<0.05: {runs(R[f'{k}_p'] < 0.05)}")
    for t in (1.30, 1.44, 1.65):
        r = R.set_index("t").loc[t]
        print(f"t={t:.2f}: " + "; ".join(f"{k} WT {r[f'{k}_wt']:.3f} vs {r[f'{k}_ko_min']:.3f}-{r[f'{k}_ko_max']:.3f} (p {r[f'{k}_p']:.3f})" for k, *_ in MEASURES))


if __name__ == "__main__":
    main()
