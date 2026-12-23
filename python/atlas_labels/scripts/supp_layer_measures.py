"""
Figure 3—figure supplement 1 (eLife naming): every layer measured three ways (2026-12-19; outer and
inner EGL added 2026-12-21), the consistency check for Figure 3 H.

    python3 scripts/supp_layer_measures.py      # -> figures/fig3/supp_layer_measures.pdf|png, outputs/pipeline/quant/supp_layer_measures.csv

Rows outer EGL, inner EGL (p27+; scripts/egl_split.py), whole EGL, ML, IGL; columns: thickness along the measured columns (10 % trimmed mean), layer area / length of the
section's surface (mean thickness seen from the surface), layer area / all layer area (share of the section). Fig 3 H
uses column thickness for the outer EGL, inner EGL and ML and area / surface length for the IGL (its lower edge is often past the
column's end; IGL thickness over the columns where it ends inside them, M, is biased against the WT and shown only for
completeness). P: every measure's cKO - WT difference adjusted for litter, as % of the WT mean, with its 95 % CI.
All 25 sections, 4 WT and 7 cKO mice in two litters, drawn alike (figstyle.group_dots(pooled=True)); unit = mouse.
"""
import os
import sys
from pathlib import Path

os.environ["QUANT_SRC"] = "pipeline"
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import quant_figures as QF  # noqa: E402

plt = S.plt
OUT = CP.ROOT / "figures/fig3"
plt.rcParams.update({"font.size": 7, "axes.titlesize": 7.5, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5})
METHODS = (("thick", "Column thickness"), ("per_mm", "Area ÷ surface length"), ("frac", "Share of section area"))
LAYERS = ("oEGL", "iEGL", "EGL", "ML", "IGL")
NAME = {"oEGL": "Outer EGL", "iEGL": "Inner EGL", "EGL": "Whole EGL", "ML": "ML", "IGL": "IGL"}
COLS = {**{(L, m): f"{L}_{c}" for L in ("oEGL", "iEGL") for m, c in (("thick", "thick_tm_um"), ("per_mm", "area_per_mm"), ("frac", "area_frac"))},
        ("EGL", "thick"): "EGL_thick_tm_um", ("ML", "thick"): "ML_thick_tm_um", ("IGL", "thick"): "IGL_thick_complete_tm_um",
        ("EGL", "per_mm"): "EGL_area_per_mm", ("ML", "per_mm"): "ML_area_per_mm", ("IGL", "per_mm"): "IGL_area_per_mm",
        ("EGL", "frac"): "EGL_area_frac", ("ML", "frac"): "ML_area_frac", ("IGL", "frac"): "IGL_area_frac"}
IN_FIG3 = {("oEGL", "thick"), ("iEGL", "thick"), ("ML", "thick"), ("IGL", "per_mm")}
W, H = 7.1, 10.6


def ax_at(fig, x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def main():
    df, _ = QF.load()
    fig = plt.figure(figsize=(W, H))
    rows = []
    letters = iter("ABCDEFGHIJKLMNO")
    cw, x0, axw, axh, y0, rh = 2.3, 0.62, 1.25, 0.96, 0.45, 1.46
    for j, (m, name) in enumerate(METHODS):
        fig.text((x0 + j * cw + axw / 2) / W, 1 - 0.12 / H, name, ha="center", va="top", fontsize=8, fontweight="bold")
    for i, L in enumerate(LAYERS):
        fig.text(0.08 / W, 1 - (y0 + i * rh + axh / 2) / H, NAME[L], ha="left", va="center", fontsize=8.5, fontweight="bold", rotation=90)
        for j, (m, name) in enumerate(METHODS):
            col = COLS[(L, m)]
            ax = ax_at(fig, x0 + j * cw, y0 + i * rh, axw, axh)
            r = S.group_dots(ax, df, col, ylabel="share" if m == "frac" else "µm", title=None, pooled=True, sizes=(9, 30), p_size=6.5)
            ax.set_xticks([0, 1], ["WT", "cKO"])
            if m == "frac":
                ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.2f}"))
            t = f"{next(letters)}  {NAME[L]}" + ("  ·  Fig. 3H" if (L, m) in IN_FIG3 else "")
            if (L, m) == ("IGL", "thick"):
                t += "  ·  biased"
            ax.set_title(t, loc="left", fontweight="bold", fontsize=7.5)
            wt = S.animal_means(df, col).query("genotype == 'WT'")[col].mean()
            rows.append(dict(layer=L, method=name, measure=col, in_fig3=(L, m) in IN_FIG3, wt_mean=wt, diff=r["diff"], lo=r["lo"],
                             hi=r["hi"], p=r["p"], pct=100 * r["diff"] / wt, pct_lo=100 * r["lo"] / wt, pct_hi=100 * r["hi"] / wt,
                             diff_pooled=r["diff_pooled"], p_pooled=r["p_pooled"], n_wt=r["na"], n_cko=r["nb"]))
    st = pd.DataFrame(rows)
    # P: all fifteen differences, % of the WT mean, 95 % CI
    ax = ax_at(fig, 2.05, y0 + len(LAYERS) * rh + 0.12, 3.85, 2.3)
    ys = []
    y = 0
    for i, L in enumerate(LAYERS):
        for j, (m, name) in enumerate(METHODS):
            r = st[(st.layer == L) & (st.method == name)].iloc[0]
            filled = bool(r.in_fig3)
            c = S.INK if (L, m) != ("IGL", "thick") else S.MUTED
            ax.plot([r.pct_lo, r.pct_hi], [y, y], color=c, lw=1.0, solid_capstyle="butt")
            ax.scatter([r.pct], [y], s=26, marker="o", facecolor=c if filled else "white", edgecolor=c, linewidth=1.0, zorder=3)
            ax.text(1.02, y, S.fmt_p(r.p), transform=ax.get_yaxis_transform(), fontsize=6.5, color=S.INK2, va="center", ha="left")
            ys.append((y, f"{NAME[L]}, {name[0].lower() + name[1:]}" + (" (biased)" if (L, m) == ("IGL", "thick") else "")))
            y += 1
        y += 0.6
    ax.axvline(0, color=S.MUTED, lw=0.7, zorder=0)
    ax.set_yticks([v for v, _ in ys], [t for _, t in ys])
    ax.set_ylim(y - 0.6 + 0.3, -0.7)
    ax.tick_params(axis="y", length=0)
    ax.grid(axis="x", color=S.GRID, lw=0.5)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("cKO − WT, adjusted for litter (% of the WT mean, 95% CI)")
    ax.set_title("P  All measures", loc="left", fontweight="bold", fontsize=7.5)
    from matplotlib.lines import Line2D
    hs = [Line2D([], [], marker="o", ls="", markerfacecolor=S.INK, markeredgecolor=S.INK, markersize=5, label="used in Fig. 3H"),
          Line2D([], [], marker="o", ls="", markerfacecolor="white", markeredgecolor=S.INK, markersize=5, label="check")]
    ax.legend(handles=hs, loc="lower right", frameon=False, handletextpad=0.3, fontsize=6.5)
    OUT.mkdir(parents=True, exist_ok=True)
    dpi = int(S.MAX_PX / max(W, H))
    fig.set_dpi(dpi)
    probs = S.qa(fig)
    r_ = fig.canvas.get_renderer()
    bbs = [a.get_tightbbox(r_) for a in fig.axes]
    for i in range(len(bbs)):
        for j in range(i + 1, len(bbs)):
            a, b = bbs[i], bbs[j]
            if min(a.x1, b.x1) - max(a.x0, b.x0) > 1.5 and min(a.y1, b.y1) - max(a.y0, b.y0) > 1.5:
                probs.append(f"axes overlap {i} x {j}")
    fig.savefig(OUT / "supp_layer_measures.pdf", dpi=400)
    fig.savefig(OUT / "supp_layer_measures.png", dpi=dpi)
    plt.close(fig)
    st.to_csv(CP.ROOT / "outputs/pipeline/quant/supp_layer_measures.csv", index=False)
    print("supp_layer_measures:", W, "x", H, "in; layout problems:", len(probs))
    for p_ in probs:
        print("   ", p_)
    pd.set_option("display.width", 200)
    print(st[["layer", "method", "wt_mean", "diff", "pct", "pct_lo", "pct_hi", "p", "p_pooled"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
