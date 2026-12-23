"""
Figures for layer size and stain intensity, WT vs Ezh2 cKO (2026-11-24), from scripts/quant_layers.py outputs.

    python scripts/quant_figures.py        # -> figures/quant/*.png|pdf|svg, outputs/quant/stats.csv
    QUANT_SRC=pipeline python3 scripts/quant_figures.py
                                           # the same figures from the automated pipeline (cerebellum_pipeline.py run,
                                           # then quant): outputs/pipeline/quant -> figures/quant_pipeline; all 25
                                           # sections, including the 2018 wild type (slide position 3)

Pipeline figures use the pipeline's measures (2026-12-12): EGL and ML thickness as 10 % trimmed means over the columns
that reach the IGL (the IGL's lower edge not required), IGL size as IGL area per mm of surface; Q1c shows which
columns are measured and why the earlier rule (IGL ending inside the column) was dropped. Outer / inner EGL (2026-12-21):
the p27 split of scripts/egl_split.py (thickness, stain levels, and the EGL part of the layer profiles); the earlier
depth halves stay in the tables as *_oEGLhalf / *_iEGLhalf.

10x (2017 litter, 1.0239 um/px) and 20x (2018 litter, 0.5119 um/px) are pooled. Unit = mouse (mean of its
sections). Test: cKO - WT by least squares on mouse means with litter as a factor (figstyle.tests); the plain pooled
Welch test and the 2017-litter-only Welch test go to stats.csv beside it. The curated 20x labels cover slide
positions 2, 4, 5 (all cKO) only, so there the genotype difference comes from the 2017 litter; the pipeline set
includes the 2018 wild type (position 3), one WT mouse against four cKO.
"""
import os
import sys
from pathlib import Path

import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore", category=RuntimeWarning)
sys.path.insert(0, str(Path(__file__).parent))
import figstyle as S  # noqa: E402
import quant_layers as QL  # noqa: E402

plt = S.plt
SRC = os.environ.get("QUANT_SRC", "curated")
OUT = QL.OUT
if SRC == "pipeline":
    OUT = QL.ROOT / "outputs/pipeline/quant"
    S.FIG = QL.ROOT / "figures/quant_pipeline"
LABELS = "network labels" if SRC == "pipeline" else "final labels"
PIPE = SRC == "pipeline"
COLS = "measured columns" if PIPE else "complete columns"
# profile curves: (genotype, imaging set), line style, width; a group with no mice is skipped
CURVES = ((("WT", "10x"), "-", 1.4), (("cKO", "10x"), "-", 1.4), (("WT", "20x"), (0, (3, 1.6)), 1.0), (("cKO", "20x"), (0, (3, 1.6)), 1.0))


def load():
    df = pd.read_csv(OUT / "sections.csv")
    P = np.load(OUT / "profiles.npz")
    return df, P


def fig_size(df, stats_rows):
    fig, axs = plt.subplots(2, 4, figsize=(7.1, 4.6))
    top = ([("EGL_thick_tm_um", "EGL thickness (µm)", "A  EGL"), ("ML_thick_tm_um", "ML thickness (µm)", "B  Molecular layer"),
            ("IGL_area_per_mm", "IGL area / surface (µm)", "C  IGL")] if PIPE else
           [("EGL_thick_um", "EGL thickness (µm)", "A  EGL"), ("ML_thick_um", "ML thickness (µm)", "B  Molecular layer"),
            ("IGL_thick_um", "IGL thickness (µm)", "C  IGL")])
    panels = top + [("layers_area_mm2", "labelled area (mm²)", "D  Section size"),
              ("EGL_area_frac", "fraction of labelled area", "E  EGL area"), ("ML_area_frac", "fraction of labelled area", "F  ML area"),
              ("IGL_area_frac", "fraction of labelled area", "G  IGL area"), ("WM_area_frac", "fraction of labelled area", "H  White matter area")]
    for ax, (col, yl, t) in zip(axs.ravel(), panels):
        r = S.group_dots(ax, df, col, ylabel=yl, title=t)
        stats_rows.append(dict(measure=col, **r))
        if col.endswith("frac"):
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.2f}"))
    S.legend_groups(fig)
    note = ("EGL, ML: 10 % trimmed mean over the section's columns that reach the IGL. IGL: its area divided by the length of the surface. "
            if PIPE else "Thickness: median over the section's complete cortical columns (EGL at the surface, IGL ending inside the column). ")
    fig.text(0.5, 0.005, note + f"Areas: {LABELS}. p: cKO vs WT on mouse means, litter as a factor.", ha="center", va="bottom", fontsize=5.8, color=S.INK2)
    fig.subplots_adjust(left=0.075, right=0.985, top=0.885, bottom=0.12, wspace=0.55, hspace=0.75)
    return fig


def _norm_prof(df, P, kind, st):
    """per section profile scaled 0 = its ML, 1 = its IGL (offset and gain cancel)."""
    out = {}
    for _, r in df.iterrows():
        p = P[f"{r.section}__{kind}_{st}"]
        out[r.section] = (p - r[f"{st}_ML"]) / max(r[f"{st}_IGL"] - r[f"{st}_ML"], 1e-6)
    return out


def _group_prof(df, prof, g, m):
    am = []
    for a, d in df[(df.genotype == g) & (df.imaging == m)].groupby("animal"):
        am.append(np.nanmean(np.stack([prof[s] for s in d.section]), 0))
    return np.stack(am) if am else None


def fig_profiles(df, P, stats_rows, kind="layer"):
    stains = ["p27", "NeuN", "DAPI"]
    fig, axs = plt.subplots(2, 3, figsize=(7.1, 4.4), gridspec_kw=dict(height_ratios=[2.2, 1]), sharex=True)
    nb = int(P["nbin"])
    if kind == "layer":
        x = (np.arange(3 * nb) + 0.5) / nb
        xl = ("position in the layer (EGL | ML, each scaled to its thickness in the column | IGL, its first 40 µm)" if PIPE else
              "position in the layer (EGL | ML | IGL, each scaled to its own thickness)")
    else:
        x = P["depth_um"]
        xl = "depth below the surface (µm)"
    for j, st in enumerate(stains):
        prof = _norm_prof(df, P, kind, st)
        ax, axd = axs[0, j], axs[1, j]
        curves = {}
        for (g, m), ls, lw in CURVES:
            A = _group_prof(df, prof, g, m)
            if A is None:
                continue
            mu = np.nanmean(A, 0)
            se = np.nanstd(A, 0, ddof=1) / np.sqrt(np.isfinite(A).sum(0))
            curves[(g, m)] = A
            if m == "10x":
                ax.fill_between(x, mu - se, mu + se, color=S.COL[g], alpha=0.18, lw=0)
            ax.plot(x, mu, color=S.COL[g], ls=ls, lw=lw, label=f"{g} {m}")
        ax.axhline(0, color=S.AXIS, lw=0.5, zorder=0)
        ax.axhline(1, color=S.AXIS, lw=0.5, zorder=0)
        ax.set_title(f"{'ABC'[j]}  {st}", loc="left", fontweight="bold")
        if j == 0:
            ax.set_ylabel("intensity (0 = section's ML, 1 = its IGL)")
        d, lo, hi = S.ols_curves(curves)
        axd.fill_between(x, lo, hi, color=S.CKO, alpha=0.18, lw=0)
        axd.plot(x, d, color=S.CKO, lw=1.2)
        axd.axhline(0, color=S.INK2, lw=0.6)
        if j == 0:
            axd.set_ylabel("cKO − WT, litter-adj.\n95 % CI")
        axd.set_title(f"{'DEF'[j]}  difference, {st}", loc="left", fontweight="bold")
        axd.set_xlabel("")
        if kind == "layer":
            for v in (1, 2):
                for a_ in (ax, axd):
                    a_.axvline(v, color=S.MUTED, lw=0.6, ls=(0, (2, 2)), zorder=0)
            y1 = ax.get_ylim()[1]
            if PIPE:                                       # outer | inner EGL (p27 split), each scaled to its own thickness
                for a_ in (ax, axd):
                    a_.axvline(0.5, color=S.MUTED, lw=0.5, ls=(0, (1, 2)), zorder=0)
            for v, nm in (((0.25, "oEGL"), (0.75, "iEGL")) if PIPE else ((0.5, "EGL"),)) + ((1.5, "ML"), (2.5, "IGL, first 40 µm" if PIPE else "IGL")):
                ax.text(v, 1.0, nm, transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6, color=S.INK2)
            ax.set_xlim(0, 3)
            axd.set_xticks([0, 0.5, 1, 1.5, 2, 2.5, 3], ["", "", "", "", "", "", ""])
            ax.set_title(f"{'ABC'[j]}  {st}", loc="left", fontweight="bold", pad=10)
        else:
            ax.set_xlim(0, 240)
        for k_, (seg, nm) in enumerate(((slice(0, nb // 2), "oEGL"), (slice(nb // 2, nb), "iEGL"), (slice(nb, 2 * nb), "ML"), (slice(2 * nb, 3 * nb), "IGL"))) if kind == "layer" else []:
            am = pd.DataFrame([dict(genotype=g, imaging=m, v=v) for (g, m), A in curves.items() if A is not None for v in np.nanmean(A[:, seg], 1)])
            stats_rows.append(dict(measure=f"profile_{st}_{nm}_ml_igl_scale", **S.tests(am, "v")))
    fig.text(0.535, 0.055, xl, ha="center", va="bottom", fontsize=7, color=S.INK)
    ax = axs[0, 0]
    ax.legend(loc="upper left", bbox_to_anchor=(0.0, 0.93), handlelength=1.6)
    fig.text(0.5, 0.005, f"Median over each section's {COLS}, mean over its sections per mouse; bands: ± SEM over mice (10x). "
             "D-F: cKO − WT on mouse means with litter as a factor, 95 % CI.", ha="center", va="bottom", fontsize=5.8, color=S.INK2)
    fig.subplots_adjust(left=0.085, right=0.985, top=0.92, bottom=0.15, wspace=0.28, hspace=0.42)
    return fig


def fig_intensity(df, stats_rows):
    stains = ["p27", "NeuN", "DAPI"]
    layers = [("oEGL", "outer EGL"), ("iEGL", "inner EGL"), ("IGL", "IGL")]
    fig, axs = plt.subplots(3, 3, figsize=(7.1, 6.4))
    for i, st in enumerate(stains):
        for j, (ly, nm) in enumerate(layers):
            ax = axs[i, j]
            col = f"{st}_{ly}_rel_ML"
            r = S.group_dots(ax, df, col, ylabel=f"{st}, {nm} / ML" if j == 0 else f"{nm} / ML", title=f"{'ABCDEFGHI'[3 * i + j]}  {st}, {nm}")
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.2f}"))
            stats_rows.append(dict(measure=col, **r))
    S.legend_groups(fig)
    fig.text(0.5, 0.004, ("Mean stain in the layer in each measured column (IGL: to its bottom or the column's end), median over the section, divided by the same for its ML\n"
                          if PIPE else "Mean stain in the layer over each complete column, median over the section, divided by the same for the section's ML\n") +
             "(camera offset subtracted on the 10x set). " + ("Outer / inner EGL: the p27\u2212 / p27+ parts of each column's EGL (so p27 is low / high there by construction). "
 if PIPE else "Inner / outer EGL = deeper / outer half of each column's EGL. ") + "p: cKO vs WT on mouse means, litter as a factor.",
             ha="center", va="bottom", fontsize=5.8, color=S.INK2)
    fig.subplots_adjust(left=0.085, right=0.985, top=0.925, bottom=0.075, wspace=0.5, hspace=0.62)
    return fig


def fig_columns(df):
    """supplement: per-mouse distributions of column thickness, both litters (20x dashed)."""
    lys = ("EGL", "ML") if PIPE else ("EGL", "ML", "IGL")
    fig, axs = plt.subplots(1, len(lys), figsize=(7.1, 2.5))
    for ax, ly in zip(axs, lys):
        allv, kk, tags = [], 0, []
        nm_ = df.groupby(["animal", "imaging"]).ngroups
        for g in ("WT", "cKO"):
            for (a, m), d in df[df.genotype == g].groupby(["animal", "imaging"]):
                v = np.concatenate([(lambda C: C[f"thick_{ly}"][C["counted"]])(np.load(OUT / f"columns_{s}.npz")) for s in d.section])
                xs = np.sort(v)
                allv.append(xs)
                ax.plot(xs, np.linspace(0, 1, len(xs)), color=S.COL[g], lw=1.0 if m == "10x" else 0.9, alpha=0.9,
                        ls="-" if m == "10x" else (0, (3, 1.6)))
                f = 0.07 + 0.86 * kk / max(nm_ - 1, 1)     # tag heights spread within the curve
                kk += 1
                xi = xs[min(int(f * len(xs)), len(xs) - 1)]
                tags.append((xi, f, a.split("-")[1]))
        lo, hi = np.percentile(np.concatenate(allv), [0.5, 99.5])
        x0, x1 = max(0, lo - 4), hi + 6
        ax.set_xlim(x0, x1)
        for xi, f, t in tags:                       # mouse tag right of its curve, or left of it near the axis end
            xi = min(max(xi, x0), x1)
            right = xi + 1.5 < x1 - 0.06 * (x1 - x0)
            ax.text(xi + 1.5 if right else xi - 1.5, f, t, fontsize=5.5, color=S.INK2, ha="left" if right else "right", va="center")
        ax.set_xlabel(f"{ly} thickness per column (µm)")
        ax.set_title(f"{'ABC'[['EGL', 'ML', 'IGL'].index(ly)]}  {ly}", loc="left", fontweight="bold")
        ax.grid(axis="x")
    axs[0].set_ylabel("fraction of columns")
    from matplotlib.lines import Line2D
    hs = []
    for m, nm, lw, ls in (("10x", "2017 litter", 1.2, "-"), ("20x", "2018 litter", 0.9, (0, (3, 1.6)))):
        for g in ("WT", "cKO"):
            ids = sorted(df[(df.genotype == g) & (df.imaging == m)].animal.unique())
            if ids:
                who = ", ".join(a.split("-")[1] for a in ids)
                hs.append(Line2D([], [], color=S.COL[g], lw=lw, ls=ls, label=f"{g}, {nm} ({'slide position ' if m == '20x' else ''}{who})"))
    fig.legend(handles=hs, loc="upper center", ncol=min(len(hs), 4), bbox_to_anchor=(0.5, 1.0))
    fig.subplots_adjust(left=0.08, right=0.965, top=0.8, bottom=0.18, wspace=0.3)
    if PIPE:
        fig.text(0.5, 0.005, "Columns that reach the IGL, not within 50 µm of a flattening error.", ha="center", va="bottom", fontsize=5.8, color=S.INK2)
    return fig


def fig_coverage(df, stats_rows):
    """pipeline supplement: which columns are measured. Requiring the IGL to end inside the column (the earlier rule)
    keeps less of the WT surface than of the cKO, and the WT IGL it keeps is the thin part."""
    fig, axs = plt.subplots(1, 3, figsize=(7.1, 2.6))
    panels = [("counted_frac", "share of the surface", "A  Measured"), ("complete_frac", "share of the surface", "B  IGL ends in column"),
              ("IGL_thick_complete_tm_um", "IGL thickness (µm)", "C  IGL, those columns")]
    for ax, (col, yl, t) in zip(axs, panels):
        r = S.group_dots(ax, df, col, ylabel=yl, title=t)
        stats_rows.append(dict(measure=col, **r))
        if col.endswith("frac"):
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.2f}"))
    S.legend_groups(fig)
    fig.text(0.5, 0.005, "A: columns that reach the IGL, not within 50 µm of a flattening error (used for EGL and ML). B: those in which the IGL also ends\n"
             "before the column does (300 µm or the folium midline), the earlier rule. C: IGL thickness, 10 % trimmed mean, over B's columns only.",
             ha="center", va="bottom", fontsize=5.8, color=S.INK2)
    fig.subplots_adjust(left=0.08, right=0.985, top=0.8, bottom=0.25, wspace=0.55)
    return fig


def fig_iegl(df, P, stats_rows):
    """the p27+ inner EGL and the p27- outer EGL (the paper's iEGL / oEGL), and thickness as trimmed means."""
    fig, axs = plt.subplots(2, 4, figsize=(7.1, 4.6))
    panels = ([("iEGL_thick_tm_um", "p27+ inner EGL (\u00b5m)", "A  Inner EGL (p27+)"),
               ("oEGL_thick_tm_um", "p27\u2212 outer EGL (\u00b5m)", "B  Outer EGL (p27\u2212)"),
               ("iEGL_frac", "p27+ share of the EGL", "C  Inner share")] if PIPE else
              [("iEGLp27_thick_tm_um", "p27+ inner EGL (\u00b5m)", "A  Inner EGL (p27+)"),
               ("oEGLp27_thick_tm_um", "p27\u2212 outer EGL (\u00b5m)", "B  Outer EGL (p27\u2212)"),
               ("iEGLp27_frac", "p27+ share of the EGL", "C  Inner share")])
    for ax, (col, yl, t) in zip(axs[0, :3], panels):
        r = S.group_dots(ax, df, col, ylabel=yl, title=t)
        stats_rows.append(dict(measure=col, **r))
        if col.endswith("frac"):
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.2f}"))
    # p27 across the EGL only (layer coordinate 0-1), ML = 0, IGL = 1
    ax = axs[0, 3]
    nb = int(P["nbin"])
    prof = _norm_prof(df, P, "layer", "p27")
    x = (np.arange(nb) + 0.5) / nb
    for (g, m), ls, lw in CURVES:
        A = _group_prof(df, prof, g, m)
        if A is None:
            continue
        A = A[:, :nb]
        mu = np.nanmean(A, 0)
        se = np.nanstd(A, 0, ddof=1) / np.sqrt(np.isfinite(A).sum(0))
        if m == "10x":
            ax.fill_between(x, mu - se, mu + se, color=S.COL[g], alpha=0.18, lw=0)
        ax.plot(x, mu, color=S.COL[g], ls=ls, lw=lw, label=f"{g} {m}")
    ax.axhline(QL.PIEGL[0], color=S.MUTED, lw=0.6, ls=(0, (2, 2)), zorder=0)
    ax.text(0.97, QL.PIEGL[0] - 0.02, "p27+ cut", fontsize=5.5, color=S.MUTED, ha="right", va="top")
    ax.set_xlim(0, 1)
    if PIPE:
        ax.axvline(0.5, color=S.MUTED, lw=0.5, ls=(0, (1, 2)), zorder=0)
        ax.set_xticks([0.25, 0.75], ["outer", "inner"])
    ax.set_xlabel("EGL part, scaled" if PIPE else "depth in EGL (0 top, 1 bottom)")
    ax.set_ylabel("p27 (0 = ML, 1 = IGL)")
    ax.set_title("D  p27 through the EGL", loc="left", fontweight="bold")
    ax.legend(loc="upper left", handlelength=1.6)
    bottom = ([("EGL_thick_um", "EGL (\u00b5m)", "E  EGL, median"), ("ML_thick_um", "ML (\u00b5m)", "F  ML, median"),
               ("oEGL_thick_tm_um_mid40", "outer EGL, cut 0.4 (\u00b5m)", "G  Outer EGL, cut 0.4"),
               ("oEGL_thick_tm_um_mid60", "outer EGL, cut 0.6 (\u00b5m)", "H  Outer EGL, cut 0.6")] if PIPE else
              [("EGL_thick_tm_um", "EGL (\u00b5m)", "E  EGL, trimmed mean"), ("ML_thick_tm_um", "ML (\u00b5m)", "F  ML, trimmed mean"),
               ("IGL_thick_tm_um", "IGL (\u00b5m)", "G  IGL, trimmed mean"), ("iEGLp27_60_frac", "p27+ share, cut at 0.6", "H  Inner share, stricter")])
    for ax, (col, yl, t) in zip(axs[1], bottom):
        r = S.group_dots(ax, df, col, ylabel=yl, title=t)
        stats_rows.append(dict(measure=col, **r))
        if col.endswith("frac"):
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.2f}"))
    S.legend_groups(fig)
    note = ("Outer / inner EGL: one boundary per column at the upper edge of the p27+ band (p27 past half way from the local ML level to the local IGL level;\n"
            "G, H: 0.4 and 0.6), continuous along the surface (scripts/egl_split.py). A, B: 10 % trimmed means over the measured columns; E, F: medians. "
            "p: cKO vs WT on mouse means, litter as a factor."
            if PIPE else
            "p27+ inner EGL: EGL samples whose p27 is past half way from the section's ML level to its IGL level (H: 0.6). "
            "A, B, E-G: 10 % trimmed means over columns\n(the medians of Figure 1 move in sample steps: 2 \u00b5m at 20x, 3.15 \u00b5m at 10x). p: cKO vs WT on mouse means, litter as a factor.")
    fig.text(0.5, 0.004, note, ha="center", va="bottom", fontsize=5.8, color=S.INK2)
    fig.subplots_adjust(left=0.075, right=0.985, top=0.885, bottom=0.15, wspace=0.6, hspace=0.75)
    return fig


def main():
    df, P = load()
    rows = []
    probs = {}
    probs["Q1_layer_size"] = S.save(fig_size(df, rows), "Q1_layer_size")
    probs["Q2_profiles_layer"] = S.save(fig_profiles(df, P, rows, "layer"), "Q2_profiles_layer")
    probs["Q2s_profiles_depth"] = S.save(fig_profiles(df, P, [], "depth"), "Q2s_profiles_depth")
    probs["Q3_layer_intensity"] = S.save(fig_intensity(df, rows), "Q3_layer_intensity")
    probs["Q1s_column_thickness"] = S.save(fig_columns(df), "Q1s_column_thickness")
    probs["Q5_inner_egl"] = S.save(fig_iegl(df, P, rows), "Q5_inner_egl")
    if PIPE:
        probs["Q1c_columns_measured"] = S.save(fig_coverage(df, rows), "Q1c_columns_measured")
    checks = ("EGL_stain_thick_tm_um", "ML_stain_thick_tm_um", "IGLtop_depth_tm_um", "IGLtop_stain_depth_tm_um", "counted_frac",
              "IGL_area_per_mm", "EGL_area_per_mm", "ML_area_per_mm", "complete_frac", "igl_bottom_unseen_frac", "nocount_no_egl_frac",
              "nocount_no_igl_frac", "nocount_near_error_frac", "EGL_thick_tm_um", "ML_thick_tm_um", "IGL_thick_complete_tm_um")
    done = {r["measure"] for r in rows}
    for col in [c for c in checks if c in df.columns and c not in done]:   # label and column-selection checks, no figure
        am = S.animal_means(df, col)
        rows.append(dict(measure=col, **S.tests(am, col)))
    st = pd.DataFrame(rows)
    st.to_csv(OUT / "stats.csv", index=False)
    pd.set_option("display.width", 200)
    print(st.round(4).to_string(index=False))
    return probs


if __name__ == "__main__":
    main()
