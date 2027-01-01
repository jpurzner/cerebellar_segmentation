"""
R5e, the metaneuron figure (2026-12-15), from scripts/metaneuron.py collect (outputs/pipeline/quant/metaneuron).

A, B  gallery: 24 core-ML NeuN+ nuclei per genotype (WT: from its 3 sections; cKO: 6 from each mouse),
      turned so the local radial direction (the ML's Laplace field line) is vertical, EGL up; DAPI blue, NeuN green,
      white: the nucleus outline.
C, D  outlines of 160 nuclei per genotype (WT: its sections; cKO: 40 per mouse) in the same frame; black: the
      metaneuron's half-coverage contour.
E, F  the metaneuron: for each point, the share of nuclei that cover it, averaged per mouse, then over mice.
G     each mouse's half-coverage contour.
H, I  long-axis angle to radial of the elongated nuclei (eccentricity >= 0.85), share per 10 deg bin, mice averaged;
      axial, so drawn both ways.
J     the metaneuron's elongation along radial (SD along the field line / SD across it), per mouse; p: Crawford &
      Howell, the WT mouse against the 4 cKO mice.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import metaneuron as MT  # noqa: E402
from ml_radial import crawford_howell  # noqa: E402

plt = S.plt
S.FIG = CP.ROOT / "figures/response"
NEUN, DAPI = "#3fbf4a", "#4f8dff"
SHOW_UM = 8.0                                     # half-width shown


def load():
    Z, T = {}, []
    for p in sorted(MT.OUT.glob("s*.npz")):
        id_ = p.stem
        Z[id_] = dict(np.load(p))
        T.append(pd.read_csv(MT.OUT / f"{id_}.csv.gz"))
    T = pd.concat(T, ignore_index=True)
    meta = T.groupby("section")[["animal", "genotype"]].first()
    return Z, T, meta


def mouse_maps(Z, meta, j=0):
    """per mouse: mean nucleus mask (share covering each point); j = 0 all, 1 elongated."""
    out = {}
    for a, d in meta.groupby("animal"):
        s = sum(Z[i]["sum_mask"][j] for i in d.index)
        n = sum(Z[i]["count"][j] for i in d.index)
        out[a] = (s / n, d.genotype.iloc[0], int(n))
    return out


def moments(P):
    Y, X = MT.frame(MT.NC)
    w = P.sum()
    yb, xb = (P * Y).sum() / w, (P * X).sum() / w
    sr = np.sqrt((P * (Y - yb) ** 2).sum() / w)
    sc = np.sqrt((P * (X - xb) ** 2).sum() / w)
    c = MT.NC // 2
    h = (P[:, c] >= 0.5).sum() * MT.STEP_UM
    wd = (P[c, :] >= 0.5).sum() * MT.STEP_UM
    return sr, sc, h, wd


def pick(Z, meta, g, n_total, rng):
    """(section, crop index) pairs, equal numbers per mouse, spread over the mouse's sections."""
    mice = sorted(meta[meta.genotype == g].animal.unique())
    per = n_total // len(mice)
    out = []
    for a in mice:
        secs = list(meta[meta.animal == a].index)
        pool = [(s_, k) for s_ in secs for k in range(len(Z[s_]["keep_idx"]))]
        sel = rng.choice(len(pool), per, replace=False)
        out += [pool[i] for i in sel]
    rng.shuffle(out)
    return out


def crop_view(a):
    c, h = MT.NC // 2, int(round(SHOW_UM / MT.STEP_UM))
    return a[c - h:c + h + 1, c - h:c + h + 1]


def gallery(ax, Z, items, ncol, lev):
    from skimage.segmentation import find_boundaries
    h = 2 * int(round(SHOW_UM / MT.STEP_UM)) + 1
    gap = 3
    nrow = int(np.ceil(len(items) / ncol))
    canvas = np.ones((nrow * (h + gap) - gap, ncol * (h + gap) - gap, 3))
    for t, (s_, k) in enumerate(items):
        r, c = divmod(t, ncol)
        d = crop_view(Z[s_]["crop_dapi"][k].astype(float))
        n = crop_view(Z[s_]["crop_neun"][k].astype(float))
        m = crop_view(Z[s_]["crop_mask"][k].astype(float)) > 0.5
        dd = np.clip(d / lev[0], 0, 1)[..., None] * np.array(plt.matplotlib.colors.to_rgb(DAPI))
        nn = np.clip(n / lev[1], 0, 1)[..., None] * np.array(plt.matplotlib.colors.to_rgb(NEUN))
        rgb = np.clip(dd + nn, 0, 1)
        rgb[find_boundaries(m, mode="inner")] = 1.0
        canvas[r * (h + gap):r * (h + gap) + h, c * (h + gap):c * (h + gap) + h] = rgb
    ax.imshow(canvas, interpolation="nearest")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    # 5 um bar under the first tile
    ax.plot([2, 2 + 5 / MT.STEP_UM], [h + 1.2] * 2, color=S.INK, lw=1.2, solid_capstyle="butt", clip_on=False)
    return h


def frame_axes(ax, lim=SHOW_UM, label=True):
    ax.set_xlim(-lim, lim)
    ax.set_ylim(lim, -lim)
    ax.set_aspect("equal")
    ax.set_xticks([])
    ax.set_yticks([])
    if label:
        ax.text(0, -lim * 0.97, "EGL", ha="center", va="top", fontsize=5.8, color=S.INK2)
        ax.text(0, lim * 0.97, "IGL", ha="center", va="bottom", fontsize=5.8, color=S.INK2)


def main():
    Z, T, meta = load()
    rng = np.random.default_rng(7)
    Yo, Xo = MT.frame(MT.NC)
    ext = (Xo.min() - MT.STEP_UM / 2, Xo.max() + MT.STEP_UM / 2, Yo.max() + MT.STEP_UM / 2, Yo.min() - MT.STEP_UM / 2)
    maps = mouse_maps(Z, meta)
    gmap = {g: np.mean([m for m, gg, _ in maps.values() if gg == g], 0) for g in ("WT", "cKO")}
    nmice = {g: sum(gg == g for _, gg, _ in maps.values()) for g in ("WT", "cKO")}
    nnuc = {g: sum(n for _, gg, n in maps.values() if gg == g) for g in ("WT", "cKO")}

    fig = plt.figure(figsize=(7.1, 7.3))
    top = fig.add_gridspec(1, 2, left=0.05, right=0.985, top=0.91, bottom=0.645, wspace=0.08)
    mid = fig.add_gridspec(1, 4, left=0.05, right=0.985, top=0.585, bottom=0.385, wspace=0.12)
    bot = fig.add_gridspec(1, 4, left=0.05, right=0.985, top=0.30, bottom=0.135, wspace=0.42)

    # A, B gallery
    lev = [np.percentile(np.concatenate([Z[s_]["crop_dapi"].astype(float).ravel() for s_ in Z]), 99.5),
           np.percentile(np.concatenate([Z[s_]["crop_neun"].astype(float).ravel() for s_ in Z]), 99.5)]
    for i, g in enumerate(("WT", "cKO")):
        ax = fig.add_subplot(top[0, i])
        items = pick(Z, meta, g, 24, rng)
        gallery(ax, Z, items, 6, lev)
        who = "1 mouse, 3 sections" if g == "WT" else "4 mice, 6 nuclei each"
        ax.set_title(f"{'AB'[i]}  {g}: single NeuN+ nuclei ({who})", loc="left", fontweight="bold", color=S.INK)
    fig.text(0.022, 0.84, "EGL", ha="center", va="bottom", fontsize=6, color=S.INK2)
    fig.text(0.022, 0.715, "IGL", ha="center", va="top", fontsize=6, color=S.INK2)
    fig.add_artist(plt.matplotlib.patches.FancyArrowPatch((0.022, 0.72), (0.022, 0.835), transform=fig.transFigure,
                                                         arrowstyle="-|>", mutation_scale=7, color=S.INK2, lw=0.8))

    # C, D outlines; E, F metaneuron
    for i, g in enumerate(("WT", "cKO")):
        ax = fig.add_subplot(mid[0, i])
        for s_, k in pick(Z, meta, g, 160, rng):
            ax.contour(Xo[0], Yo[:, 0], Z[s_]["crop_mask"][k].astype(float), levels=[0.5], colors=[S.COL[g]], linewidths=0.35, alpha=0.35)
        ax.contour(Xo[0], Yo[:, 0], gmap[g], levels=[0.5], colors=[S.INK], linewidths=1.2)
        frame_axes(ax)
        ax.set_title(f"{'CD'[i]}  {g}, 160 outlines", loc="left", fontweight="bold")
        if i == 0:
            ax.plot([-SHOW_UM * 0.9, -SHOW_UM * 0.9 + 5], [SHOW_UM * 0.78] * 2, color=S.INK, lw=1.2, solid_capstyle="butt")
            ax.text(-SHOW_UM * 0.9 + 2.5, SHOW_UM * 0.72, "5 µm", ha="center", va="bottom", fontsize=5.5, color=S.INK2)
    for i, g in enumerate(("WT", "cKO")):
        ax = fig.add_subplot(mid[0, 2 + i])
        im = ax.imshow(gmap[g], cmap="Greys", vmin=0, vmax=1, extent=ext, interpolation="bilinear")
        ax.contour(Xo[0], Yo[:, 0], gmap[g], levels=[0.25, 0.5, 0.75], colors=[S.COL[g]], linewidths=[0.6, 1.2, 0.6])
        frame_axes(ax)
        sr, sc, h, w = moments(gmap[g])
        ax.set_title(f"{'EF'[i]}  {g} metaneuron", loc="left", fontweight="bold")
        ax.text(0.97, 0.03, f"{nnuc[g]:,} nuclei\n{nmice[g]} {'mouse' if nmice[g] == 1 else 'mice'}", transform=ax.transAxes,
                ha="right", va="bottom", fontsize=5.5, color=S.INK2)

    # G per-mouse contours
    ax = fig.add_subplot(bot[0, 0])
    for a, (m, g, n) in maps.items():
        ax.contour(Xo[0], Yo[:, 0], m, levels=[0.5], colors=[S.COL[g]], linewidths=1.4 if g == "WT" else 0.8)
    frame_axes(ax, lim=6.0)
    ax.set_title("G  Each mouse", loc="left", fontweight="bold")
    from matplotlib.lines import Line2D
    ax.legend(handles=[Line2D([], [], color=S.COL["WT"], lw=1.4, label="WT"), Line2D([], [], color=S.COL["cKO"], lw=0.8, label="cKO")],
              loc="lower left", fontsize=5.3, handlelength=1.2, frameon=False, borderaxespad=0.1)

    # H, I rose of the elongated nuclei
    bins = np.arange(-90, 91, 10)
    rows = []
    for i, g in enumerate(("WT", "cKO")):
        ax = fig.add_subplot(bot[0, 1 + i], projection="polar")
        hs = []
        for a, d in T[(T.genotype == g) & (T.eccentricity >= MT.ECC)].groupby("animal"):
            al = -d.angle_frame_deg.to_numpy()                 # clockwise from up, as drawn
            h_, _ = np.histogram(al, bins=bins)
            hs.append(h_ / h_.sum())
        h = np.mean(hs, 0)
        th = np.deg2rad((bins[:-1] + bins[1:]) / 2)
        for off in (0, np.pi):
            ax.bar(th + off, h, width=np.deg2rad(10) * 0.92, color=S.COL[g], alpha=0.85, lw=0)
        ax.set_theta_zero_location("N")
        ax.set_theta_direction(-1)
        ax.set_thetagrids([0, 30, 90, 150, 180, 210, 270, 330], ["EGL", "30°", "", "", "IGL", "", "", ""], fontsize=5.3)
        ax.set_rlim(0, 0.22)
        ax.set_rticks([0.1, 0.2])
        ax.set_yticklabels(["10%", "20%"], fontsize=4.8, color=S.MUTED)
        ax.set_rlabel_position(60)
        ax.grid(lw=0.4, color=S.AXIS)
        ax.set_title(f"{'HI'[i]}  {g}, elongated", loc="left", fontweight="bold", pad=9)

    # J elongation of each mouse's metaneuron
    st = []
    for a, (m, g, n) in maps.items():
        sr, sc, h, w = moments(m)
        per = []                                       # shares per section, then the mouse's mean (as everywhere else)
        for _, sd in T[T.animal == a].groupby("section"):
            e = sd[sd.eccentricity >= MT.ECC]
            per.append(((sd.eccentricity >= MT.ECC).mean(), (e.angle_lap_deg < 30).mean(), (e.angle_lap_deg > 60).mean()))
        el_, ra_, ta_ = np.mean(per, axis=0)
        st.append(dict(animal=a, genotype=g, nuclei=n, elongated_share=el_, radial30_of_elongated=ra_, tangential60_of_elongated=ta_,
                       sd_radial_um=sr, sd_tangential_um=sc,
                       aspect=sr / sc, half_height_um=h, half_width_um=w))
    st = pd.DataFrame(st)
    ax = fig.add_subplot(bot[0, 3])
    for x, g in enumerate(("WT", "cKO")):
        v = st[st.genotype == g].aspect.to_numpy()
        ax.scatter(x + np.linspace(-0.12, 0.12, len(v)) if len(v) > 1 else [x], v, s=26, marker="^", facecolor="white", edgecolor=S.COL[g], lw=1.1, zorder=3)
        if len(v) > 1:
            ax.plot([x - 0.3, x + 0.3], [v.mean()] * 2, color=S.INK, lw=1.0)
    ax.axhline(1, color=S.MUTED, lw=0.6, ls=(0, (2, 2)), zorder=0)
    ax.text(1.5, 1, "round", fontsize=5.3, color=S.MUTED, ha="right", va="bottom")
    ax.set_xticks([0, 1], ["WT\n1 mouse", "cKO\n4 mice"])
    ax.set_xlim(-0.55, 1.55)
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel("radial / tangential extent")
    ax.set_title("J  Metaneuron shape", loc="left", fontweight="bold")
    wt = st[st.genotype == "WT"]
    tests = {}
    for col in ("aspect", "radial30_of_elongated", "elongated_share", "tangential60_of_elongated"):
        t, p = crawford_howell(wt[col].iloc[0], st[st.genotype == "cKO"][col])
        tests[col] = p
    ax.text(0.5, 0.985, f"p = {tests['aspect']:.2g}", transform=ax.transAxes, ha="center", va="top", fontsize=6, color=S.INK2)
    y0, y1 = ax.get_ylim()
    ax.set_ylim(min(y0, 0.98), y1 + 0.15 * (y1 - y0))

    fig.text(0.5, 0.004,
             "NeuN+ nuclei of the core ML (≥ 15 µm from the IGL, ≥ 8 µm from the EGL) on the 14 whole 20x sections of the 2018 litter, each turned so the local radial direction\n"
             "(the field line of a Laplace field across the ML) is vertical, EGL up. A, B: random nuclei, DAPI blue, NeuN green, white outline (Cellpose, cut to the DAPI nucleus); bar 5 µm.\n"
             "C, D: outlines of random nuclei; black, the half-coverage contour of E, F. E, F: share of nuclei covering each point (contours 25, 50, 75 %), averaged per mouse, then over\n"
             "mice. H, I: long-axis angle to radial, eccentricity ≥ 0.85, share per 10° (mean over mice). J: SD of the metaneuron along / across the radial line; p: Crawford & Howell, 3 df.",
             ha="center", va="bottom", fontsize=5.5, color=S.INK2)
    probs = S.save(fig, "R5e_metaneuron")
    out = st.round(4)
    out.to_csv(S.FIG / "R5e_stats.csv", index=False)
    pd.DataFrame([dict(measure=k, p_crawford_howell=v) for k, v in tests.items()]).to_csv(S.FIG / "R5e_tests.csv", index=False)
    pd.set_option("display.width", 200)
    print(out.to_string(index=False))
    print({k: round(v, 4) for k, v in tests.items()}, "layout problems:", probs)


if __name__ == "__main__":
    main()


def neun_gallery(ax, Z, items, ncol, top):
    """the gallery with NeuN alone: green on black, linear from 0 to `top` (the same level as R5e), no outline."""
    h = 2 * int(round(SHOW_UM / MT.STEP_UM)) + 1
    gap = 3
    nrow = int(np.ceil(len(items) / ncol))
    canvas = np.ones((nrow * (h + gap) - gap, ncol * (h + gap) - gap, 3))
    col = np.array(plt.matplotlib.colors.to_rgb(NEUN))
    for t, (s_, k) in enumerate(items):
        r, c = divmod(t, ncol)
        n = crop_view(Z[s_]["crop_neun"][k].astype(float))
        canvas[r * (h + gap):r * (h + gap) + h, c * (h + gap):c * (h + gap) + h] = np.clip(n / top, 0, 1)[..., None] * col
    ax.imshow(canvas, interpolation="nearest")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    ax.plot([2, 2 + 5 / MT.STEP_UM], [h + 1.2] * 2, color=S.INK, lw=1.2, solid_capstyle="butt", clip_on=False)


def neun_only():
    """R5e_neun (2026-12-15; the user: "can you show the if images with just neun signal"): the R5e gallery nuclei with
    NeuN alone, the mean NeuN image in the radial frame (per mouse, then over mice) with the nucleus's half-coverage
    contour, and NeuN along and across the radial line through the centre."""
    Z, T, meta = load()
    rng = np.random.default_rng(7)                       # the same draws as R5e: the same 24 + 24 nuclei
    picks = {g: pick(Z, meta, g, 24, rng) for g in ("WT", "cKO")}
    Yo, Xo = MT.frame(MT.NC)
    ext = (Xo.min() - MT.STEP_UM / 2, Xo.max() + MT.STEP_UM / 2, Yo.max() + MT.STEP_UM / 2, Yo.min() - MT.STEP_UM / 2)
    top = np.percentile(np.concatenate([Z[s_]["crop_neun"].astype(float).ravel() for s_ in Z]), 99.5)
    maps = mouse_maps(Z, meta)
    nmap = {}
    for a, d in meta.groupby("animal"):
        nmap[a] = (sum(Z[i]["sum_neun"][0] for i in d.index) / sum(Z[i]["count"][0] for i in d.index), d.genotype.iloc[0])
    gn = {g: np.mean([m for m, gg in nmap.values() if gg == g], 0) for g in ("WT", "cKO")}
    gm = {g: np.mean([m for m, gg, _ in maps.values() if gg == g], 0) for g in ("WT", "cKO")}

    fig = plt.figure(figsize=(7.1, 5.6))
    topg = fig.add_gridspec(1, 2, left=0.05, right=0.985, top=0.9, bottom=0.555, wspace=0.08)
    bot = fig.add_gridspec(1, 4, left=0.06, right=0.985, top=0.43, bottom=0.17, wspace=0.45)
    for i, g in enumerate(("WT", "cKO")):
        ax = fig.add_subplot(topg[0, i])
        neun_gallery(ax, Z, picks[g], 6, top)
        who = "1 mouse, 3 sections" if g == "WT" else "4 mice, 6 nuclei each"
        ax.set_title(f"{'AB'[i]}  {g}: NeuN alone ({who})", loc="left", fontweight="bold")
    fig.text(0.022, 0.83, "EGL", ha="center", va="bottom", fontsize=6, color=S.INK2)
    fig.text(0.022, 0.625, "IGL", ha="center", va="top", fontsize=6, color=S.INK2)
    fig.add_artist(plt.matplotlib.patches.FancyArrowPatch((0.022, 0.63), (0.022, 0.825), transform=fig.transFigure,
                                                         arrowstyle="-|>", mutation_scale=7, color=S.INK2, lw=0.8))
    vmax = max(np.percentile(m, 99.5) for m in gn.values())
    vmin = min(np.percentile(m, 1) for m in gn.values())
    for i, g in enumerate(("WT", "cKO")):
        ax = fig.add_subplot(bot[0, i])
        ax.imshow(gn[g], cmap="Greys_r", vmin=vmin, vmax=vmax, extent=ext, interpolation="bilinear")
        ax.contour(Xo[0], Yo[:, 0], gm[g], levels=[0.5], colors=[S.COL[g]], linewidths=1.1)
        frame_axes(ax)
        for t_ in ax.texts:
            t_.set_color("white")
        ax.set_title(f"{'CD'[i]}  {g}, mean NeuN", loc="left", fontweight="bold")
    c = MT.NC // 2
    band = int(round(0.5 / MT.STEP_UM))
    for j, (nm, prof) in enumerate((("E  Along radial", lambda m: m[:, c - band:c + band + 1].mean(1)),
                                    ("F  Across radial", lambda m: m[c - band:c + band + 1, :].mean(0)))):
        ax = fig.add_subplot(bot[0, 2 + j])
        x = Yo[:, 0] if j == 0 else Xo[0]
        for a, (m, g) in nmap.items():
            ax.plot(x, prof(m), color=S.COL[g], lw=1.4 if g == "WT" else 0.8)
        ax.set_xlim(-SHOW_UM, SHOW_UM)
        ax.set_xlabel("EGL side ← µm → IGL side" if j == 0 else "µm across the radial line")
        if j == 0:
            ax.set_ylabel("NeuN / section's ML median")
        ax.set_title(nm, loc="left", fontweight="bold")
        ax.grid(axis="x")
    fig.text(0.5, 0.004,
             "A, B: the 48 nuclei of R5e A, B, turned so the local radial direction (the ML's Laplace field line) is vertical, EGL up; NeuN alone, green, linear from 0 to the 99.5th percentile\n"
             "of all crops; bar 5 µm. C, D: mean NeuN over all core-ML NeuN+ nuclei in the same frame, centred on the nucleus centroid, per mouse then over mice (same grey scale); coloured\n"
             "line: the half-coverage contour of the segmented nuclei (R5e E, F). E, F: NeuN along and across the radial line through the centre (1 µm band), one line per mouse\n"
             "(thick: WT). NeuN is divided by the median of the section's ML.",
             ha="center", va="bottom", fontsize=5.5, color=S.INK2)
    probs = S.save(fig, "R5e_metaneuron_neun")
    for a, (m, g) in nmap.items():
        pr, pc = m[:, c - band:c + band + 1].mean(1), m[c - band:c + band + 1, :].mean(0)
        half = lambda p: (p >= (p.max() + np.median(np.r_[p[:8], p[-8:]])) / 2).sum() * MT.STEP_UM
        print(a, g, f"peak {m[c, c]:.2f}  half-max width along radial {half(pr):.2f} um, across {half(pc):.2f} um, ratio {half(pr) / half(pc):.2f}")
    print("layout problems:", probs)
