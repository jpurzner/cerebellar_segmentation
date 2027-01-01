"""
Options for panel I of the NeuN figure (the metaneuron), each drawn at the size it would have in the figure's I slot
(about 1.35 x 2.3 in, right of the gallery).  2026-12-20.

    python3 scripts/neun_I_options.py      # -> figures/neun/I_options.pdf, .png

1  current: coverage map (share of nuclei covering each point, mice averaged), grey, 25/50/75% contours in the
   genotype colour; WT and cKO stacked
2  average image, as H: the mean turned NeuN and DAPI crops (each nucleus divided by its section's ML median, averaged
   per mouse, then over mice), greyscale, one scale per channel for both genotypes (black = 1st percentile, white =
   99.8th); yellow: the 50% coverage contour
3  overlay: the 50% coverage regions of WT and cKO as see-through fills in one frame, 25/75% contours thin
4  difference: cKO - WT coverage, diverging WT blue / grey / cKO orange; both 50% contours on top
5  each mouse: one 50% contour per mouse (WT 1, cKO 4), same frame
6  all nuclei overlapping: the outline of every nucleus (metaneuron_outlines.py: 3,402 WT, 8,997 cKO) in the turned
   frame, WT and cKO stacked; line opacity 55 / n so the two genotypes carry the same total ink; black: 50% coverage
7  as 6, both genotypes in one frame
"""
import os
import sys
from pathlib import Path

os.environ["QUANT_SRC"] = "pipeline"
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import metaneuron as MT  # noqa: E402
import metaneuron_figure as ME  # noqa: E402

plt = S.plt
from matplotlib.colors import LinearSegmentedColormap  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
from matplotlib.patches import Patch  # noqa: E402

OUT = CP.ROOT / "figures/neun"
W, H = 8.5, 6.3
GENO = {"WT": "WT", "cKO": "Ezh2 cKO"}
OUTLINE_C = "#ffd000"
plt.rcParams.update({"font.size": 7, "axes.titlesize": 7.5, "legend.fontsize": 6})
TITLE = dict(loc="left", fontsize=7.5, fontweight="bold", pad=3)
L = ME.SHOW_UM


def ax_at(fig, x, y, w, h):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H])


def data():
    Z, T, meta = ME.load()
    Yo, Xo = MT.frame(MT.NC)
    ext = (Xo.min() - MT.STEP_UM / 2, Xo.max() + MT.STEP_UM / 2, Yo.max() + MT.STEP_UM / 2, Yo.min() - MT.STEP_UM / 2)
    maps = ME.mouse_maps(Z, meta)
    gmap = {g: np.mean([m for m, gg, _ in maps.values() if gg == g], 0) for g in ("WT", "cKO")}
    img = {}
    for ch in ("neun", "dapi"):
        per_mouse = {}
        for a, d in meta.groupby("animal"):
            per_mouse[a] = (sum(Z[i][f"sum_{ch}"][0] for i in d.index) / sum(Z[i]["count"][0] for i in d.index), d.genotype.iloc[0])
        img[ch] = {g: np.mean([m for m, gg in per_mouse.values() if gg == g], 0) for g in ("WT", "cKO")}
    outl = {"WT": [], "cKO": []}
    for f in sorted(MT.OUT.glob("outlines_s*.npz")):
        o = np.load(f)
        xy, st = o["xy"], o["start"]
        outl[str(o["genotype"])] += [xy[st[i]:st[i + 1]] for i in range(len(st) - 1)]
    return dict(Yo=Yo, Xo=Xo, ext=ext, maps=maps, gmap=gmap, img=img, outl=outl)


def outlines(ax, D, g, lw=0.25):
    from matplotlib.collections import LineCollection
    P = D["outl"][g]
    lc = LineCollection([np.vstack([q, q[:1]]) for q in P], colors=[S.COL[g]], linewidths=lw, alpha=min(0.5, 55 / len(P)),
                        rasterized=True)
    ax.add_collection(lc)
    return len(P)


def opt6(fig, x, y, D):                                     # every outline, stacked
    mw = 1.0
    for i, g in enumerate(("WT", "cKO")):
        ax = ax_at(fig, x, y + i * (mw + 0.3), mw, mw)
        n = outlines(ax, D, g)
        ax.contour(D["Xo"][0], D["Yo"][:, 0], D["gmap"][g], levels=[0.5], colors=["black"], linewidths=1.0)
        frame(ax)
        ax.set_title(f"{GENO[g]}, all nuclei", **TITLE)
        ax.text(0.97, 0.03, f"{n:,}", transform=ax.transAxes, ha="right", va="bottom", fontsize=6, color=S.INK2)
    fig.text(x / W, 1 - (y + 2 * mw + 0.3 + 0.05) / H, "black: 50% coverage", ha="left", va="top", fontsize=6, color=S.INK2)


def opt7(fig, x, y, D):                                     # every outline, one frame
    s = 1.3
    ax = ax_at(fig, x, y, s, s)
    for g in ("cKO", "WT"):
        outlines(ax, D, g, lw=0.22)
    for g in ("WT", "cKO"):
        ax.contour(D["Xo"][0], D["Yo"][:, 0], D["gmap"][g], levels=[0.5], colors=["#0b3d7a" if g == "WT" else "#8a3000"],
                   linewidths=1.1)
    frame(ax)
    ax.set_title("All nuclei, overlaid", **TITLE)
    hs = [Line2D([], [], color=S.COL[g], lw=1.2, label=f"{GENO[g]} ({len(D['outl'][g]):,})") for g in ("WT", "cKO")]
    hs.append(Line2D([], [], color="0.2", lw=1.1, label="dark: 50% coverage"))
    fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(x / W, 1 - (y + s + 0.05) / H), frameon=False, handlelength=1.2)


def frame(ax, label=True):
    ME.frame_axes(ax, label=label)


def opt1(fig, x, y, D):                                     # as in the figure now
    mw = 1.0
    for i, g in enumerate(("WT", "cKO")):
        ax = ax_at(fig, x, y + i * (mw + 0.3), mw, mw)
        ax.imshow(D["gmap"][g], cmap="Greys", vmin=0, vmax=1, extent=D["ext"], interpolation="bilinear")
        ax.contour(D["Xo"][0], D["Yo"][:, 0], D["gmap"][g], levels=[0.25, 0.5, 0.75], colors=[S.COL[g]], linewidths=[0.6, 1.2, 0.6])
        frame(ax)
        ax.set_title(f"{GENO[g]} metaneuron", **TITLE)


def opt2(fig, x, y, D):                                     # average NeuN | DAPI, like H
    t, gap = 0.64, 0.04
    # one grey scale per channel for both genotypes: black = the lower background (1st percentile), white = 99.8th
    vmin = {ch: min(np.percentile(D["img"][ch][g], 1) for g in ("WT", "cKO")) for ch in ("neun", "dapi")}
    vmax = {ch: max(np.percentile(D["img"][ch][g], 99.8) for g in ("WT", "cKO")) for ch in ("neun", "dapi")}
    for i, g in enumerate(("WT", "cKO")):
        for j, (ch, nm) in enumerate((("neun", "NeuN"), ("dapi", "DAPI"))):
            ax = ax_at(fig, x + j * (t + gap), y + i * (t + 0.42), t, t)
            ax.imshow(D["img"][ch][g], cmap="gray", vmin=vmin[ch], vmax=vmax[ch], extent=D["ext"], interpolation="bilinear")
            ax.contour(D["Xo"][0], D["Yo"][:, 0], D["gmap"][g], levels=[0.5], colors=[OUTLINE_C], linewidths=0.8)
            frame(ax, label=False)
            for sp in ax.spines.values():
                sp.set_visible(False)
            ax.text(0.5, 1.02, nm, transform=ax.transAxes, ha="center", va="bottom", fontsize=6, color=S.INK2)
            if j == 0:
                ax.text(0, 1.17, f"{GENO[g]} average nucleus", transform=ax.transAxes, ha="left", va="bottom", fontsize=7.5,
                        fontweight="bold")
            if i == 1 and j == 0:
                ax.plot([-L + 0.6, -L + 0.6 + 5], [L - 0.8] * 2, color="white", lw=1.2, solid_capstyle="butt")
    fig.text((x + 2 * t + gap) / W, 1 - (y + 2 * t + 0.42 + 0.05) / H, "EGL up; yellow: 50% coverage;\nbar 5 µm", ha="right",
             va="top", fontsize=6, color=S.INK2)


def opt3(fig, x, y, D):                                     # 50% regions as see-through fills
    s = 1.3
    ax = ax_at(fig, x, y, s, s)
    for g in ("WT", "cKO"):
        ax.contourf(D["Xo"][0], D["Yo"][:, 0], D["gmap"][g], levels=[0.5, 1.01], colors=[S.COL[g]], alpha=0.35)
        ax.contour(D["Xo"][0], D["Yo"][:, 0], D["gmap"][g], levels=[0.25, 0.5, 0.75], colors=[S.COL[g]], linewidths=[0.5, 1.2, 0.5])
    frame(ax)
    ax.set_title("Metaneurons overlaid", **TITLE)
    hs = [Patch(fc=S.COL[g], alpha=0.5, ec=S.COL[g], label=f"{GENO[g]}, 50% coverage") for g in ("WT", "cKO")]
    hs.append(Line2D([], [], color="0.4", lw=0.5, label="thin: 25%, 75%"))
    fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(x / W, 1 - (y + s + 0.05) / H), frameon=False, handlelength=1.2)


def opt4(fig, x, y, D):                                     # difference map
    s = 1.3
    ax = ax_at(fig, x, y, s, s)
    dif = D["gmap"]["cKO"] - D["gmap"]["WT"]
    m = np.nanmax(np.abs(dif))
    cmap = LinearSegmentedColormap.from_list("wt_ko", [S.COL["WT"], "#ececec", S.COL["cKO"]])
    im = ax.imshow(dif, cmap=cmap, vmin=-m, vmax=m, extent=D["ext"], interpolation="bilinear")
    for g in ("WT", "cKO"):
        ax.contour(D["Xo"][0], D["Yo"][:, 0], D["gmap"][g], levels=[0.5], colors=[S.COL[g]], linewidths=1.0,
                   linestyles=["solid" if g == "WT" else "dashed"])
    frame(ax)
    ax.set_title("cKO − WT coverage", **TITLE)
    cax = ax_at(fig, x, y + s + 0.12, s, 0.07)
    cb = fig.colorbar(im, cax=cax, orientation="horizontal")
    cb.set_ticks([-m, 0, m], labels=[f"{-m:.2f}\nmore WT", "0", f"+{m:.2f}\nmore cKO"])
    cb.ax.tick_params(labelsize=5.5, length=2)
    cb.outline.set_linewidth(0.4)
    fig.text(x / W, 1 - (y + s + 0.52) / H, "lines: 50% coverage,\nWT solid, cKO dashed", ha="left", va="top", fontsize=6, color=S.INK2)
    return m


def opt5(fig, x, y, D):                                     # one contour per mouse
    s = 1.3
    ax = ax_at(fig, x, y, s, s)
    for a, (mp, g, n) in sorted(D["maps"].items(), key=lambda t: t[1][1] == "WT"):
        ax.contour(D["Xo"][0], D["Yo"][:, 0], mp, levels=[0.5], colors=[S.COL[g]], linewidths=1.4 if g == "WT" else 0.8,
                   alpha=1.0 if g == "WT" else 0.85)
    frame(ax)
    ax.set_title("Each mouse, 50% coverage", **TITLE)
    hs = [Line2D([], [], color=S.COL["WT"], lw=1.4, label="WT (1 mouse)"),
          Line2D([], [], color=S.COL["cKO"], lw=0.8, label="Ezh2 cKO (4 mice,\none line each)")]
    fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(x / W, 1 - (y + s + 0.05) / H), frameon=False, handlelength=1.4)


def main():
    D = data()
    fig = plt.figure(figsize=(W, H))
    y = 0.62
    names = ["1  Now: coverage maps", "2  Average image, like H", "3  Overlaid fills", "4  Difference map", "5  Each mouse"]
    xs = [0.3, 1.95, 3.6, 5.2, 6.85]
    for x, nm, f in zip(xs, names, (opt1, opt2, opt3, opt4, opt5)):
        fig.text(x / W, 1 - 0.12 / H, nm, ha="left", va="top", fontsize=8.5, fontweight="bold", color=S.INK)
        r = f(fig, x, y, D)
        if f is opt4:
            m = r
    y2 = 3.75
    for x, nm, f in zip(xs[:2], ["6  All nuclei overlapping", "7  All nuclei, one frame"], (opt6, opt7)):
        fig.text(x / W, 1 - (y2 - 0.5) / H, nm, ha="left", va="top", fontsize=8.5, fontweight="bold", color=S.INK)
        f(fig, x, y2, D)
    OUT.mkdir(parents=True, exist_ok=True)
    fig.canvas.draw()
    probs = S.qa(fig)
    rr = fig.canvas.get_renderer()
    ext = [a.get_tightbbox(rr).transformed(fig.dpi_scale_trans.inverted()) for a in fig.axes]
    print("ink x %.2f-%.2f, y %.2f-%.2f in (sheet %.1f x %.2f)" % (min(e.x0 for e in ext), max(e.x1 for e in ext),
                                                                 H - max(e.y1 for e in ext), H - min(e.y0 for e in ext), W, H))
    fig.savefig(OUT / "I_options.pdf", dpi=400)
    fig.savefig(OUT / "I_options.png", dpi=int(S.MAX_PX / W))
    plt.close(fig)
    print("I_options: layout problems:", len(probs))
    for p_ in probs:
        print("   ", p_)
    g = D["gmap"]
    print("max |cKO - WT| coverage %.3f; 50%% area WT %.1f um2, cKO %.1f um2" % (m, (g["WT"] >= 0.5).sum() * MT.STEP_UM ** 2,
                                                                          (g["cKO"] >= 0.5).sum() * MT.STEP_UM ** 2))
    c = MT.NC // 2
    for k in ("WT", "cKO"):
        print(k, "50%% height %.2f um, width %.2f um" % ((g[k][:, c] >= 0.5).sum() * MT.STEP_UM, (g[k][c, :] >= 0.5).sum() * MT.STEP_UM),
              "| avg image ranges: NeuN %.2f-%.2f, DAPI %.2f-%.2f" % (D["img"]["neun"][k].min(), D["img"]["neun"][k].max(),
                                                                     D["img"]["dapi"][k].min(), D["img"]["dapi"][k].max()))


if __name__ == "__main__":
    main()
