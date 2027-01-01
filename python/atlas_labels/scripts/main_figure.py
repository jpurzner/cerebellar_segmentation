"""
Main figure, layers and molecular-layer nuclei, WT vs Ezh2 cKO (2026-12-19): assembled from the figures picked as
"main" on the figure board (artifact a427433c, db "choices"): layer segmentation 20x (s3_3 WT, s3_5 cKO), Q1 layer
size, the per-section nuclei pages of s3_3 (WT) and s3_5 (cKO; replaced s2_1 2026-12-19), Q4 molecular-layer nuclei.

    python3 scripts/main_figure.py      # -> figures/main/main_figure.png (preview, <= 1900 px), .pdf, _print.png (300 dpi)

Every panel is redrawn with the code of the figure it comes from (nothing is re-measured):
  A-F   layer_segmentation_figure (merge, fills, choose_zoom, columns); whole sections at one scale
  G-I   quant_figures.fig_size panels A-C (QUANT_SRC=pipeline: both litters, test with litter as a factor)
  J, K  ml_nuclei_sections_figure.overview, the two overviews at one scale, each centred over its windows; boxes 1-3 =
        the page's windows 1, 3, 5 (first tip, first fissure base, first straight stretch)
  J1-K3 the page windows (R.show / field_lines / borders / core_lines / outlines_all)
  L-P   ml_nuclei_figures.fig_main panels A-E (20x litter only; WT mouse vs the 4 cKO mice)
    python3 scripts/main_figure.py options s2_5 s2_2 s2_4 s1_5 s3_5
                                        # candidates for K beside J, drawn as in the figure -> figures/main/K_options
Left out of the main figure (still in Q1 / Q4): section size and the four area fractions (Q1 D-H), Q4 F-H.
Legend text: figures/main/main_figure_legend.md.
"""
import os
import sys
from pathlib import Path

os.environ["QUANT_SRC"] = "pipeline"
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import layer_segmentation_figure as LS  # noqa: E402
import ml_nuclei_figures as QN  # noqa: E402
import ml_nuclei_sections_figure as NS  # noqa: E402
import ml_radial as MR  # noqa: E402
import quant_figures as QF  # noqa: E402
import radial_method_figure as R  # noqa: E402

plt = S.plt
S.FIG = CP.ROOT / "figures/main"
LAYERS = ("s3_3", "s3_5")          # WT, cKO (figure board: seg20)
NUCLEI = ("s3_3", "s3_5")          # WT, cKO: s3_3 from the board; cKO s3_5 chosen 2026-12-19 over s2_1 (same slide, same as A-F)
W_IN = 7.1
plt.rcParams.update({"axes.titlesize": 6.5, "axes.labelsize": 6.2, "xtick.labelsize": 5.8, "ytick.labelsize": 5.8,
                     "legend.fontsize": 5.8})
TITLE = dict(loc="left", fontweight="bold", fontsize=6.5, pad=3)


class Page:
    """axes placed in inches from the top-left corner."""

    def __init__(self, h_in):
        self.h = h_in
        self.fig = plt.figure(figsize=(W_IN, h_in))

    def ax(self, x, y_top, w, h):
        return self.fig.add_axes([x / W_IN, 1 - (y_top + h) / self.h, w / W_IN, h / self.h])


def image_axes(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)


# ---------------------------------------------------------------- A-F: layer segmentation
def whole_sections(pg, y, side, gap):
    Ds = {k: LS.load(k) for k in LAYERS}
    px = {k: D["s"]["px"] for k, D in Ds.items()}
    boxes = {k: LS.bbox(D) for k, D in Ds.items()}
    size_um = max(max((b[1] - b[0]) * px[k], (b[3] - b[2]) * px[k]) for k, b in boxes.items())
    letters = iter("ABCD")
    zooms = {}
    for col, id_ in enumerate(LAYERS):
        D = Ds[id_]
        rng = LS.ranges(D)
        b = boxes[id_]
        cy, cx = (b[0] + b[1]) / 2, (b[2] + b[3]) / 2
        half = size_um / px[id_] / 2
        H, W = D["A"].shape[1:]
        r0, r1 = int(max(cy - half, 0)), int(min(cy + half, H))
        c0, c1 = int(max(cx - half, 0)), int(min(cx + half, W))
        sl = (slice(r0, r1), slice(c0, c1))
        f = 6
        zb = LS.choose_zoom(D)
        zooms[id_] = (D, rng, zb)
        for k, kind in enumerate(("merge", "fills")):
            ax = pg.ax(0.03 + (2 * col + k) * (side + gap), y, side, side)
            img = LS.merge(D, rng, sl, f) if kind == "merge" else LS.fills(D, rng, sl, f)
            ax.imshow(img, extent=(c0, c0 + img.shape[1] * f, r0 + img.shape[0] * f, r0), interpolation="lanczos")
            ax.set_xlim(cx - half, cx + half)
            ax.set_ylim(cy + half, cy - half)
            ax.set_facecolor("black")
            image_axes(ax)
            if kind == "fills":
                ax.add_patch(plt.matplotlib.patches.Rectangle((zb[2], zb[0]), zb[3] - zb[2], zb[1] - zb[0], fill=False, ec="white", lw=0.8))
            x0, y0 = cx - half + 0.06 * 2 * half, cy + half - 0.06 * 2 * half
            ax.plot([x0, x0 + 500 / px[id_]], [y0, y0], color="white", lw=1.2, solid_capstyle="butt")
            ax.text(x0 + 250 / px[id_], y0 - 0.015 * 2 * half, "500 µm", color="white", fontsize=5.3, ha="center", va="bottom")
            g_ = D["s"]["genotype"]
            ax.set_title(f"{next(letters)}  {g_} ({id_}): {'stains' if kind == 'merge' else 'layers'}", **TITLE)
    return zooms


def layer_windows(pg, zooms, y, side, gap):
    for k, (id_, L) in enumerate(zip(LAYERS, "EF")):
        D, rng, zb = zooms[id_]
        px = D["s"]["px"]
        zsl = (slice(int(zb[0]), int(zb[1])), slice(int(zb[2]), int(zb[3])))
        ax = pg.ax(0.03 + k * (side + gap), y, side, side)
        img = LS.fills(D, rng, zsl, 2)
        ax.imshow(img, interpolation="lanczos")
        LS.columns(ax, D, (zsl[0].start, zsl[0].stop, zsl[1].start, zsl[1].stop), f=2)
        ax.set_xlim(0, img.shape[1])
        ax.set_ylim(img.shape[0], 0)
        image_axes(ax)
        ax.plot([8, 8 + 100 / px / 2], [img.shape[0] - 10] * 2, color="white", lw=1.2, solid_capstyle="butt")
        ax.set_title(f"{L}  {D['s']['genotype']}: window, columns", **TITLE)


def dot_block(pg, x, y, df, col, ylab, title, axw=0.86, axh=0.98):
    ax = pg.ax(x + 0.44, y, axw, axh)
    r = S.group_dots(ax, df, col, ylabel=ylab, title=None)
    ax.set_title(title, **TITLE)
    return ax, r


def layer_size(pg, x0, y, block):
    df, _ = QF.load()
    out = {}
    for k, (col, yl, t) in enumerate([("EGL_thick_tm_um", "EGL thickness (µm)", "G  EGL"),
                                      ("ML_thick_tm_um", "ML thickness (µm)", "H  Molecular layer"),
                                      ("IGL_area_per_mm", "IGL area / surface (µm)", "I  IGL")]):
        _, r = dot_block(pg, x0 + k * block, y, df, col, yl, t)
        out[col] = r
    return out


# ---------------------------------------------------------------- J, K: nuclei overviews and windows
def first_of_each(views):
    return [next(v for v in views if v[0] == k) for k in ("tip", "base", "straight")]


def shares(T):
    m = NS.measured(T)
    el = m.eccentricity >= MR.ECC
    a = m.angle_lap_deg
    return dict(n=len(m), radial=(el & (a < 30)).mean(), oblique=(el & (a >= 30) & (a <= 60)).mean(),
                tangential=(el & (a > 60)).mean(), round=(~el).mean(), radial_of_elong=(a[el] < 30).mean(),
                tang_of_elong=(a[el] > 60).mean())


def frame_um(id_):
    """the overview's height and width in um, from the grid and the TIFF header only (for a common scale before
    any image is read; drawing uses NS.overview_frame)."""
    import ml_nuclei as MN
    s = CP.meta(id_)
    g = np.load(CP.OUT / f"{id_}.npz")["grid_labels"]
    H, W = CP.image_shape(s)
    kr, kc = MN.grid_per_px(g.shape, (H, W))
    ys, xs = np.nonzero(g > 0)
    r0, r1 = max((ys.min() - 8) / kr, 0), min((ys.max() + 8) / kr, H)
    c0, c1 = max((xs.min() - 8) / kc, 0), min((xs.max() + 8) / kc, W)
    return (r1 - r0) * s["px"], (c1 - c0) * s["px"]


def section_block(pg, id_, L, x_mid, y_ov, um_per_in, x_win0, y_win, win, gap, title=None, tsize=6.5):
    """one section: its overview centred on x_mid (boxes 1-3) and its three windows L1-L3 in a row from x_win0."""
    P = R.prepare(id_)
    _, _, h, w = NS.overview_frame(P)
    wi, hi = w * P["px"] / um_per_in, h * P["px"] / um_per_in
    ax = pg.ax(x_mid - wi / 2, y_ov, wi, hi)
    T = P["T"]
    views = first_of_each(NS.pick_sites(P))
    NS.overview(ax, P, NS.measured(T), views)
    image_axes(ax)
    ax.set_title(title or f"{L}  {P['s']['genotype']} ({id_}): measured ML nuclei", **{**TITLE, "fontsize": tsize})
    for k, (kind, V, radius) in enumerate(views):
        axw = pg.ax(x_win0 + k * (win + gap), y_win, win, win)
        R.show(axw, V, None, "merge")
        R.field_lines(axw, V, spacing_um=10.0, lw=0.35)
        R.borders(axw, V)
        R.core_lines(axw, V)
        NS.outlines_all(axw, V, T)
        axw.set_xlim(0, V.w)
        axw.set_ylim(V.h, 0)
        image_axes(axw)
        axw.plot([V.w - 6 - 25 / P["px"], V.w - 6], [V.h - 7] * 2, color="white", lw=1.2, solid_capstyle="butt")
        name = {"tip": "folium tip", "base": "fissure base", "straight": "straight"}[kind]
        axw.set_title(f"{L}{k + 1}  {P['s']['genotype']}, {name}", **TITLE)
    return shares(T)


def nuclei_bands(pg, y_ov, h_ov, y_win, win, gap, gap_mid):
    """J (WT) and K (cKO): each overview centred over its own three windows; both overviews at one scale."""
    um_per_in = max(frame_um(k)[0] for k in NUCLEI) / h_ov
    half = 3 * win + 2 * gap
    sh = {}
    for n, (id_, L) in enumerate(zip(NUCLEI, "JK")):
        x0 = 0.03 + n * (half + gap_mid)
        sh[id_] = section_block(pg, id_, L, x0 + half / 2, y_ov, um_per_in, x0, y_win, win, gap)
    return sh


# ---------------------------------------------------------------- L-P: nuclei measures
def nuclei_measures(pg, y, block):
    N = QN.nuclei()
    N = N[N.imaging == "20x"]
    P = QN.per_section(N)
    out = {}
    specs = [("ecc", "eccentricity", "L  Eccentricity", None),
             ("elong_frac", f"share with ecc. ≥ {QN.ELONG}", "M  Elongated", None),
             ("angle_elong", "angle to IGL normal (°)", "N  Their orientation", 45),
             ("neun_frac", "NeuN+ share of ML nuclei", "O  NeuN+ nuclei", None)]
    for k, (col, yl, t, ref) in enumerate(specs):
        ax, r = dot_block(pg, 0.0 + k * block, y, P, col, yl, t)
        out[col] = r
        if ref is not None:
            y0, y1 = ax.get_ylim()
            if ref > y1 - 0.06 * (y1 - y0):
                ax.set_ylim(y0, ref + 0.1 * (ref - y0))
            ax.axhline(ref, color=S.MUTED, lw=0.6, ls=(0, (2, 2)), zorder=0)
            ax.text(1.53, ref, "random", fontsize=5.3, color=S.MUTED, ha="right", va="bottom")
        if col in ("ecc", "elong_frac", "neun_frac"):
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.2f}"))
    E = N[N.eccentricity >= QN.ELONG]
    bins = np.arange(0, 91, 10)
    ax = pg.ax(4 * block + 0.44, y, 0.86, 0.98)
    QN._curve_panel(ax, bins[:-1] + 5, {k: QN._mouse_hist(E, *k, bins) for k in S.GROUPS}, "density (1 = no preference)",
                    "P  Angles, elongated", ref=1, xlab="angle to IGL normal (°)")
    ax.set_title("P  Angles, elongated", **TITLE)
    ax.set_xticks([0, 30, 60, 90])
    return out


# ---------------------------------------------------------------- legend, checks, save
def legend(pg):
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    rows = [
        [Patch(fc=LS.CH["p27"], ec="none", label="p27"), Patch(fc=LS.CH["NeuN"], ec="none", label="NeuN"),
         Patch(fc=LS.CH["DAPI"], ec="none", label="DAPI")] +
        [Patch(fc=c, ec="0.3", lw=0.3, label=n) for n, c in LS.LAYER.values()] +
        [Line2D([], [], color="0.35", lw=0.8, marker="o", ms=2, label="measured column (every 20th; dot: IGL top)")],
        [Patch(fc=R.RADIAL_C, ec="0.3", lw=0.3, label="radial, < 30°"), Patch(fc=R.OBLIQUE_C, ec="0.3", lw=0.3, label="oblique, 30–60°"),
         Patch(fc=R.TANG_C, ec="0.3", lw=0.3, label="tangential, > 60°"), Patch(fc=R.ROUND_C, ec="0.3", lw=0.3, label="not elongated"),
         Patch(fc=NS.GREY, ec="0.3", lw=0.3, label="other ML nuclei (outline)"),
         Line2D([], [], color="0.35", lw=0.8, ls=(0, (2.5, 2)), label="core-ML limits"),
         Line2D([], [], color=R.FIELD_C, lw=0.8, label="radial field lines")],
        [Line2D([], [], marker="o", ls="", markerfacecolor=S.WT, markeredgecolor="white", markersize=5, label="WT"),
         Line2D([], [], marker="o", ls="", markerfacecolor=S.CKO, markeredgecolor="white", markersize=5, label="cKO"),
         Line2D([], [], marker="o", ls="", markerfacecolor=S.MUTED, markeredgecolor="white", markersize=4.5, label=S.LITTER["10x"]),
         Line2D([], [], marker="^", ls="", markerfacecolor="white", markeredgecolor=S.MUTED, markersize=4.5, label=S.LITTER["20x"]),
         Line2D([], [], marker="o", ls="", markerfacecolor=S.MUTED, markeredgecolor=S.MUTED, alpha=0.5, markersize=2.8,
                label="section (large: mouse)"),
         Line2D([], [], color=S.INK, lw=1.0, label="mean ± SEM over mice")]]
    for k, h in enumerate(rows):
        pg.fig.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, 1 - (0.02 + 0.15 * k) / pg.h), ncol=len(h),
                      handlelength=1.2, handletextpad=0.4, columnspacing=1.0, frameon=False)


def axes_overlaps(fig):
    r = fig.canvas.get_renderer()
    bbs = [(a, a.get_tightbbox(r)) for a in fig.axes]
    out = []
    for i in range(len(bbs)):
        for j in range(i + 1, len(bbs)):
            a, b = bbs[i][1], bbs[j][1]
            ix, iy = min(a.x1, b.x1) - max(a.x0, b.x0), min(a.y1, b.y1) - max(a.y0, b.y0)
            if ix > 1.5 and iy > 1.5:
                out.append(f"axes overlap: {bbs[i][0].get_title(loc='left')[:20]!r} x {bbs[j][0].get_title(loc='left')[:20]!r} ({ix:.0f}x{iy:.0f} px)")
    W, H = fig.canvas.get_width_height()
    for a, bb in bbs:
        if bb.x0 < -1 or bb.y0 < -1 or bb.x1 > W + 1 or bb.y1 > H + 1:
            out.append(f"axes outside the figure: {a.get_title(loc='left')[:20]!r}")
    return out


def main():
    # vertical plan (inches from the top)
    y_a, side = 0.66, 1.68                       # A-D
    y_e, win_l = y_a + side + 0.30, 1.38         # E-I
    y_j, h_ov = y_e + win_l + 0.36, 2.30         # J, K
    y_w, win = y_j + h_ov + 0.27, 1.11           # J1-K3
    y_m = y_w + win + 0.30                       # L-P
    pg = Page(y_m + 0.98 + 0.42)
    legend(pg)
    zooms = whole_sections(pg, y_a, side, 0.08)
    layer_windows(pg, zooms, y_e, win_l, 0.08)
    q1 = layer_size(pg, 2.95, y_e, 1.37)
    sh = nuclei_bands(pg, y_j, h_ov, y_w, win, 0.05, 0.18)
    q4 = nuclei_measures(pg, y_m, 1.41)
    fig = pg.fig
    S.FIG.mkdir(parents=True, exist_ok=True)
    dpi = min(250, int(S.MAX_PX / max(fig.get_size_inches())))
    fig.set_dpi(dpi)
    probs = S.qa(fig) + axes_overlaps(fig)
    fig.savefig(S.FIG / "main_figure.png", dpi=dpi)
    fig.savefig(S.FIG / "main_figure.pdf", dpi=400)
    fig.savefig(S.FIG / "main_figure_print.png", dpi=300)
    from PIL import Image
    print("main_figure:", fig.get_size_inches().round(2), "in;", Image.open(S.FIG / "main_figure.png").size, "px preview")
    print("layout problems:", len(probs))
    for p in probs:
        print("   ", p)
    r = fig.canvas.get_renderer()
    print("panels (inches from top-left: x0-x1, y0-y1 of everything drawn, titles and labels included):")
    for a in fig.axes:
        bb = a.get_tightbbox(r).transformed(fig.dpi_scale_trans.inverted())
        H = fig.get_size_inches()[1]
        print(f"    {a.get_title(loc='left')[:34]:34s} x {bb.x0:5.2f}-{bb.x1:5.2f}  y {H - bb.y1:5.2f}-{H - bb.y0:5.2f}")
    for k, v in sh.items():
        print(k, {a: round(b, 3) for a, b in v.items()})
    for k, v in {**q1, **q4}.items():
        print(f"{k:18s} diff {v['diff']:+.4f}  p {v['p']:.3f}  n {v['na']}/{v['nb']}")


def closeness():
    """cKO sections ranked by distance from the cKO mouse means (RMS of z over not elongated, radial of elongated,
    tangential of elongated; SD over cKO sections), from the section pages' table."""
    import pandas as pd
    d = pd.read_csv(CP.ROOT / "figures/response/sections/ml_nuclei_sections.csv")
    keys = ["not_elongated", "radial_of_elong", "tangential_of_elong"]
    mm = d.groupby(["genotype", "mouse"])[keys].mean().groupby("genotype").mean()
    k = d[d.genotype == "cKO"].copy()
    z = (k[keys] - mm.loc["cKO", keys]) / k[keys].std()
    k["dist"] = np.sqrt((z ** 2).mean(1))
    k["rank"] = k.dist.rank().astype(int)
    return d.set_index("section"), k.set_index("section"), mm


def options(ids):
    """the WT section of panel J and each candidate for K, drawn as in the figure (overview + three windows), all
    overviews at one scale -> figures/main/K_options.png|pdf."""
    d, k, mm = closeness()
    blocks = [(NUCLEI[0], "J")] + [(i, "abcdefgh"[n]) for n, i in enumerate(ids)]
    win, gap, h_ov = 1.11, 0.05, 2.30
    half = 3 * win + 2 * gap
    block_h = 0.42 + h_ov + 0.27 + win + 0.22
    rows = (len(blocks) + 1) // 2
    pg = Page(0.36 + rows * block_h)
    from matplotlib.patches import Patch
    hs = [Patch(fc=R.RADIAL_C, ec="0.3", lw=0.3, label="radial, < 30°"), Patch(fc=R.OBLIQUE_C, ec="0.3", lw=0.3, label="oblique, 30–60°"),
          Patch(fc=R.TANG_C, ec="0.3", lw=0.3, label="tangential, > 60°"), Patch(fc=R.ROUND_C, ec="0.3", lw=0.3, label="not elongated"),
          Patch(fc=NS.GREY, ec="0.3", lw=0.3, label="other ML nuclei (outline)")]
    pg.fig.legend(handles=hs, loc="upper center", bbox_to_anchor=(0.5, 1 - 0.04 / pg.h), ncol=len(hs), handlelength=1.2, columnspacing=1.0)
    um_per_in = max(frame_um(i)[0] for i, _ in blocks) / h_ov
    for n, (id_, L) in enumerate(blocks):
        r = d.loc[id_]
        x0 = 0.03 + (n % 2) * (half + 0.18)
        y0 = 0.36 + (n // 2) * block_h + 0.42
        head = (f"{L}  {r.genotype} {id_}, mouse {r.mouse}, slide {id_[1]} \u00b7 " +
                ("J in the figure" if L == "J" else f"#{k.loc[id_, 'rank']} closest to cKO mean"))
        line2 = (f"{r.measured:,} measured \u00b7 {r.not_elongated:.0%} not elong. \u00b7 elong.: {r.radial_of_elong:.0%} radial, "
                 f"{r.tangential_of_elong:.1%} tang.")
        section_block(pg, id_, L, x0 + half / 2, y0, um_per_in, x0, y0 + h_ov + 0.27, win, gap, title=head + "\n" + line2, tsize=6.0)
    g = mm.round(3)
    pg.fig.text(0.5, 0.004, f"Mouse means: WT {g.loc['WT', 'not_elongated']:.0%} not elongated, {g.loc['WT', 'radial_of_elong']:.0%} radial, "
                f"{g.loc['WT', 'tangential_of_elong']:.1%} tangential of elongated; cKO {g.loc['cKO', 'not_elongated']:.0%}, "
                f"{g.loc['cKO', 'radial_of_elong']:.0%}, {g.loc['cKO', 'tangential_of_elong']:.1%}. Overviews at one scale; windows 150 µm.",
                ha="center", va="bottom", fontsize=5.8, color=S.INK2)
    fig = pg.fig
    dpi = min(250, int(S.MAX_PX / max(fig.get_size_inches())))
    fig.set_dpi(dpi)
    probs = S.qa(fig) + axes_overlaps(fig)
    S.FIG.mkdir(parents=True, exist_ok=True)
    fig.savefig(S.FIG / "K_options.png", dpi=dpi)
    fig.savefig(S.FIG / "K_options.pdf", dpi=400)
    print("K_options:", fig.get_size_inches().round(2), "in; layout problems:", len(probs))
    for p_ in probs:
        print("   ", p_)


if __name__ == "__main__":
    if sys.argv[1:2] == ["options"]:
        options(sys.argv[2:])
    else:
        main()
