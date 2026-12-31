"""
The NeuN figure (2026-12-19, v2 2026-12-20): NeuN+ molecular-layer nuclei and their shape and orientation, WT vs
Ezh2 cKO, on one 8.5 x 11 in page styled like the paper's Figure 3 (panel letters "A)", 12 pt bold; Arial).

    python3 scripts/neun_figure.py      # -> figures/neun/neun_figure.pdf (images at 400 dpi), .png (preview), _300dpi.png

Panels and where their code comes from (nothing is re-measured):
  A, B  the measured ML nuclei of WT s3_3 and cKO s3_5 (the Figure 3 G pair), ml_nuclei_sections_figure.overview,
        one scale; A1-B3 their windows (first tip, fissure base, straight stretch)
  C-G   Q4 (ml_nuclei_figures.fig_main A-E): 20x litter, 1 WT vs 4 cKO mice (Crawford & Howell)
  H     R5e (metaneuron_figure): single nuclei (the same 24 per genotype as R5e A, B), shown as NeuN | DAPI greyscale
        pairs with the segmented (Cellpose) outline in yellow on both
  I     every metaneuron nucleus's outline (metaneuron_outlines.py), white on black, WT and cKO
  J     the WT and cKO metaneurons overlaid: 50% coverage as see-through fills, 25/75% contours (R5e E, F data)
  K-M   NeuN at the inner EGL / ML border (v4): close-ups, NeuN edge and DAPI edge irregularity in the curated crops
v2 (user, 2026-12-20): R5b NeuN-by-layer panels (old A-D) and the metaneuron aspect per mouse (old N, R5e J) removed;
the gallery is greyscale NeuN | DAPI pairs instead of a green/blue merge. v1 is in
outputs/pipeline/backup_neun_figure_2026-12-20.
v3 (user, 2026-12-20): the metaneuron maps replaced by every nucleus outline (I, black and white) and the two
metaneurons overlaid (J); gallery 3 pairs x 8 rows to make room. v2 is in outputs/pipeline/backup_neun_figure_2026-12-20/v2.
v4 (user, 2026-12-31: "lead with crops and add a panel to supplement 2"): K-M added at the bottom (junction(): NeuN at
the inner EGL / ML border, curated straight crops; K close-ups from junction_closeups.py's windows, L / M from
outputs/pipeline/junction/shape_sections.csv); the panels above made slightly smaller to fit (overviews 2.45 -> 2.15 in,
C-G 1.3 -> 1.2 in, gallery 2.0 -> 1.85 in, I / J 1.3 -> 1.15 in), letters unchanged. v3 is in
outputs/pipeline/backup_neun_figure_2026-12-31.
Left out: R5b (NeuN by layer, layer sizes); R5e C, D (outlines), G (each mouse's contour), H, I (angle roses), J (aspect);
Q4 F-H.
"""
import os
import sys
from pathlib import Path

os.environ["QUANT_SRC"] = "pipeline"
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import main_figure as MF  # noqa: E402
import metaneuron as MT  # noqa: E402
import metaneuron_figure as ME  # noqa: E402
import ml_nuclei_figures as QN  # noqa: E402
import ml_nuclei_sections_figure as NS  # noqa: E402
import ml_radial as MR  # noqa: E402
import radial_method_figure as R  # noqa: E402

plt = S.plt
OUT = CP.ROOT / "figures/neun"
W, H = 8.5, 11.0
PAIR = ("s3_3", "s3_5")
GENO = {"WT": "WT", "cKO": "Ezh2 cKO"}
plt.rcParams.update({"font.size": 7, "axes.titlesize": 8, "axes.labelsize": 7, "xtick.labelsize": 6.5, "ytick.labelsize": 6.5,
                     "legend.fontsize": 6.5})
TITLE = dict(loc="left", fontsize=8, fontweight="bold", pad=4)
LETTERS = []                                   # (axes, letter): drawn at the axes' tight box once the layout is final


def ax_at(fig, x, y, w, h, **kw):
    return fig.add_axes([x / W, 1 - (y + h) / H, w / W, h / H], **kw)


def lettered(ax, L):
    LETTERS.append((ax, L))
    return ax


# ------------------------------------------------------------------------------------------------- A, B + windows
def nuclei_sections(fig, y_ov, h_ov, y_win, win, gap, gap_mid):
    um_per_in = max(MF.frame_um(k)[0] for k in PAIR) / h_ov
    x = 0.35
    shares = {}
    for id_, L in zip(PAIR, "AB"):
        P = R.prepare(id_)
        _, _, h, w = NS.overview_frame(P)
        wi, hi = w * P["px"] / um_per_in, h * P["px"] / um_per_in
        ax = lettered(ax_at(fig, x, y_ov, wi, hi), L)
        x += wi + 0.12
        T = P["T"]
        views = MF.first_of_each(NS.pick_sites(P))
        NS.overview(ax, P, NS.measured(T), views)
        MF.image_axes(ax)
        ax.set_title(f"{GENO[P['s']['genotype']]} ({id_}): measured ML nuclei", **TITLE)
        shares[id_] = MF.shares(T)
        col0 = 0 if L == "A" else 3
        for k, (kind, V, radius) in enumerate(views):
            c = col0 + k
            xw = 0.35 + c * (win + gap) + (gap_mid - gap if c >= 3 else 0)
            axw = ax_at(fig, xw, y_win, win, win)
            R.show(axw, V, None, "merge")
            R.field_lines(axw, V, spacing_um=10.0, lw=0.35)
            R.borders(axw, V)
            R.core_lines(axw, V)
            NS.outlines_all(axw, V, T)
            axw.set_xlim(0, V.w)
            axw.set_ylim(V.h, 0)
            MF.image_axes(axw)
            axw.plot([V.w - 6 - 25 / P["px"], V.w - 6], [V.h - 7] * 2, color="white", lw=1.2, solid_capstyle="butt")
            name = {"tip": "folium tip", "base": "fissure base", "straight": "straight"}[kind]
            axw.set_title(f"{L}{k + 1}  {GENO[P['s']['genotype']]}, {name}", loc="left", fontsize=7, fontweight="bold", pad=3)
        del P
    return x, shares


def class_key(fig, x, y):
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    hs = [Patch(fc=R.RADIAL_C, ec="0.3", lw=0.3, label="radial, < 30°"), Patch(fc=R.OBLIQUE_C, ec="0.3", lw=0.3, label="oblique, 30–60°"),
          Patch(fc=R.TANG_C, ec="0.3", lw=0.3, label="tangential, > 60°"), Patch(fc=R.ROUND_C, ec="0.3", lw=0.3, label="not elongated"),
          Patch(fc=NS.GREY, ec="0.3", lw=0.3, label="other ML nuclei\n(outline, windows)"),
          Line2D([], [], color="0.35", lw=0.9, label="ML borders"), Line2D([], [], color="0.35", lw=0.8, ls=(0, (2.5, 2)), label="core-ML limits"),
          Line2D([], [], color=R.FIELD_C, lw=0.9, label="radial field lines")]
    fig.legend(handles=hs, loc="upper left", bbox_to_anchor=(x / W, 1 - y / H), frameon=False, title="Nuclei (angle of the\nlong axis to radial)",
               title_fontsize=7, alignment="left", handlelength=1.3, labelspacing=0.55)


# ------------------------------------------------------------------------------------------------- C-G, Q4
def nuclei_measures(fig, y, h=1.3):
    N = QN.nuclei()
    N = N[N.imaging == "20x"]
    P = QN.per_section(N)
    out = {}
    specs = [("ecc", "eccentricity", "Eccentricity", None, "C"),
             ("elong_frac", f"share, eccentricity ≥ {QN.ELONG}", "Elongated", None, "D"),
             ("angle_elong", "angle to IGL normal (°)", "Orientation", 45, "E"),
             ("neun_frac", "share of ML nuclei", "NeuN+ nuclei", None, "F")]
    for k, (col, yl, t, ref, L) in enumerate(specs):
        ax = lettered(ax_at(fig, 0.78 + k * 1.55, y, 0.86, h), L)
        r = S.group_dots(ax, P, col, ylabel=yl, title=None, pooled=True, sizes=(9, 30), p_size=6.5)
        ax.set_xticks([0, 1], ["WT", "cKO"])
        ax.set_title(t, **TITLE)
        out[col] = r
        if ref is not None:
            y0, y1 = ax.get_ylim()
            if ref > y1 - 0.06 * (y1 - y0):
                ax.set_ylim(y0, ref + 0.1 * (ref - y0))
            ax.axhline(ref, color=S.MUTED, lw=0.6, ls=(0, (2, 2)), zorder=0)
            ax.text(1.53, ref, "random", fontsize=6, color=S.MUTED, ha="right", va="bottom")
        if col in ("ecc", "elong_frac", "neun_frac"):
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.2f}"))
    E = N[N.eccentricity >= QN.ELONG]
    bins = np.arange(0, 91, 10)
    xs = bins[:-1] + 5
    ax = lettered(ax_at(fig, 0.78 + 4 * 1.55, y, 1.05, h), "G")
    for g in ("WT", "cKO"):
        A = QN._mouse_hist(E, g, "20x", bins)
        mu = np.nanmean(A, 0)
        if len(A) > 1:
            se = np.nanstd(A, 0, ddof=1) / np.sqrt(len(A))
            ax.fill_between(xs, mu - se, mu + se, color=S.COL[g], alpha=0.18, lw=0)
        ax.plot(xs, mu, color=S.COL[g], lw=1.2, marker="o", ms=2.6, label=f"{g} ({len(A)} {'mouse' if len(A) == 1 else 'mice'})")
    ax.axhline(1, color=S.MUTED, lw=0.6, ls=(0, (2, 2)), zorder=0)
    ax.set_xticks([0, 30, 60, 90])
    ax.set_xlabel("angle to IGL normal (°)")
    ax.set_ylabel("density (1 = no preference)")
    ax.set_title("Angles, elongated", **TITLE)
    ax.legend(loc="upper right", frameon=False, handlelength=1.4)
    return out


# ------------------------------------------------------------------------------------------------- K-M, iEGL / ML junction
JDZ = np.arange(-22.0, 18.01, 0.5)              # depth window of the close-ups, um from the DAPI line


def junction(fig, y, h=0.85):
    """K: WT s3_3 and cKO s3_5 at the inner EGL / ML junction, straight folium walls (the first window of each on the
    close-up sheet, junction_closeups.py, chosen by rule: NeuN edge SD closest to the section's own over its curated
    crops), NeuN / local ML background, with the NeuN edge of each 12 um block, its 100 um running line and the DAPI
    line. L, M: NeuN edge and DAPI edge unevenness in the curated straight crops (junction_shape.py), per mouse."""
    from scipy import ndimage as ndi
    import junction_closeups as JCl
    import junction_row as JR
    import pandas as pd
    W_ = pd.read_csv(JCl.OUT / "closeup_windows.csv", index_col=0).windows_cols.apply(eval).to_dict()
    sw = h * 98.5 / (JDZ[-1] - JDZ[0])            # same um per inch across and down (the window is 98.5 um wide)
    out = {}
    for i, (id_, g) in enumerate(zip(PAIR, ("WT", "cKO"))):
        D = JCl.section_data(id_)
        j0, j1 = W_[id_][0]
        (nr,), _ = JR.straighten(D["T"], D["ref"], j0, j1, (D["rel"],), D["rel"].shape, JDZ)
        nr = ndi.zoom(nr, 2, order=1)
        wum = nr.shape[1] * 0.25
        ax = ax_at(fig, 0.6 + i * (sw + 0.15), y, sw, h)
        if i == 0:
            lettered(ax, "K")
        ax.imshow(nr, cmap="gray", vmin=JCl.NEUN_RANGE[0], vmax=JCl.NEUN_RANGE[1], extent=(0, wum, JDZ[-1], JDZ[0]),
                  interpolation="bilinear", aspect="auto")
        q = D["d"][(D["d"].col >= j0) & (D["d"].col < j1)].sort_values("col")
        x = (q.col - j0) * 2.0
        r = D["ref"][q.col.to_numpy()]
        ax.axhline(0, color=JCl.CYAN, lw=0.7, ls=(0, (1, 1.2)))
        ax.plot(x, q.NeuN_edge - q.NeuN_res - r, color="white", lw=0.8, ls=(0, (3, 2)))
        ax.plot(x, q.NeuN_edge - r, color=JCl.YEL, lw=1.0, marker="o", ms=2.2)
        ax.set_xlim(0, wum)
        ax.set_ylim(JDZ[-1], JDZ[0])
        MF.image_axes(ax)
        ax.plot([wum - 13, wum - 3], [JDZ[-1] - 2.5] * 2, color="white", lw=1.2, solid_capstyle="butt")
        ax.set_title(f"{GENO[g]} ({id_}), EGL above, ML below", **{**TITLE, "fontsize": 7.5})
        out[id_] = dict(window_cols=(j0, j1), edge_sd_here=round(float(q.NeuN_res.std()), 2))
        del D
    sh = pd.read_csv(CP.OUT / "junction" / "shape_sections.csv")
    cu = sh[(sh.set == "curated") & (sh.imaging == "20x")]
    for k, (col, t, L) in enumerate((("NeuN_edge_sdc", "NeuN edge", "L"), ("DAPI_edge_sdc", "DAPI edge (control)", "M"))):
        ax = lettered(ax_at(fig, 6.1 + k * 1.3, y, 0.86, h), L)
        r_ = S.group_dots(ax, cu, col, ylabel="unevenness (µm)", title=None, pooled=True, sizes=(9, 30), p_size=6.5)
        ax.set_xticks([0, 1], ["WT", "cKO"])
        ax.set_title(t, **{**TITLE, "fontsize": 7.5})
        ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.1f}"))
        out[col] = r_
    return out


# ------------------------------------------------------------------------------------------------- H, I, R5e
PAIR_GAP, COL_GAP, ROW_GAP = 2, 9, 5           # px between NeuN and DAPI, between pairs, between rows
OUTLINE_C = "#ffd000"                          # the Cellpose outline on the greyscale tiles (no other yellow on the page)


def pair_canvas_shape(n, ncol):
    h = 2 * int(round(ME.SHOW_UM / MT.STEP_UM)) + 1
    nrow = int(np.ceil(n / ncol))
    return h, nrow * h + (nrow - 1) * ROW_GAP, ncol * (2 * h + PAIR_GAP) + (ncol - 1) * COL_GAP


def pair_gallery(ax, Z, items, ncol, lev):
    """Each nucleus as a NeuN | DAPI pair, greyscale; each channel scaled to its 99.5th percentile over all crops
    (the levels R5e uses). Same crops and picks as R5e A, B. The nucleus's Cellpose mask outline (inner boundary,
    1 px = 0.25 um) is drawn on both tiles in OUTLINE_C."""
    from skimage.segmentation import find_boundaries
    h, Hc, Wc = pair_canvas_shape(len(items), ncol)
    pw = 2 * h + PAIR_GAP
    canvas = np.ones((Hc, Wc, 3))
    oc = np.array(plt.matplotlib.colors.to_rgb(OUTLINE_C))
    for t, (s_, k) in enumerate(items):
        r, c = divmod(t, ncol)
        y0, x0 = r * (h + ROW_GAP), c * (pw + COL_GAP)
        edge = find_boundaries(ME.crop_view(Z[s_]["crop_mask"][k].astype(float)) > 0.5, mode="inner")
        for j, (key, L) in enumerate((("crop_neun", lev[1]), ("crop_dapi", lev[0]))):
            xj = x0 + j * (h + PAIR_GAP)
            tile = np.repeat(np.clip(ME.crop_view(Z[s_][key][k].astype(float)) / L, 0, 1)[..., None], 3, axis=2)
            tile[edge] = oc
            canvas[y0:y0 + h, xj:xj + h] = tile
    ax.imshow(canvas, interpolation="nearest")
    ax.autoscale(False)
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    for c in range(ncol):
        for j, nm in enumerate(("NeuN", "DAPI")):
            ax.text(c * (pw + COL_GAP) + j * (h + PAIR_GAP) + h / 2, -4, nm, ha="center", va="bottom", fontsize=6, color=S.INK2)
    return h, Hc, Wc


def metaneuron(fig, y, gw=2.0, mw=1.3):
    Z, T, meta = ME.load()
    rng = np.random.default_rng(7)                    # as R5e: the gallery picks come first, WT then cKO
    Yo, Xo = MT.frame(MT.NC)
    ext = (Xo.min() - MT.STEP_UM / 2, Xo.max() + MT.STEP_UM / 2, Yo.max() + MT.STEP_UM / 2, Yo.min() - MT.STEP_UM / 2)
    maps = ME.mouse_maps(Z, meta)
    gmap = {g: np.mean([m for m, gg, _ in maps.values() if gg == g], 0) for g in ("WT", "cKO")}
    nmice = {g: sum(gg == g for _, gg, _ in maps.values()) for g in ("WT", "cKO")}
    nnuc = {g: sum(n for _, gg, n in maps.values() if gg == g) for g in ("WT", "cKO")}
    lev = [np.percentile(np.concatenate([Z[s_]["crop_dapi"].astype(float).ravel() for s_ in Z]), 99.5),
           np.percentile(np.concatenate([Z[s_]["crop_neun"].astype(float).ravel() for s_ in Z]), 99.5)]
    ncol, n = 3, 24
    h, Hc, Wc = pair_canvas_shape(n, ncol)
    gap = 0.15
    gh = gw * Hc / Wc
    for i, g in enumerate(("WT", "cKO")):
        ax = ax_at(fig, 0.35 + i * (gw + gap), y, gw, gh)
        if i == 0:
            lettered(ax, "H")
        pair_gallery(ax, Z, ME.pick(Z, meta, g, n, rng), ncol, lev)
        if i == 0:                                    # 5 um bar under the bottom-left tile
            ax.plot([0, 5 / MT.STEP_UM], [Hc + 7] * 2, color=S.INK, lw=1.2, solid_capstyle="butt", clip_on=False)
        who = "1 mouse" if g == "WT" else "4 mice"
        ax.set_title(f"{GENO[g]} ({who})", **{**TITLE, "fontsize": 7.5, "pad": 12})
    fig.text((0.35 + 2 * gw + gap) / W, 1 - (y + gh + 0.05) / H, "NeuN+ nuclei, EGL up; NeuN | DAPI;\nyellow: segmented outline; bar 5 µm",
             ha="right", va="top", fontsize=6, color=S.INK2)
    outl = load_outlines()
    x0 = 0.35 + 2 * gw + gap + 0.42
    for i, g in enumerate(("WT", "cKO")):
        ax = ax_at(fig, x0 + i * (mw + 0.15), y, mw, mw)
        if i == 0:
            lettered(ax, "I")
        all_nuclei(ax, outl[g], color="white", bg="black", ink=60.0)      # white on black (user, 2026-12-20)
        ax.set_title(f"{GENO[g]}, all nuclei", **{**TITLE, "fontsize": 7.5})
        ax.text(0.97, 0.03, f"{len(outl[g]):,}", transform=ax.transAxes, ha="right", va="bottom", fontsize=6, color="0.75")
        if i == 0:
            ax.plot([-ME.SHOW_UM + 0.6, -ME.SHOW_UM + 5.6], [ME.SHOW_UM - 0.7] * 2, color="white", lw=1.2, solid_capstyle="butt")
    ax = lettered(ax_at(fig, x0, y + mw + 0.42, mw, mw), "J")
    overlay(ax, Xo, Yo, gmap)
    ax.set_title("Metaneurons overlaid", **{**TITLE, "fontsize": 7.5})
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    hs = [Patch(fc=S.COL[g], alpha=0.5, ec=S.COL[g], label=f"{GENO[g]}") for g in ("WT", "cKO")]
    hs += [Line2D([], [], color="0.3", lw=1.2, label="50% coverage"), Line2D([], [], color="0.3", lw=0.5, label="25%, 75%")]
    fig.legend(handles=hs, loc="center left", bbox_to_anchor=((x0 + mw + 0.15) / W, 1 - (y + mw + 0.42 + mw / 2) / H), frameon=False,
               handlelength=1.3, title="share of nuclei\ncovering each point", title_fontsize=6.5, alignment="left")
    fig.text((x0 + mw + 0.15) / W, 1 - (y + 2 * mw + 0.42) / H, "I: every nucleus outline,\nturned, EGL up; bar 5 µm",
             ha="left", va="bottom", fontsize=6, color=S.INK2)
    return dict(nuclei=nnuc, mice=nmice, outlines={g: len(v) for g, v in outl.items()}, gallery_in=(gw, round(gh, 2)),
                tile_in=round(gw * h / Wc, 3), levels=[round(v, 1) for v in lev])


def load_outlines():
    """every metaneuron nucleus's outline in the turned frame (metaneuron_outlines.py), per genotype."""
    out = {"WT": [], "cKO": []}
    for f in sorted(MT.OUT.glob("outlines_s*.npz")):
        o = np.load(f)
        xy, st = o["xy"], o["start"]
        out[str(o["genotype"])] += [xy[st[i]:st[i + 1]] for i in range(len(st) - 1)]
    return out


def all_nuclei(ax, P, color="black", bg="white", lw=0.25, ink=45.0):
    """every outline as a thin line; opacity ink / n, so a panel's total ink does not depend on how many nuclei it has."""
    from matplotlib.collections import LineCollection
    ax.set_facecolor(bg)
    ax.add_collection(LineCollection([np.vstack([q, q[:1]]) for q in P], colors=[color], linewidths=lw,
                                     alpha=min(0.5, ink / len(P)), rasterized=True))
    ME.frame_axes(ax)
    if bg != "white":
        for t in ax.texts:
            t.set_color("0.75")


def overlay(ax, Xo, Yo, gmap):
    for g in ("WT", "cKO"):
        ax.contourf(Xo[0], Yo[:, 0], gmap[g], levels=[0.5, 1.01], colors=[S.COL[g]], alpha=0.35)
        ax.contour(Xo[0], Yo[:, 0], gmap[g], levels=[0.25, 0.5, 0.75], colors=[S.COL[g]], linewidths=[0.5, 1.2, 0.5])
    ME.frame_axes(ax)


# ------------------------------------------------------------------------------------------------- letters, checks, save
def place_letters(fig):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    inv = fig.transFigure.inverted()
    for ax, L in LETTERS:
        bb = ax.get_tightbbox(r)
        x0, y1 = inv.transform((bb.x0, bb.y1))
        fig.text(x0 - 0.02 / W, y1 + 0.02 / H, f"{L})", fontsize=12, fontweight="bold", ha="right", va="bottom")


def axes_overlaps(fig):
    r = fig.canvas.get_renderer()
    bbs = [(a, a.get_tightbbox(r)) for a in fig.axes]
    out = []
    for i in range(len(bbs)):
        for j in range(i + 1, len(bbs)):
            a, b = bbs[i][1], bbs[j][1]
            if min(a.x1, b.x1) - max(a.x0, b.x0) > 1.5 and min(a.y1, b.y1) - max(a.y0, b.y0) > 1.5:
                out.append(f"axes overlap: {bbs[i][0].get_title(loc='left')[:25]!r} x {bbs[j][0].get_title(loc='left')[:25]!r}")
    return out


def elife_export(fig, name="Figure3_figure_supplement2", pad=0.05):
    """the upload files for eLife (Figure 3—figure supplement 2): cropped to the ink (+ pad in), white background.
    PDF: vector text and lines, images embedded at 400 dpi. TIFF: 8-bit RGB, 300 dpi, LZW (eLife: >= 300 dpi, RGB,
    >= 20 cm wide at full page width)."""
    import io
    from PIL import Image
    d = OUT / "elife"
    d.mkdir(exist_ok=True)
    fig.savefig(d / f"{name}.pdf", dpi=400, bbox_inches="tight", pad_inches=pad, facecolor="white")
    buf = io.BytesIO()
    fig.savefig(buf, format="png", dpi=300, bbox_inches="tight", pad_inches=pad, facecolor="white")
    im = Image.open(buf).convert("RGB")
    im.save(d / f"{name}.tif", dpi=(300, 300), compression="tiff_lzw")
    w_in, h_in = im.size[0] / 300, im.size[1] / 300
    print(f"eLife export: {name}.pdf/.tif  {w_in:.2f} x {h_in:.2f} in = {w_in * 2.54:.1f} x {h_in * 2.54:.1f} cm; "
          f"TIFF {im.size[0]} x {im.size[1]} px, {im.mode}, 300 dpi")


def main():
    fig = plt.figure(figsize=(W, H))
    y_e, h_ov = 0.45, 2.15                                   # v4: tighter, to fit the junction row K-M
    y_w, win = y_e + h_ov + 0.32, 1.25
    x_key, shares = nuclei_sections(fig, y_e, h_ov, y_w, win, 0.05, 0.17)
    class_key(fig, x_key + 0.05, y_e + 0.05)
    y_g = y_w + win + 0.47
    sG = nuclei_measures(fig, y_g, h=1.2)
    y_l = y_g + 1.2 + 0.67
    sL = metaneuron(fig, y_l, gw=1.85, mw=1.15)
    y_k = y_l + 2 * 1.15 + 0.42 + 0.47
    sK = junction(fig, y_k)
    place_letters(fig)
    OUT.mkdir(parents=True, exist_ok=True)
    dpi = int(S.MAX_PX / H)
    fig.set_dpi(dpi)
    probs = S.qa(fig) + axes_overlaps(fig)
    r = fig.canvas.get_renderer()
    ext = [a.get_tightbbox(r).transformed(fig.dpi_scale_trans.inverted()) for a in fig.axes]
    print("ink spans x %.2f-%.2f in, y %.2f-%.2f in (page 8.5 x 11)" % (min(e.x0 for e in ext), max(e.x1 for e in ext),
                                                                      H - max(e.y1 for e in ext), H - min(e.y0 for e in ext)))
    fig.savefig(OUT / "neun_figure.pdf", dpi=400)
    fig.savefig(OUT / "neun_figure.png", dpi=dpi)
    fig.savefig(OUT / "neun_figure_300dpi.png", dpi=300)
    elife_export(fig)
    plt.close(fig)
    print("neun_figure: layout problems:", len(probs))
    for p_ in probs:
        print("   ", p_)
    for k, v in sG.items():
        print(f"{k:18s} diff {v['diff']:+.4f}  p {v['p']:.3f}  mice {v['na']}/{v['nb']}")
    for k, v in shares.items():
        print(k, {a: round(b, 3) for a, b in v.items()})
    print("metaneuron:", sL)
    print("junction:", {k: (v if not isinstance(v, dict) or "diff" not in v else f"diff {v['diff']:+.3f} p {v['p']:.3f}") for k, v in sK.items()})


if __name__ == "__main__":
    main()
