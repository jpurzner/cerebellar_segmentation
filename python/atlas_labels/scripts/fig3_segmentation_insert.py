"""
Figure 3, panels G-I: the automated layer segmentation and layer sizes, drawn to the slots of the paper's Figure 3
(EZH2 final/figures/current_figures/fig_3_2024_08_01.ai, 8.5 x 11 in page) - 2026-12-19.

    python3 scripts/fig3_segmentation_insert.py
        -> figures/fig3/fig3_GHI_insert.pdf|png      the insert alone, 5.05 x 6.45 in: place its top-left corner at
                                                     x 3.45 in, y 3.35 in on the Fig 3 page (panel letters included, at
                                                     the page's positions; Arial instead of Myriad Pro, text editable)
        -> figures/fig3/fig3_mock.pdf|png            the Fig 3 page with the old G-I whited out and the insert on top
                                                     (preview only: the page is a 150 dpi raster there)

Slots (read from the .ai file's text and image positions):
  G   2 x 2 tiles about 2.0 x 1.6 in (WT top, Ezh2 cKO bottom), at x 4.0-8.2, y 3.7-7.2 in
      -> i) WT immunofluorescence, ii) WT layers, iii) cKO immunofluorescence, iv) cKO layers; whole sections s3_3 and
         s3_5 (one slide) at one scale; white box in ii/iv = the window in I
  H   x 3.5-6.5, y 7.3-9.8 in -> layer size: outer EGL, inner EGL (p27+) and ML thickness, IGL area per surface (all 25
      sections; both litters drawn alike; test cKO - WT on mouse means with litter as a factor)
  I   x 6.5-8.5, y 7.3-9.8 in -> the two 500 um windows with every 20th measured column
2026-12-21: the EGL is drawn and measured as outer and inner (p27+) EGL (scripts/egl_split.py); the one-EGL version is in
outputs/pipeline/backup_fig3_one_EGL_2026-12-21, and the whole EGL is in Figure 3—figure supplement 1.
Drawing code: layer_segmentation_figure (merge, fills, choose_zoom, columns), figstyle.group_dots(pooled=True).
"""
import os
import sys
from pathlib import Path

os.environ["QUANT_SRC"] = "pipeline"
import numpy as np  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import layer_segmentation_figure as LS  # noqa: E402
import quant_figures as QF  # noqa: E402

plt = S.plt
OUT = CP.ROOT / "figures/fig3"
FIG3 = Path("/Users/jpurzner/Dropbox/Q_research/EZH2 final/figures/current_figures/fig_3_2024_08_01.ai")
PAIR = ("s3_3", "s3_5")
X0, Y0, W, H = 3.45, 3.35, 5.05, 6.45          # the insert's place on the 8.5 x 11 in page (inches, from top-left)
GENO = {"WT": "WT", "cKO": "Ezh2 cKO"}
plt.rcParams.update({"font.size": 7, "axes.titlesize": 8, "axes.labelsize": 7.5, "xtick.labelsize": 7, "ytick.labelsize": 7})


def ax_at(fig, x, y, w, h, fw=W, fh=H):
    """axes at x, y (top-left, inches inside the insert), w x h inches."""
    return fig.add_axes([x / fw, 1 - (y + h) / fh, w / fw, h / fh])


def label(fig, x, y, t, size=12, bold=True):
    fig.text(x / W, 1 - y / H, t, fontsize=size, fontweight="bold" if bold else "normal", ha="left", va="top")


def image_axes(ax):
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    for sp in ax.spines.values():
        sp.set_visible(False)


BLOCK = (0.47, 0.12, 4.53, 3.76)   # in, inside the insert: G's black panel (page x 3.92-8.45, y 3.47-7.23; panel D ends at x 3.84)
GAP, LEFT, TOP = 0.04, 0.20, 0.22  # in: between tiles; strip for the row labels; strip for the column keys


def tissue_under(ax, D, artist, rend, box=None):
    """grid cells of tissue (label > 0, grown by one cell) under an artist's box, in an image tile; +1000 if it touches
    the white window box (box = r0, r1, c0, c1 in image pixels, grown by 20 px)."""
    bb = artist.get_window_extent(rend).transformed(ax.transData.inverted())
    if box is not None:
        rr0, rr1 = sorted((bb.y0, bb.y1))
        cc0, cc1 = sorted((bb.x0, bb.x1))
        if rr1 > box[0] - 20 and rr0 < box[1] + 20 and cc1 > box[2] - 20 and cc0 < box[3] + 20:
            return 1000
    g = ndi.binary_dilation(D["g"] > 0)
    r0, r1 = sorted((bb.y0, bb.y1))
    c0, c1 = sorted((bb.x0, bb.x1))
    i0, i1 = int(max(r0 / D["sy"], 0)), int(min(r1 / D["sy"] + 1, g.shape[0]))
    j0, j1 = int(max(c0 / D["sx"], 0)), int(min(c1 / D["sx"] + 1, g.shape[1]))
    return int(g[i0:i1, j0:j1].sum()) if i1 > i0 and j1 > j0 else 0


def panel_g(fig, Ds):
    """one black panel; 2 x 2 tiles packed with small gaps, both sections at one scale and as large as the tiles allow.
    Keys are column headers above the tiles, genotypes row labels on the left; i)-iv) and one scale bar go in tile
    corners, each checked to cover no tissue (the next corner is tried if it does)."""
    bx, by, bw, bh = BLOCK
    fig.add_artist(plt.matplotlib.patches.Rectangle((bx / W, 1 - (by + bh) / H), bw / W, bh / H, transform=fig.transFigure,
                                                    fc="black", ec="none", zorder=-10))
    tw = (bw - LEFT - 3 * GAP) / 2
    th = (bh - TOP - 3 * GAP) / 2
    px = {k: D["s"]["px"] for k, D in Ds.items()}
    boxes = {k: LS.bbox(D, pad_um=20) for k, D in Ds.items()}
    um_per_in = max(max((b[3] - b[2]) * px[k] / tw, (b[1] - b[0]) * px[k] / th) for k, b in boxes.items())
    xs = [bx + LEFT + GAP, bx + LEFT + 2 * GAP + tw]
    ys = [by + TOP + GAP, by + TOP + 2 * GAP + th]
    zooms, axes = {}, {}
    for row, id_ in enumerate(PAIR):
        D = Ds[id_]
        rng = LS.ranges(D)
        b = boxes[id_]
        Hh, Ww = D["A"].shape[1:]
        r0, r1 = int(max(b[0], 0)), int(min(b[1], Hh))
        c0, c1 = int(max(b[2], 0)), int(min(b[3], Ww))
        sl = (slice(r0, r1), slice(c0, c1))
        cy, cx = (r0 + r1) / 2, (c0 + c1) / 2
        s_ = um_per_in / px[id_]                       # image pixels per inch
        zb = LS.choose_zoom(D)
        zooms[id_] = (D, rng, zb)
        for col, kind in enumerate(("merge", "fills")):
            ax = ax_at(fig, xs[col], ys[row], tw, th)
            f = 5
            img = LS.merge(D, rng, sl, f) if kind == "merge" else LS.fills(D, rng, sl, f)
            ax.imshow(img, extent=(c0, c0 + img.shape[1] * f, r0 + img.shape[0] * f, r0), interpolation="lanczos")
            ax.set_xlim(cx - tw / 2 * s_, cx + tw / 2 * s_)
            ax.set_ylim(cy + th / 2 * s_, cy - th / 2 * s_)
            ax.set_facecolor("black")
            image_axes(ax)
            if kind == "fills":
                ax.add_patch(plt.matplotlib.patches.Rectangle((zb[2], zb[0]), zb[3] - zb[2], zb[1] - zb[0], fill=False, ec="white", lw=0.9))
            axes[(row, col)] = (ax, D, s_, px[id_], zb if kind == "fills" else None)
        # row label, rotated, in the left strip
        fig.text((bx + LEFT / 2 + 0.01) / W, 1 - (ys[row] + th / 2) / H, GENO[D["s"]["genotype"]], rotation=90, color="white",
                 fontsize=8.9, ha="center", va="center")
    # column keys in the top strip
    yk = 1 - (by + GAP + TOP / 2) / H
    names = ("p27", "NeuN", "DAPI")
    step = 0.42
    x_c = xs[0] + tw / 2 - step * (len(names) - 1) / 2
    for k, ch in enumerate(names):
        fig.text((x_c + k * step) / W, yk, ch, color=LS.CH[ch], fontsize=7.5, fontweight="bold", ha="center", va="center")
    lay = list(LS.LAYER.values())
    steps = [0.46 if n in ("oEGL", "iEGL") else 0.38 for n, _ in lay]      # the EGL names are wider
    x_c = xs[1] + tw / 2 - sum(steps) / 2 + 0.17
    for k, (name, c) in enumerate(lay):
        x_ = x_c + sum(steps[:k])
        fig.add_artist(plt.matplotlib.patches.Rectangle(((x_ - 0.17) / W, yk - 0.035 / H), 0.09 / W, 0.07 / H, transform=fig.transFigure,
                                                        fc=c, ec="none", alpha=0.85))
        fig.text((x_ - 0.05) / W, yk, name, color="white", fontsize=7.5, ha="left", va="center")
    # i)-iv) and the scale bar in tile corners free of tissue
    fig.canvas.draw()
    rend = fig.canvas.get_renderer()
    report = []
    corners = (("left", "top"), ("right", "top"), ("left", "bottom"), ("right", "bottom"))
    for (row, col), t in zip(sorted(axes), ("i)", "ii)", "iii)", "iv)")):
        ax, D, s_, p_, zb_ = axes[(row, col)]
        for hx, vy in corners:
            tx = ax.text(0.025 if hx == "left" else 0.975, 0.975 if vy == "top" else 0.025, t, transform=ax.transAxes, color="white",
                         fontsize=12, ha=hx, va=vy)
            n = tissue_under(ax, D, tx, rend, zb_)
            if n == 0:
                break
            tx.remove()
        report.append(f"{t} {hx}-{vy} (tissue cells under it: {n})")
    placed = False
    for key in ((1, 1), (1, 0), (0, 1), (0, 0)):
        ax, D, s_, p_, zb_ = axes[key]
        x0_, x1_ = ax.get_xlim()
        y1_, y0_ = ax.get_ylim()
        for hx in ("right", "left"):
            xa = x1_ - 0.06 * s_ - 500 / p_ if hx == "right" else x0_ + 0.06 * s_
            yb = y1_ - 0.07 * s_
            ln, = ax.plot([xa, xa + 500 / p_], [yb, yb], color="white", lw=1.4, solid_capstyle="butt")
            tx = ax.text(xa + 250 / p_, yb - 0.035 * s_, "500 µm", color="white", fontsize=6.5, ha="center", va="bottom")
            n = tissue_under(ax, D, tx, rend, zb_) + tissue_under(ax, D, ln, rend, zb_)
            if n == 0:
                placed = True
                report.append(f"500 um bar in tile {['i)', 'ii)', 'iii)', 'iv)'][key[0] * 2 + key[1]]} bottom-{hx}")
                break
            ln.remove()
            tx.remove()
        if placed:
            break
    if not placed:
        report.append("500 um bar: no tissue-free corner found")
    sz = [(k, round((boxes[k][3] - boxes[k][2]) * px[k] / um_per_in, 2), round((boxes[k][1] - boxes[k][0]) * px[k] / um_per_in, 2)) for k in PAIR]
    print("G: tiles", round(tw, 2), "x", round(th, 2), "in; sections (w, h in):", sz)
    print("G labels:", "; ".join(report))
    return zooms


def panel_h(fig, x0, y0, block, axw, axh):
    df, _ = QF.load()
    out = {}
    for k, (col, t) in enumerate([("oEGL_thick_tm_um", "Outer EGL\nthickness"), ("iEGL_thick_tm_um", "Inner EGL\nthickness"),
                                   ("ML_thick_tm_um", "ML\nthickness"), ("IGL_area_per_mm", "IGL area\nper surface")]):
        ax = ax_at(fig, x0 + k * block + (block - axw) - 0.04, y0, axw, axh)
        r = S.group_dots(ax, df, col, ylabel="µm" if k == 0 else None, title=None, pooled=True, sizes=(10, 34), p_size=7)
        ax.set_xticks([0, 1], ["WT", "cKO"])         # mice per group (4 WT, 7 cKO) go in the legend
        ax.set_title(t, fontsize=7, fontweight="bold", loc="center", pad=3)
        out[col] = r
    return out


def panel_i(fig, zooms, x, y0, side, gap, band=0.13):
    """the two windows, stacked; each with a black strip below the image for its scale bar."""
    for k, id_ in enumerate(PAIR):
        D, rng, zb = zooms[id_]
        px = D["s"]["px"]
        zsl = (slice(int(zb[0]), int(zb[1])), slice(int(zb[2]), int(zb[3])))
        ax = ax_at(fig, x, y0 + k * (side + band + gap), side, side + band)
        img = LS.fills(D, rng, zsl, 2)
        ppi = img.shape[1] / side                       # image pixels per inch
        ax.imshow(img, interpolation="lanczos", extent=(0, img.shape[1], img.shape[0], 0))
        LS.columns(ax, D, (zsl[0].start, zsl[0].stop, zsl[1].start, zsl[1].stop), f=2)
        ax.set_xlim(0, img.shape[1])
        ax.set_ylim(img.shape[0] + band * ppi, 0)
        ax.set_facecolor("black")
        image_axes(ax)
        yb = img.shape[0] + band * ppi / 2
        ax.plot([0.06 * ppi, 0.06 * ppi + 100 / px / 2], [yb, yb], color="white", lw=1.4, solid_capstyle="butt")
        ax.text(0.06 * ppi + 100 / px / 2 + 0.05 * ppi, yb, "100 µm", color="white", fontsize=6.5, ha="left", va="center")
        ax.text(-0.04, 1 - side / (side + band) / 2, GENO[D["s"]["genotype"]], transform=ax.transAxes, rotation=90, fontsize=8.9,
                ha="right", va="center")


def axes_overlaps(fig):
    r = fig.canvas.get_renderer()
    bbs = [a.get_tightbbox(r) for a in fig.axes]
    out = []
    for i in range(len(bbs)):
        for j in range(i + 1, len(bbs)):
            a, b = bbs[i], bbs[j]
            ix, iy = min(a.x1, b.x1) - max(a.x0, b.x0), min(a.y1, b.y1) - max(a.y0, b.y0)
            if ix > 1.5 and iy > 1.5:
                out.append(f"axes overlap {i} x {j} ({ix:.0f}x{iy:.0f} px)")
    return out


def insert():
    fig = plt.figure(figsize=(W, H))
    Ds = {k: LS.load(k) for k in PAIR}
    zooms = panel_g(fig, Ds)
    stats = panel_h(fig, 0.16, 4.45, 0.725, 0.46, 1.62)
    panel_i(fig, zooms, 3.55, 4.04, 1.04, 0.07)
    # panel letters at the page's positions (G 3.70/3.48, H 3.49/7.27, I 6.51/7.30)
    label(fig, 3.70 - X0, 3.48 - Y0, "G)", size=13.4)
    label(fig, 3.49 - X0, 7.27 - Y0, "H)")
    label(fig, 6.51 - X0, 7.30 - Y0, "I)")
    fig.set_dpi(int(S.MAX_PX / max(W, H)))
    probs = S.qa(fig) + axes_overlaps(fig)
    OUT.mkdir(parents=True, exist_ok=True)
    # transparent background: the insert's left strip (x 3.45-3.88 in, above y 7.2) lies over the edge of panel D
    fig.savefig(OUT / "fig3_GHI_insert.pdf", dpi=400, transparent=True)
    fig.savefig(OUT / "fig3_GHI_insert.png", dpi=int(S.MAX_PX / max(W, H)))
    fig.savefig(OUT / "fig3_GHI_insert_300dpi.png", dpi=300, transparent=True)
    plt.close(fig)
    r = fig.canvas.get_renderer()
    ext = []
    for a in fig.axes:
        bb = a.get_tightbbox(r).transformed(fig.dpi_scale_trans.inverted())
        ext.append((X0 + bb.x0, X0 + bb.x1, Y0 + H - bb.y1, Y0 + H - bb.y0))
    for t in fig.texts:
        bb = t.get_window_extent(r).transformed(fig.dpi_scale_trans.inverted())
        ext.append((X0 + bb.x0, X0 + bb.x1, Y0 + H - bb.y1, Y0 + H - bb.y0))
    print("on the page (in): ink spans x %.2f-%.2f, y %.2f-%.2f" % (min(e[0] for e in ext), max(e[1] for e in ext),
                                                                   min(e[2] for e in ext), max(e[3] for e in ext)))
    clash = [e for e in ext if e[0] < 3.88 and e[2] < 7.2 and not (3.69 < e[0] < 3.72)]
    print("ink over panel D's image (x < 3.88 in, y < 7.2 in), apart from the G) letter:", len(clash))
    print("insert", W, "x", H, "in; layout problems:", len(probs))
    for p_ in probs:
        print("   ", p_)
    for k, v in stats.items():
        print(f"{k:18s} diff {v['diff']:+.3f}  p {v['p']:.3f}  mice {v['na']}/{v['nb']}")


def mock():
    """the Fig 3 page (rendered at 150 dpi) with the old G-I covered and the insert (300 dpi raster) on top."""
    import pypdfium2 as pdfium
    from PIL import Image
    pdf = pdfium.PdfDocument(str(FIG3))
    page = pdf[0].render(scale=150 / 72).to_pil().convert("RGB")
    ins = Image.open(OUT / "fig3_GHI_insert_300dpi.png").convert("RGBA")
    fig = plt.figure(figsize=(8.5, 11))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.imshow(np.asarray(page), extent=(0, 8.5, 11, 0), interpolation="lanczos")
    # cover the old G (right of the D image, which ends at x 3.84) and the old H/I strip; keep the old "G)" letter
    for (x, y, w, h) in ((3.88, 3.52, 8.5 - 3.88, 7.24 - 3.52), (3.45, 7.24, 8.5 - 3.45, 9.85 - 7.24)):
        ax.add_patch(plt.matplotlib.patches.Rectangle((x, y), w, h, fc="white", ec="none", zorder=2))
    ax.imshow(np.asarray(ins), extent=(X0, X0 + W, Y0 + H, Y0), interpolation="lanczos", zorder=3)
    ax.set_xlim(0, 8.5)
    ax.set_ylim(11, 0)
    ax.axis("off")
    fig.savefig(OUT / "fig3_mock.png", dpi=int(S.MAX_PX / 11))
    fig.savefig(OUT / "fig3_mock.pdf", dpi=300)
    plt.close(fig)
    print("mock written")


if __name__ == "__main__":
    insert()
    mock()
