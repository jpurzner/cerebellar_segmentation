"""
Representative layer segmentation, WT and cKO (2026-12-15).

    python3 scripts/layer_segmentation_figure.py                 # -> figures/segmentation/layer_segmentation_examples
    python3 scripts/layer_segmentation_figure.py s3_3 s3_5       # a chosen pair (WT, cKO)
    python3 scripts/layer_segmentation_figure.py 10x             # the same rule on the 2017 litter (10x) -> ..._10x

Choice (default): the 20x litter (one staining run per slide). Per section, the distance of its EGL thickness, ML
thickness and IGL area per mm of surface from its genotype's mean (mouse means), in units of the SD over sections;
among sections with few flattening errors (< 5% of columns near an error sign) and a near-continuous EGL (> 98%), the
slide whose closest WT and closest cKO section are both nearest their means (smallest larger distance). This gives
s3_3 (WT) and s3_5 (cKO) at 20x, s5_G and s5_B at 10x.

Panels per genotype: the whole section (p27 magenta, NeuN green, DAPI blue; network inputs), the same section with the
pipeline's layers (outer and inner EGL, ML, IGL, white matter) as see-through fills over DAPI, and a 500 um window with every 20th measured column (40 um apart:
EGL, ML and the top of the IGL along each column). Both whole sections are drawn at the same scale.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402

plt = S.plt
S.FIG = CP.ROOT / "figures/segmentation"
LAYER = {2: ("oEGL", "#ffc800"), 6: ("iEGL", "#c724b1"), 3: ("ML", "#286eff"), 4: ("IGL", "#00bea0"), 5: ("WM", "#f06414")}
CH = {"p27": "#d64fd0", "NeuN": "#3fbf4a", "DAPI": "#4f8dff"}
ZOOM_UM = 500.0
ALPHA = 0.42
COL_EVERY = 20


def choose(imaging="20x"):
    d = pd.read_csv(CP.OUT / "sections.csv")
    d = d[d.imaging == imaging].copy()
    ms = ["EGL_thick_tm_um", "ML_thick_tm_um", "IGL_area_per_mm"]
    sd = d[ms].std()
    gm = d.groupby(["genotype", "animal"])[ms].mean().groupby("genotype").mean()
    d["dist"] = [float(np.sqrt((((r[ms] - gm.loc[r.genotype]) / sd) ** 2).sum())) for _, r in d.iterrows()]
    d["slide"] = d.section.str[1]
    good = d[(d.err_cols_frac < 0.05) & (d.egl_continuous > 0.98)]
    best = None                                            # the slide whose best WT and best cKO are both most typical
    for sl, gsl in good.groupby("slide"):
        w_, k_ = gsl[gsl.genotype == "WT"], gsl[gsl.genotype == "cKO"]
        if len(w_) and len(k_):
            w_, k_ = w_.sort_values("dist").iloc[0], k_.sort_values("dist").iloc[0]
            if best is None or max(w_.dist, k_.dist) < best[0]:
                best = (max(w_.dist, k_.dist), w_, k_)
    _, wt, ko = best
    print(d[["section", "genotype", "slide", "dist", "err_cols_frac", "egl_continuous"] + ms].sort_values(["genotype", "dist"]).round(3).to_string(index=False))
    return wt.section, ko.section, d.set_index("section"), gm


def load(id_):
    s = CP.meta(id_)
    A, _ = CP.read(s)
    z = np.load(CP.OUT / f"{id_}.npz")
    g = z["grid_labels"]
    H, W = A.shape[1:]
    sy, sx = (H - 1) / (g.shape[0] - 1), (W - 1) / (g.shape[1] - 1)     # the flattening's grid -> pixel scale
    parts = np.load(CP.OUT / "quant" / "parts" / f"{id_}.npz")
    sp = np.load(CP.OUT / "egl_split" / f"{id_}.npz")          # outer (2) / inner (6) EGL, scripts/egl_split.py (2026-12-21)
    return dict(s=s, A=A, g=g, g7=sp["grid7"], b=sp["b"], sy=sy, sx=sx, X=z["X"], L=z["L"], valid=z["valid"], counted=parts["col__counted"])


def ranges(D):
    tis = D["g"] > 0
    out = {}
    for k, ch in enumerate(("p27", "NeuN", "DAPI")):
        a = D["A"][k][:: 8, :: 8]
        gi = np.clip(np.round(np.arange(a.shape[0]) * 8 / D["sy"]).astype(int), 0, tis.shape[0] - 1)
        gj = np.clip(np.round(np.arange(a.shape[1]) * 8 / D["sx"]).astype(int), 0, tis.shape[1] - 1)
        v = a[tis[gi][:, gj]]                                  # tissue pixels only
        out[ch] = (np.percentile(v, 0.5), np.percentile(v, 99.7))
    return out


def merge(D, rng, sl, f=1):
    out = 0
    for k, ch in enumerate(("p27", "NeuN", "DAPI")):
        a = D["A"][k][sl].astype(np.float32)
        if f > 1:
            h, w = a.shape[0] // f * f, a.shape[1] // f * f
            a = a[:h, :w].reshape(h // f, f, w // f, f).mean((1, 3))
        lo, hi = rng[ch]
        out = out + np.clip((a - lo) / (hi - lo), 0, 1)[..., None] * np.array(plt.matplotlib.colors.to_rgb(CH[ch]), np.float32)
    return np.clip(out, 0, 1)


def fills(D, rng, sl, f=1):
    a = D["A"][2][sl].astype(np.float32)
    if f > 1:
        h, w = a.shape[0] // f * f, a.shape[1] // f * f
        a = a[:h, :w].reshape(h // f, f, w // f, f).mean((1, 3))
    lo, hi = rng["DAPI"]
    base = np.repeat((np.clip((a - lo) / (hi - lo), 0, 1) * 0.7)[..., None], 3, -1)
    r0, c0 = sl[0].start, sl[1].start
    ii = r0 + (np.arange(base.shape[0]) + 0.5) * f
    jj = c0 + (np.arange(base.shape[1]) + 0.5) * f
    gi = np.clip(np.round(ii / D["sy"]).astype(int), 0, D["g"].shape[0] - 1)
    gj = np.clip(np.round(jj / D["sx"]).astype(int), 0, D["g"].shape[1] - 1)
    lab = D["g7"][gi][:, gj]
    out = base.copy()
    for code, (_, col) in LAYER.items():
        m = lab == code
        out[m] = (1 - ALPHA) * base[m] + ALPHA * np.array(plt.matplotlib.colors.to_rgb(col), np.float32)
    return out


def bbox(D, pad_um=60):
    ys, xs = np.nonzero(D["g"] > 0)
    p = pad_um / CP.GRID
    return ((ys.min() - p) * D["sy"], (ys.max() + p) * D["sy"], (xs.min() - p) * D["sx"], (xs.max() + p) * D["sx"])


def choose_zoom(D):
    """a 500 um window holding all four layers, most of it tissue, with the most counted columns."""
    g = D["g"]
    n = int(round(ZOOM_UM / CP.GRID))
    st = int(round(50 / CP.GRID))
    Xc = D["X"][..., 0], D["X"][..., 1]
    mid_r = np.nanmedian(np.where(D["valid"], Xc[0], np.nan), axis=1)
    mid_c = np.nanmedian(np.where(D["valid"], Xc[1], np.nan), axis=1)
    best = None
    for r in range(0, g.shape[0] - n, st):
        for c in range(0, g.shape[1] - n, st):
            w = g[r:r + n, c:c + n]
            if (w > 0).mean() < 0.85:
                continue
            fr = [(w == k).mean() for k in (2, 3, 4, 5)]
            sc = min(fr[0] / 0.08, fr[1] / 0.15, fr[2] / 0.2, fr[3] / 0.05, 1.0)
            inside = (mid_r >= r) & (mid_r < r + n) & (mid_c >= c) & (mid_c < c + n)
            cnt = (D["counted"] & inside).sum()
            key = (round(sc, 1), cnt)
            if best is None or key > best[0]:
                best = (key, r, c)
    _, r, c = best
    return (r * D["sy"], (r + n) * D["sy"], c * D["sx"], (c + n) * D["sx"])


def columns(ax, D, box, f=1):
    r0, r1, c0, c1 = box
    for k in np.flatnonzero(D["counted"])[:: COL_EVERY]:
        v = D["valid"][k]
        rr, cc = D["X"][k, v, 0] * D["sy"], D["X"][k, v, 1] * D["sx"]
        lab = D["L"][k, v]
        inb = (rr >= r0) & (rr < r1) & (cc >= c0) & (cc < c1)
        if inb.mean() < 0.8:
            continue
        # surface -> through EGL and ML -> first IGL sample
        stop = np.flatnonzero(lab == 4)
        e = stop[0] + 1 if len(stop) else len(lab)
        ax.plot((cc[:e] - c0) / f, (rr[:e] - r0) / f, color="white", lw=0.5, alpha=0.9)
        if len(stop):
            ax.plot([(cc[stop[0]] - c0) / f], [(rr[stop[0]] - r0) / f], marker="o", ms=1.2, color="white", mec="none")


def main(pair=None, imaging="20x"):
    wt, ko, d, gm = choose(imaging)
    if pair:
        wt, ko = pair
    print("pair:", wt, ko)
    Ds = {wt: load(wt), ko: load(ko)}
    px = {k: D["s"]["px"] for k, D in Ds.items()}
    boxes = {k: bbox(D) for k, D in Ds.items()}
    size_um = max(max((b[1] - b[0]) * px[k], (b[3] - b[2]) * px[k]) for k, b in boxes.items())
    fig = plt.figure(figsize=(7.1, 8.9))
    gs = fig.add_gridspec(3, 4, height_ratios=[1.6, 1.6, 0.9], left=0.015, right=0.985, top=0.94, bottom=0.085, hspace=0.16, wspace=0.05)
    letters = iter("ABCDEFGHIJ")
    for col, id_ in enumerate((wt, ko)):
        D = Ds[id_]
        rng = ranges(D)
        b = boxes[id_]
        cy, cx = (b[0] + b[1]) / 2, (b[2] + b[3]) / 2
        half = size_um / px[id_] / 2
        H, W = D["A"].shape[1:]
        r0, r1 = int(max(cy - half, 0)), int(min(cy + half, H))
        c0, c1 = int(max(cx - half, 0)), int(min(cx + half, W))
        sl = (slice(r0, r1), slice(c0, c1))
        f = 6
        zb = choose_zoom(D)
        r = d.loc[id_]
        for row, kind in enumerate(("merge", "fills")):
            ax = fig.add_subplot(gs[row, 2 * col:2 * col + 2])
            img = merge(D, rng, sl, f) if kind == "merge" else fills(D, rng, sl, f)
            ext = (c0, c0 + img.shape[1] * f, r0 + img.shape[0] * f, r0)
            ax.imshow(img, extent=ext, interpolation="lanczos")
            ax.set_xlim(cx - half, cx + half)
            ax.set_ylim(cy + half, cy - half)
            ax.set_facecolor("black")
            ax.set_xticks([]); ax.set_yticks([])
            if kind == "fills":
                ax.add_patch(plt.matplotlib.patches.Rectangle((zb[2], zb[0]), zb[3] - zb[2], zb[1] - zb[0], fill=False, ec="white", lw=0.8))
            x0 = cx - half + 0.05 * 2 * half
            y0 = cy + half - 0.05 * 2 * half
            ax.plot([x0, x0 + 500 / px[id_]], [y0, y0], color="white", lw=1.3, solid_capstyle="butt")
            ax.text(x0 + 250 / px[id_], y0 - 0.012 * 2 * half, "500 µm", color="white", fontsize=5.5, ha="center", va="bottom")
            L = next(letters)
            if row == 0:
                ax.set_title(f"{L}  {D['s']['genotype']} ({id_}, mouse {D['s']['animal']}): immunofluorescence", loc="left", fontweight="bold", fontsize=6.8)
            else:
                ax.set_title(f"{L}  Layers (automated pipeline)", loc="left", fontweight="bold", fontsize=6.8)
                g_ = D["s"]["genotype"]
                ax.text(0.99, 0.015, f"EGL {r.EGL_thick_tm_um:.1f} µm (mean of {g_} mice {gm.loc[g_, 'EGL_thick_tm_um']:.1f}), "
                        f"ML {r.ML_thick_tm_um:.1f} ({gm.loc[g_, 'ML_thick_tm_um']:.1f}),\nIGL {r.IGL_area_per_mm:.1f} µm²/µm ({gm.loc[g_, 'IGL_area_per_mm']:.1f}); "
                        f"columns measured {r.counted_frac:.0%}", transform=ax.transAxes, fontsize=5.2, color="white", ha="right", va="bottom")
        zsl = (slice(int(zb[0]), int(zb[1])), slice(int(zb[2]), int(zb[3])))
        for k, kind in enumerate(("merge", "fills")):
            ax = fig.add_subplot(gs[2, 2 * col + k])
            img = merge(D, rng, zsl, 2) if kind == "merge" else fills(D, rng, zsl, 2)
            ax.imshow(img, interpolation="lanczos")
            if kind == "fills":
                columns(ax, D, (zsl[0].start, zsl[0].stop, zsl[1].start, zsl[1].stop), f=2)
            ax.set_xlim(0, img.shape[1]); ax.set_ylim(img.shape[0], 0)
            ax.set_xticks([]); ax.set_yticks([])
            ax.plot([6, 6 + 100 / px[id_] / 2], [img.shape[0] - 8] * 2, color="white", lw=1.2, solid_capstyle="butt")
            L = next(letters)
            ax.set_title(f"{L}  {'Window, IF' if kind == 'merge' else 'Layers, measured columns'}", loc="left", fontweight="bold", fontsize=6.3)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    hs = [Patch(fc=c, ec="0.3", lw=0.3, label=n) for n, c in LAYER.values()] + \
         [Patch(fc=CH["p27"], ec="none", label="p27"), Patch(fc=CH["NeuN"], ec="none", label="NeuN"), Patch(fc=CH["DAPI"], ec="none", label="DAPI"),
          Line2D([], [], color="0.35", lw=0.8, label="measured column (every 20th)")]
    fig.legend(handles=hs, loc="upper center", ncol=8, bbox_to_anchor=(0.5, 0.988), fontsize=5.8, handlelength=1.2, columnspacing=1.0, frameon=False)
    fig.text(0.5, 0.004,
             f"P7 sagittal sections of one slide ({imaging}, {px[wt]:.2f} µm/px), the WT and cKO sections closest to their genotype's mean layer sizes (EGL and ML thickness, IGL area per mm of\n"
             "surface) among those with few flattening errors. A, B: the three stains used as network input, each at the section's own display range. C, D: the layers found by the pipeline\n"
             "(U-Net on the three stains, then cleaning), as see-through fills over DAPI; both whole sections at the same scale; white box, the window below. E–H: 500 µm windows; F, H:\n"
             "every 20th measured column (columns are 2 µm apart), from the surface through the EGL and ML to the top of the IGL (dot); thickness is measured along these columns\n"
             "(10% trimmed mean over the columns of a section). Bar in E–H: 100 µm.",
             ha="center", va="bottom", fontsize=5.4, color=S.INK2)
    S.FIG.mkdir(parents=True, exist_ok=True)
    probs = S.save(fig, "layer_segmentation_examples" + ("" if imaging == "20x" else "_10x"), dpi=300)
    print("layout problems:", probs)


if __name__ == "__main__":
    a = sys.argv[1:]
    if a == ["10x"]:
        main(None, "10x")
    else:
        main(tuple(a[:2]) if len(a) >= 2 else None)
