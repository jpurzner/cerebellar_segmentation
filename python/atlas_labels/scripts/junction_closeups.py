"""
Close-ups of NeuN at the inner EGL / ML junction, WT vs Ezh2 cKO, and how the edge measure is made (2026-12-31; the
user: "can you generate close up images of the neun, that clearly show the differences and give information about how
these quantifications were generated").

    python3 scripts/junction_closeups.py     # -> figures/junction/junction_closeups.pdf (3 pages), _p1.._p3.png,
                                             #    figures/junction/junction_closeups_legend.md

Page 1  slide 3 (WT s3_3, cKO s3_5, the pair of Figure 3): two 100 um windows per section from the curated straight
        crops, NeuN alone and with the measurement drawn on; DAPI of the same windows below.
Page 2  slides 1 and 2: the WT section and one cKO section of each slide, two windows each, NeuN alone.
Page 3  how the measure is made, on the slide 3 pair.

Choice of what is shown (no hand picking):
- cKO section of slides 1 and 2: the one whose curated-crop NeuN edge unevenness is closest to the mean of all 11 cKO
  sections; slide 3 keeps s3_5 (the Figure 3 pair).
- windows: 100 um of consecutive measured columns inside a curated crop whose NeuN edge SD (blocks in the window) is
  closest to the section's own over its curated crops; two that do not overlap.
Images: the 20x image resampled along the columns (straightened, 0.5 um; junction_row.straighten), depth from the DAPI
line (the DAPI edge's +-25 um running line, a ruler that does not depend on NeuN), NeuN / local ML background at the same
display range for every panel (0.8-2.6), DAPI / local ML background at one range for all DAPI panels.
"""
import io
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from matplotlib.path import Path as MPath
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import junction_neun as J  # noqa: E402
import junction_row as R  # noqa: E402
import junction_shape as JS  # noqa: E402
from ml_radial import crawford_howell  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)
OUT = J.OUT
FIGD = J.FIGD
ST = CP.STEP
WIN_UM = 100.0
DZ = np.arange(-30.0, 22.01, 0.5)
NEUN_RANGE = (0.8, 2.6)
YEL, CYAN = "#ffc800", "#00e5ff"


def section_data(id_):
    """strip, blocks with residuals, DAPI reference line, curated columns, and the NeuN / DAPI images (x local ML bg)."""
    T = J.strips(id_)
    d = pd.read_csv(OUT / f"blocks_{id_}.csv.gz")
    w = int(round(J.WIN_UM / ST))
    for st in ("NeuN", "DAPI"):
        d[f"{st}_res"] = J.residual(d, f"{st}_edge", w)
    ref = R.reference(T, d)
    _, pn = JS.column_shape(T, id_)
    crops = pd.read_csv(OUT / "crops_located.csv")
    cur = np.zeros(len(ref), bool)
    for _, c in crops[crops.section == id_].iterrows():
        cur |= MPath(np.c_[[c[f"r{k}"] for k in range(4)], [c[f"c{k}"] for k in range(4)]]).contains_points(pn)
    rel, _, drel = R.images(id_)
    d["curated"] = cur[d.col]
    return dict(id=id_, T=T, d=d, ref=ref, cur=cur, rel=rel, drel=drel)


def windows(D, n=2):
    L = int(WIN_UM / ST)
    T, d, ref, cur = D["T"], D["d"], D["ref"], D["cur"]
    ok = T["use"] & cur & np.isfinite(ref)
    target = d[d.curated].NeuN_res.std()
    cand = []
    for s0 in range(0, len(ok) - L, 5):
        if not ok[s0:s0 + L].all() or len(np.unique(T["piece"][s0:s0 + L])) > 1:
            continue
        q = d[(d.col >= s0) & (d.col < s0 + L)]
        if np.isfinite(q.NeuN_res).sum() < 6:
            continue
        cand.append((abs(q.NeuN_res.std() - target), s0))
    out = []
    for _, s0 in sorted(cand):
        if all(abs(s0 - o) >= L for o in out):
            out.append(s0)
        if len(out) == n:
            break
    return [(s0, s0 + L) for s0 in out]


def straight(D, j0, j1):
    (nr, dr), jj = R.straighten(D["T"], D["ref"], j0, j1, (D["rel"], D["drel"]), D["rel"].shape, DZ)
    return ndi.zoom(nr, 2, order=1), ndi.zoom(dr, 2, order=1)       # 0.25 um for display


def overlay(ax, D, j0, j1, legend=False):
    """the measurement on the image: NeuN edge per 12 um block, its running line, the DAPI line."""
    q = D["d"][(D["d"].col >= j0) & (D["d"].col < j1)].sort_values("col")
    x = (q.col - j0) * ST                                  # block centre column
    r = D["ref"][q.col.to_numpy()]
    ax.axhline(0, color=CYAN, lw=0.7, ls=(0, (1, 1.2)), label="DAPI line (ruler)")
    ax.plot(x, q.NeuN_edge - q.NeuN_res - r, color="white", lw=0.8, ls=(0, (3, 2)), label="its 100 µm running line")
    ax.plot(x, q.NeuN_edge - r, color=YEL, lw=1.0, marker="o", ms=2.4, label="NeuN edge, each 12 µm block")
    for xx in (q.col - J.B // 2 - j0) * ST:               # block boundaries
        if 0 < xx < (j1 - j0 - 1) * ST:
            ax.axvline(xx, color="white", lw=0.25, alpha=0.35)


def show(ax, img, rng, cmap="gray"):
    w = img.shape[1] * 0.25                                # display pixels are 0.25 um
    ax.imshow(img, cmap=cmap, vmin=rng[0], vmax=rng[1], extent=(0, w, DZ[-1], DZ[0]), interpolation="bilinear",
              aspect="equal")
    ax.set_xlim(0, w)
    ax.set_xticks([])
    ax.set_yticks([-20, -10, 0, 10, 20])
    ax.tick_params(labelsize=5.5, length=2)
    ax.grid(False)
    ax.plot([w - 14, w - 4], [DZ[-1] - 3] * 2, color="white", lw=1.6, solid_capstyle="butt")
    ax.text(w - 9, DZ[-1] - 4.2, "10 µm", color="white", fontsize=5.5, ha="center", va="bottom")


def title(ax, D, gt, j0, txt=""):
    q = D["d"][(D["d"].col >= j0) & (D["d"].col < j0 + int(WIN_UM / ST))]
    ax.set_title(f"{gt} {D['id']} · surface {j0 * ST / 1000:.2f} mm · edge SD here {q.NeuN_res.std():.1f} µm{txt}",
                 loc="left", fontsize=6.3, color=S.COL[gt], pad=2)


def save_page(fig, pdf, name):
    probs = S.qa(fig, name)
    w, h = fig.get_size_inches()
    dpi = min(300, int(S.MAX_PX / max(w, h)))
    fig.savefig(FIGD / f"{name}.png", dpi=dpi)
    pdf.savefig(fig)
    print(f"{name}: layout problems {len(probs)}", *probs[:10], sep="\n   ")
    import matplotlib.pyplot as plt
    plt.close(fig)


def pick_cko(slide, sh):
    q = sh[(sh.set == "curated") & (sh.imaging == "20x") & (sh.genotype == "cKO")]
    mu = q.NeuN_edge_sdc.mean()
    q = q[q.section.str[1] == str(slide)]
    return q.iloc[(q.NeuN_edge_sdc - mu).abs().argsort()].section.iloc[0]


def main():
    import matplotlib.pyplot as plt
    from matplotlib.backends.backend_pdf import PdfPages
    S.FIG = FIGD
    sh = pd.read_csv(OUT / "shape_sections.csv")
    pairs = {3: ("s3_3", "s3_5"), 1: ("s1_3", pick_cko(1, sh)), 2: ("s2_3", pick_cko(2, sh))}
    print("pairs:", pairs)
    pdf = PdfPages(FIGD / "junction_closeups.pdf")
    info = {}
    # ---------------------------------------------------------------- page 1: slide 3
    W3, K3 = (section_data(i) for i in pairs[3])
    win = {W3["id"]: windows(W3), K3["id"]: windows(K3)}
    info.update({k: v for k, v in win.items()})
    fig = plt.figure(figsize=(7.1, 9.7))
    gs = fig.add_gridspec(6, 2, height_ratios=[1, 1, 1, 1, 0.08, 1], hspace=0.42, wspace=0.12, left=0.07, right=0.99,
                          top=0.93, bottom=0.03)
    fig.text(0.07, 0.975, "NeuN at the inner EGL / ML junction, slide 3: WT s3_3 vs Ezh2 cKO s3_5 (curated straight crops)",
             fontsize=8.5, fontweight="bold")
    fig.text(0.07, 0.951, "Left: NeuN alone. Right: the same image with the measurement. EGL up, ML down; depth from the DAPI line.\n"
             "NeuN ÷ local ML background, same range (0.8–2.6) in every panel.", fontsize=6.3, color=S.INK2)
    rows = [(W3, "WT", win[W3["id"]][0]), (W3, "WT", win[W3["id"]][1]), (K3, "cKO", win[K3["id"]][0]), (K3, "cKO", win[K3["id"]][1])]
    lets = iter("ABCDEFGHIJ")
    imgs = {}
    for r, (D, gt, (j0, j1)) in enumerate(rows):
        nr, dr = straight(D, j0, j1)
        imgs[(D["id"], j0)] = (nr, dr)
        for c in range(2):
            ax = fig.add_subplot(gs[r, c])
            show(ax, nr, NEUN_RANGE)
            if c == 1:
                overlay(ax, D, j0, j1)
            ax.set_ylabel("µm from DAPI line" if c == 0 else "", fontsize=5.5)
            L_ = next(lets)
            if c == 0:
                title(ax, D, gt, j0)
                ax.text(-0.09, 1.08, L_, transform=ax.transAxes, fontsize=9, fontweight="bold")
            else:
                ax.set_title(f"{L_}  measurement on {L_ and chr(ord(L_) - 1)}", loc="left", fontsize=6.3, color=S.INK2, pad=2)
    ax.legend(loc="upper center", bbox_to_anchor=(-0.05, -0.08), ncol=3, fontsize=5.8, frameon=False, labelcolor=S.INK)
    allD = np.concatenate([imgs[(D["id"], w[0])][1].ravel() for D, _, w in rows])
    drng = tuple(np.percentile(allD, [1, 99.5]))
    for c, (D, gt, (j0, j1)) in enumerate((rows[0], rows[2])):
        ax = fig.add_subplot(gs[5, c])
        show(ax, imgs[(D["id"], j0)][1], drng)
        ax.set_ylabel("µm from DAPI line" if c == 0 else "", fontsize=5.5)
        ax.set_title(f"{next(lets)}  DAPI (control), {gt} {D['id']}, window {'A' if c == 0 else 'E'}", loc="left", fontsize=6.3,
                     color=S.COL[gt], pad=2)
    save_page(fig, pdf, "junction_closeups_p1")
    # ---------------------------------------------------------------- page 2: slides 1 and 2
    fig = plt.figure(figsize=(7.1, 9.7))
    gs = fig.add_gridspec(4, 2, hspace=0.36, wspace=0.12, left=0.07, right=0.99, top=0.93, bottom=0.03)
    fig.text(0.07, 0.975, "The same comparison on slides 1 and 2 (WT position 3 vs a cKO section of the same slide)",
             fontsize=8.5, fontweight="bold")
    fig.text(0.07, 0.957, "NeuN alone, curated straight crops, windows chosen as on page 1. Same display range as page 1.",
             fontsize=6.3, color=S.INK2)
    lets = iter("ABCDEFGH")
    for si, slide in enumerate((1, 2)):
        Ds = [section_data(i) for i in pairs[slide]]
        for c, (D, gt) in enumerate(zip(Ds, ("WT", "cKO"))):
            ws = windows(D)
            info[D["id"]] = ws
            for k, (j0, j1) in enumerate(ws):
                ax = fig.add_subplot(gs[2 * si + k, c])
                show(ax, straight(D, j0, j1)[0], NEUN_RANGE)
                ax.set_ylabel("µm from DAPI line" if c == 0 else "", fontsize=5.5)
                title(ax, D, gt, j0)
                ax.text(-0.09 if c == 0 else -0.03, 1.08, next(lets), transform=ax.transAxes, fontsize=9, fontweight="bold")
        del Ds
    save_page(fig, pdf, "junction_closeups_p2")
    # ---------------------------------------------------------------- page 3: method
    fig = plt.figure(figsize=(7.1, 9.7))
    gs = fig.add_gridspec(4, 1, height_ratios=[1.25, 1.1, 1.2, 1.2], hspace=0.55, left=0.08, right=0.98, top=0.915, bottom=0.05)
    fig.text(0.08, 0.982, "How the NeuN edge unevenness is measured", fontsize=8.5, fontweight="bold")
    g0 = gs[0].subgridspec(1, 2, wspace=0.15, width_ratios=[1, 1.35])
    ax = fig.add_subplot(g0[0])
    from matplotlib.patches import Polygon, Rectangle
    s = CP.meta(W3["id"])
    A, _ = CP.read(s)
    dp = JS.down(A[2], 8)
    del A
    ax.imshow(dp, cmap="gray", vmin=np.percentile(dp, 1), vmax=np.percentile(dp, 99.5), interpolation="bilinear")
    _, pn = JS.column_shape(W3["T"], W3["id"])
    m = W3["T"]["use"]
    ax.scatter(pn[m, 1] / 8, pn[m, 0] / 8, s=0.3, color=YEL, linewidths=0, rasterized=True)
    crops = pd.read_csv(OUT / "crops_located.csv")
    for _, c in crops[crops.section == W3["id"]].iterrows():
        ax.add_patch(Polygon(np.c_[[c[f"c{k}"] / 8 for k in range(4)], [c[f"r{k}"] / 8 for k in range(4)]], closed=True,
                             fill=False, edgecolor=CYAN, lw=0.9))
    j0, j1 = win[W3["id"]][0]
    pw = pn[j0:j1]
    ax.add_patch(Rectangle((np.nanmin(pw[:, 1]) / 8 - 6, np.nanmin(pw[:, 0]) / 8 - 6), np.ptp(pw[:, 1]) / 8 + 12,
                           np.ptp(pw[:, 0]) / 8 + 12, fill=False, edgecolor="#ff3b30", lw=1.0))
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)
    ax.set_title("A  Section (WT s3_3): measured EGL/ML border (yellow),\n    curated crops (cyan), window of page 1 A (red)",
                 loc="left", fontsize=6.3, fontweight="bold")
    ax = fig.add_subplot(g0[1])
    nr, _ = imgs[(W3["id"], j0)]
    show(ax, nr, NEUN_RANGE)
    overlay(ax, W3, j0, j1)
    ax.set_ylabel("µm from DAPI line", fontsize=5.5)
    ax.set_title("B  Straightened along the columns; 12 µm blocks (thin lines),\n    the NeuN edge of each block and its running line",
                 loc="left", fontsize=6.3, fontweight="bold")
    # C: the profile of one block
    g1 = gs[1].subgridspec(1, 3, wspace=0.45)
    q = W3["d"][(W3["d"].col >= j0) & (W3["d"].col < j1)].sort_values("col")
    bq = q.iloc[len(q) // 2]
    b = np.arange(int(bq.col) - J.B // 2, int(bq.col) - J.B // 2 + J.B)
    T = W3["T"]
    r0 = int(np.round(np.median(T["ebs"][b])))
    k0 = max(r0 - int(J.TOP_UM / ST), int(T["lead"][b].max()))
    ks = np.arange(k0, r0 + int(J.BOT_UM / ST))
    z = ks * ST - W3["ref"][int(bq.col)]
    Rb = T["R"]["NeuN"][b][:, ks]
    prof = Rb.mean(0)
    ax = fig.add_subplot(g1[0])
    ax.plot(prof, z, color=S.INK, lw=1.1, label="block mean")
    ax.plot(Rb[0::2].mean(0), z, color=S.WT, lw=0.7, ls=(0, (2, 1)), label="even columns")
    ax.plot(Rb[1::2].mean(0), z, color=S.CKO, lw=0.7, ls=(0, (2, 1)), label="odd columns")
    pk = np.nanmax(prof)
    h = 1 + 0.5 * (pk - 1)
    ax.axvline(1, color=S.MUTED, lw=0.6)
    ax.axvline(h, color=YEL, lw=0.8, ls="--")
    ax.axhline(bq.NeuN_edge - W3["ref"][int(bq.col)], color=YEL, lw=1.0)
    ax.invert_yaxis()
    ax.set_xlabel("NeuN ÷ ML level")
    ax.set_ylabel("µm from DAPI line")
    ax.text(1.02, z[0] + 2, "ML level", fontsize=5.5, color=S.INK2, rotation=90, va="top")
    ax.text(h + 0.03, z[-1] - 1, "half way peak–ML", fontsize=5.5, color=S.INK2, va="bottom")
    ax.set_title("C  One block: the edge = where NeuN\n    falls half way from its peak to the ML", loc="left", fontsize=6.3, fontweight="bold")
    ax.legend(fontsize=5.2, loc="upper right", handlelength=1.4)
    # D: residuals of the slide 3 pair, curated blocks
    ax = fig.add_subplot(g1[1])
    bins = np.arange(-20, 20.1, 1.0)
    txt = []
    for D, gt in ((W3, "WT"), (K3, "cKO")):
        rr = D["d"][D["d"].curated].NeuN_res.dropna()
        ax.hist(rr, bins=bins, density=True, histtype="step", color=S.COL[gt], lw=1.2)
        nz = (D["d"][D["d"].curated].NeuN_even - D["d"][D["d"].curated].NeuN_odd).std() / 2
        txt.append(f"{gt} {D['id']}: SD {rr.std():.1f}, noise {nz:.1f}\n→ corrected {np.sqrt(max(rr.std() ** 2 - nz ** 2, 0)):.1f} µm")
    ax.text(0.02, 0.98, "\n".join(txt), transform=ax.transAxes, fontsize=5.3, va="top", color=S.INK2)
    ax.set_xlabel("edge − running line (µm; + = into the ML)")
    ax.set_ylabel("density")
    ax.set_ylim(0, ax.get_ylim()[1] * 1.6)
    ax.set_title("D  Spread of the edge about its line\n    (curated blocks)", loc="left", fontsize=6.3, fontweight="bold")
    # E: per mouse, curated crops, with DAPI control
    ax = fig.add_subplot(g1[2])
    cu = sh[(sh.set == "curated") & (sh.imaging == "20x")]
    S.group_dots(ax, cu, "NeuN_edge_sdc", ylabel="NeuN edge SD, noise-corrected (µm)", fmt="{:.1f}", pooled=True, test=False)
    am = S.animal_means(cu, "NeuN_edge_sdc")
    p = crawford_howell(am[am.genotype == "WT"].NeuN_edge_sdc.iloc[0], am[am.genotype == "cKO"].NeuN_edge_sdc.values)[1]
    y0, y1 = ax.get_ylim()
    ax.set_ylim(y0, y1 + 0.18 * (y1 - y0))
    ax.text(0.5, 0.98, f"C–H {S.fmt_p(p)}", transform=ax.transAxes, ha="center", va="top", fontsize=6, color=S.INK2)
    ax.set_title("E  All 20x sections,\n    curated straight crops", loc="left", fontsize=6.3, fontweight="bold")
    # F, G: the controls and the shape classes
    g2 = gs[2].subgridspec(1, 3, wspace=0.55)
    for c, (st, col, ttl) in enumerate((("curated", "DAPI_edge_sdc", "F  DAPI edge, curated (control)"),
                                         ("straight", "NeuN_edge_sdc", "G  NeuN, all straight walls"),
                                         ("tip", "NeuN_edge_sdc", "H  NeuN, folium tips"))):
        ax = fig.add_subplot(g2[c])
        qq = sh[(sh.set == st) & (sh.imaging == "20x")]
        S.group_dots(ax, qq, col, ylabel=("DAPI" if col.startswith("DAPI") else "NeuN") + " edge SD (µm)", fmt="{:.1f}",
                     pooled=True, test=False)
        am = S.animal_means(qq, col)
        p = crawford_howell(am[am.genotype == "WT"][col].iloc[0], am[am.genotype == "cKO"][col].dropna().values)[1]
        y0, y1 = ax.get_ylim()
        ax.set_ylim(y0, y1 + 0.18 * (y1 - y0))
        ax.text(0.5, 0.98, f"C–H {S.fmt_p(p)}", transform=ax.transAxes, ha="center", va="top", fontsize=6, color=S.INK2)
        ax.set_title(ttl, loc="left", fontsize=6.3, fontweight="bold")
    # I: the steps in words
    ax = fig.add_subplot(gs[3])
    ax.axis("off")
    steps = [
        "1  Layers: the automated segmentation (U-Net, out-of-fold) and its flattening: columns at right angles to the surface, 2 µm apart, sampled every 2 µm.",
        "    Measured: columns off the cut surface, away from torn EGL and flattening errors, with ≥ 10 µm of EGL and ≥ 20 µm of ML.",
        "2  Each stain ÷ the column's ML level (median over the ML core), so 1 = ML neuropil. NeuN, DAPI and p27 alike.",
        "3  Blocks of 6 neighbouring columns (12 µm of surface): mean NeuN profile with depth (C). Edge = depth where NeuN falls,",
        "    below the band's peak, half way to the ML level. Blocks with a peak < 0.15 above the ML have no edge.",
        "4  Unevenness = SD of the edge about its own running median (blocks within ± 50 µm of surface), so slow changes of depth",
        "    along a folium do not count (D). Noise: the edge of the block's even columns against its odd columns; removed in quadrature.",
        "5  The same for DAPI (the lower edge of the dense EGL) as the control: it does not differ (F), so the EGL border itself is not ragged.",
        "6  Per section, then per mouse; 20x litter: the WT mouse against the 4 cKO mice (Crawford–Howell) and each cKO section against",
        "    the WT section of its own slide. Curated crops: the 43 straight crops of the earlier analysis, located in each panorama (A).",
        "7  Images: the same columns resampled at 0.5 µm (straightened), depth from the DAPI line; windows chosen by rule (edge SD closest",
        "    to the section's own), not by eye.",
    ]
    ax.text(0, 1, "I  Steps", fontsize=6.8, fontweight="bold", va="top", transform=ax.transAxes)
    ax.text(0, 0.9, "\n".join(steps), fontsize=5.8, va="top", transform=ax.transAxes, color=S.INK, linespacing=1.5)
    S.legend_groups(fig, y=0.968, litters=("20x",))
    save_page(fig, pdf, "junction_closeups_p3")
    pdf.close()
    pd.Series({k: str(v) for k, v in info.items()}).to_csv(OUT / "closeup_windows.csv", header=["windows_cols"])
    legend(pairs, sh, info)


def legend(pairs, sh, info):
    """legend and methods text, numbers from the tables."""
    st = pd.read_csv(OUT / "shape_stats.csv").set_index(["set", "measure"])
    jn = pd.read_csv(OUT / "stats.csv").set_index("measure")

    def g(set_, m):
        r = st.loc[(set_, m)]
        return f"WT {r.wt_20x:.1f} µm vs cKO {r.cko_20x_min:.1f}–{r.cko_20x_max:.1f} µm, Crawford–Howell p = {r.p_ch_20x:.2g}, cKO above its slide's WT in {r.same_slide}"
    L = ["# NeuN at the inner EGL / ML junction: close-ups and method", "",
         "Generated by `scripts/junction_closeups.py`; numbers from `outputs/pipeline/junction/shape_stats.csv` and `stats.csv`.", "",
         "## Legend (draft)", "",
         f"**NeuN+ cells at the inner EGL / ML junction are less evenly aligned in the Ezh2 cKO.** Close-ups of NeuN at the bottom of "
         f"the EGL in P7 WT and Ezh2 cKO cerebellum (20x), from straight folium walls (the curated crops of the layer analysis). "
         f"Images are straightened along the measuring columns (0.5 µm) and shown with the EGL up; depth is measured from the DAPI "
         f"edge of the EGL. NeuN is divided by the local ML background and shown at one display range in every panel. "
         f"Page 1: slide 3, WT {pairs[3][0]} and cKO {pairs[3][1]}; page 2: slides 1 ({pairs[1][0]}, {pairs[1][1]}) and 2 "
         f"({pairs[2][0]}, {pairs[2][1]}); WT and cKO of a slide were stained and imaged together. Windows (100 µm) were chosen by rule: "
         f"the stretch whose NeuN edge unevenness is closest to the section's own. Yellow: the NeuN edge of each 12 µm block; dashed: "
         f"its 100 µm running line; cyan: the DAPI line.", "",
         "## Result", "",
         f"- Curated straight crops: {g('curated', 'NeuN_edge_sdc')}.",
         f"- DAPI edge in the same crops (control): {g('curated', 'DAPI_edge_sdc')}.",
         f"- All straight walls: {g('straight', 'NeuN_edge_sdc')}.",
         f"- Folium tips: {g('tip', 'NeuN_edge_sdc')}.",
         f"- Whole sections, all 25 (both litters, litter-adjusted): cKO − WT {jn.loc['NeuN_edge_sdc', 'diff']:+.2f} µm, "
         f"p = {jn.loc['NeuN_edge_sdc', 'p']:.2g}; DAPI {jn.loc['DAPI_edge_sdc', 'diff']:+.2f} µm, p = {jn.loc['DAPI_edge_sdc', 'p']:.2g}.",
         "- Not different: porosity of the NeuN+ row, gaps, lacunarity (junction_row.py); NeuN+ share of the ML nuclei just below the EGL.",
         "", "## Methods (draft)", "",
         "Layers were taken from the automated segmentation and its flattening (columns at right angles to the surface, 2 µm apart, "
         "stains sampled every 2 µm in depth). Columns were used if they were off the cut surface, away from torn EGL and flattening "
         "errors, reached the IGL, and had at least 10 µm of EGL and 20 µm of ML. Each stain was divided by the column's ML level (the "
         "median over the ML from 10 µm below the EGL to 5 µm above the IGL, running median over 100 µm). In blocks of six neighbouring "
         "columns (12 µm of surface), the NeuN edge was the depth at which the block's mean NeuN profile fell, below the peak of the "
         "inner-EGL band, half way from that peak to the ML level (linear interpolation). Unevenness was the standard deviation of the "
         "edge about its running median over ± 50 µm of surface; measurement noise, estimated from the edges of each block's even and "
         "odd columns (noise SD = SD(even − odd) / 2), was removed in quadrature. The lower edge of the dense EGL in DAPI was measured "
         "the same way as a control. Straight walls and folium tips were separated by the curvature of the EGL/ML border (radius above "
         "or below 400 µm), and the 43 straight crops of the earlier analysis were located in their panoramas by template matching over "
         "rotation. Section values were averaged per mouse; in the 2018 litter (20x; 1 WT, 4 cKO mice) the WT mouse was compared with "
         "the cKO mice by the Crawford–Howell test, and each cKO section with the WT section of its own slide.", "",
         "## Notes", "",
         "- One WT mouse at 20x: the same-slide comparison carries most of the weight.",
         "- The 2017 litter (10x) goes the same way but is not significant alone (NeuN is weak at 10x).",
         "- The measure is about where NeuN+ cells sit in depth (the row steps up and down over 10–50 µm), not holes in the row.",
         f"- Windows shown (column ranges): {', '.join(f'{k}: {v}' for k, v in info.items())}.",
         ]
    (FIGD / "junction_closeups_legend.md").write_text("\n".join(L) + "\n")
    print("legend ->", FIGD / "junction_closeups_legend.md")


if __name__ == "__main__":
    main()
