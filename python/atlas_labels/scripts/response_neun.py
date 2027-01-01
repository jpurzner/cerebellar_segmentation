"""
Response figures for reviewer point 5 (NeuN staining and in vivo morphology, 2026-12-12, v2).

    python3 scripts/response_neun.py           # -> figures/response/R5a_neun_images, R5b_neun_layers, R5c_ml_nuclei_20x

R5a: NeuN immunofluorescence on P7 sagittal sections, WT against cKO from one slide of the 2018 litter (20x): whole
sections, then the straight lobule 4/5 crops of the earlier analysis (~/Dropbox/images/edu_repeat/p27/pieces),
turned so the surface is at the top, with the earlier analysis's EGL/ML and ML/IGL boundaries (its .ml_bounds rule,
ported below) and the ML nuclei. Nuclei (2026-12-14): Cellpose-SAM on DAPI cut to the DAPI outline
(ml_crops_cellpose.py, the same bands); until then the R threshold + watershed (segment_ml_nuclei.R, BATCH_R).
R5b: NeuN by layer and layer size on all 25 sections (4 WT, 7 cKO mice, both litters; pixel measures, no single
nuclei needed). p: cKO - WT on mouse means with litter as a factor. (2026-12-15: the user keeps the 10x NeuN in the
layer measures; only single-nucleus measures are 20x-only.)
R5c: ML nuclei on the 20x images only (nuclear shape cannot be measured at 10x): the 2018 litter, 1 WT and 4 cKO
mice. Top row: the 43 straight crops of the earlier analysis, re-segmented with Cellpose (BATCH). Bottom row: the
pipeline's whole 20x sections (Cellpose, cerebellum_pipeline.py nuclei). One WT mouse: p = Crawford & Howell's test of the WT mouse against the 4 cKO mice
(t = (WT - mean cKO) / (SD cKO * sqrt(5/4)), 3 df); the crops are not independent replicates.

v1 (whole-section stretches picked by rule, nuclei pooled over 10x and 20x) is kept in the session scratchpad.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from matplotlib.patches import Ellipse
from scipy import ndimage as ndi
from scipy import stats

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402

plt = S.plt
S.FIG = CP.ROOT / "figures/response"
Q = CP.OUT / "quant"
PIECES = Path.home() / "Dropbox/images/edu_repeat/p27/pieces"
RQ = Path.home() / "Dropbox/Q_research/R_projects/cerebellar_layer_quant"
BATCH_R = RQ / "output/figures/batch_ml_nuclei.csv"        # the earlier R analysis (threshold + watershed in the ML band)
BATCH = CP.OUT / "quant" / "ml_crops_cellpose.csv"         # 2026-12-14: same crops and bands, Cellpose (ml_crops_cellpose.py)
PX = 0.5119                                   # um per pixel, 20x
PAIR = (("s1_3", "2018_05_22_s1_3_p27-0019_fused_crop_4_5.tif"),     # WT, slide 1 position 3
        ("s1_2", "2018_05_22_s1_2_p27-0021_fused_crop_4_5.tif"))     # cKO, slide 1 position 2
WIDTH_PX, ABOVE_UM, BELOW_IGL_UM = 600, 10.0, 95.0
ECC, RADIAL = 0.85, 30.0                      # the earlier analysis's thresholds
NEUN, P27, DAPI = "#3fbf4a", "#d64fd0", "#4f8dff"    # display colours: green, magenta, blue


# ------------------------------------------------------------------------------------------------- the straight crops
def ml_bounds(dapi, k=15, trim=5):
    """segment_ml_nuclei.R .ml_bounds, ML region 2, in 0-based TIFF columns. The lobule crops span a fissure:
    IGL -> ML -> EGL of one folium, the fissure, then EGL -> ML -> IGL of the next, so region 2 is the second folium's
    ML with its surface (the fissure) on the low-column side. R's rule: the DAPI peak in the last quarter (IGL),
    leftwards to where DAPI falls below 55 % of it (ML/IGL boundary), on to where it is back above 70 % (EGL/ML
    boundary); DAPI scaled 0-1, averaged down each TIFF column, 15-column running mean. The surface, for the figure
    only: the DAPI dip between the two fused EGLs, left of the EGL peak."""
    v = (dapi - dapi.min()) / (dapi.max() - dapi.min() + 1e-9)
    sm = pd.Series(v.mean(0)).rolling(k, center=True).mean().ffill().bfill().to_numpy()
    n = len(sm)
    bot = np.arange(int(n * 0.75), n)
    p2 = int(bot[np.argmax(sm[bot])])
    v2 = sm[p2]
    b = np.arange(p2, -1, -1)
    w = b[sm[b] < v2 * 0.55]
    e2 = int(w[0]) if len(w) else p2 - 39                 # ML/IGL boundary
    srch = np.arange(e2 - 15, max(-1, e2 - 400), -1)
    w = srch[sm[srch] >= v2 * 0.70]
    s2 = int(w[0]) if len(w) else max(0, e2 - 150)        # EGL/ML boundary
    pk = s2
    while pk > 1 and sm[pk - 1] >= sm[pk]:
        pk -= 1                                           # leftwards uphill from the EGL/ML boundary: the EGL peak
    surf = pk
    while surf > 1 and sm[surf - 1] < sm[surf]:
        surf -= 1                                         # then downhill: the dip between the fused EGLs (fissure)
    return dict(surface=surf, egl_peak=pk, egl_ml=s2, ml_igl=e2, region_start=s2 + trim + 1)   # region_start: R, 1-based


def load_crop(name):
    A = tifffile.imread(PIECES / name).astype(np.float32)            # p27, NeuN, DAPI; rows = along the surface
    b = ml_bounds(A[2])
    B = pd.read_csv(BATCH)
    nuc = B[(B.image_name == name) & (B.ml_region == 2)].copy()
    assert len(nuc) and int(nuc.region_row_start.iloc[0]) == b["region_start"], (name, b, nuc.region_row_start.iloc[0])
    # R / EBImage: x = TIFF column (depth), y = TIFF row, 1-based; the region starts at TIFF column region_row_start
    nuc["tcol"] = nuc.row_px + nuc.region_row_start - 2
    nuc["trow"] = nuc.col_px - 1
    y0 = max(0, b["surface"] - int(ABOVE_UM / PX))
    y1 = min(A.shape[2], b["ml_igl"] + int(BELOW_IGL_UM / PX))
    x0 = (A.shape[1] - WIDTH_PX) // 2
    D = np.transpose(A[[1, 0, 2], x0:x0 + WIDTH_PX, y0:y1], (0, 2, 1))   # NeuN, p27, DAPI; depth down, surface along x
    nuc["x"], nuc["y"] = nuc.trow - x0, nuc.tcol - y0
    return dict(D=D, b={k: v - y0 for k, v in b.items() if k != "region_start"}, nuc=nuc, full=A)


def disp(a, lo, hi):
    return np.clip((a - lo) / max(hi - lo, 1e-6), 0, 1)


def levels(a, q=(0.5, 99.7), keep=20):
    """per stain display range: percentiles of the pixels brighter than the keep-th percentile of DAPI."""
    t = a[2] > np.percentile(a[2], keep)
    return [(float(np.percentile(a[k][t], q[0])), float(np.percentile(a[k][t], q[1]))) for k in range(3)]


def composite(chs, lev):
    rgb = np.zeros(chs[0].shape + (3,), np.float32)
    for a, (lo, hi), col in zip(chs, lev, (NEUN, P27, DAPI)):
        rgb += disp(a, lo, hi)[..., None] * np.array([int(col[i:i + 2], 16) / 255 for i in (1, 3, 5)], np.float32)
    return np.clip(rgb, 0, 1)


def overview(id_):
    s = CP.meta(id_)
    A, _ = CP.read(s)
    f = max(1, int(round(4.0 / s["px"])))
    H, W = (A.shape[1] // f) * f, (A.shape[2] // f) * f
    return A[[1, 0, 2], :H, :W].reshape(3, H // f, f, W // f, f).mean((2, 4)), f, s


def fig_images():
    crops = {id_: load_crop(nm) for id_, nm in PAIR}
    ovs = {id_: overview(id_) for id_, _ in PAIR}
    nv = max(c["D"].shape[1] for c in crops.values())
    fig = plt.figure(figsize=(7.1, 5.55))
    gs = fig.add_gridspec(3, 5, height_ratios=[1.75, 1, 1], hspace=0.13, wspace=0.04, left=0.075, right=0.995, top=0.955, bottom=0.115)
    gso = gs[0, :].subgridspec(1, 2, wspace=0.08)
    for j, (id_, _) in enumerate(PAIR):
        ov, f, s = ovs[id_]
        ax = fig.add_subplot(gso[0, j])
        ax.imshow(composite(ov, levels(ov, (0.5, 99.8), 50)), interpolation="lanczos")
        h, w = ov.shape[1:]
        ax.plot([w * 0.06, w * 0.06 + 500 / (s["px"] * f)], [h * 0.95] * 2, color="white", lw=1.6, solid_capstyle="butt")
        ax.text(w * 0.06 + 250 / (s["px"] * f), h * 0.93, "500 µm", color="white", fontsize=5.5, ha="center", va="bottom")
        ax.set_axis_off()
        ax.set_title(f"{'AB'[j]}  {s['genotype']}, section {id_} (2018 litter, slide 1, position {id_[-1]})", loc="left", fontweight="bold", fontsize=7)
    names = ["NeuN", "p27", "DAPI", "merge", "NeuN+ ML nuclei"]
    for i, (id_, nm) in enumerate(PAIR):
        c = crops[id_]
        D, b, N = c["D"], c["b"], c["nuc"]
        lev = levels(D)
        hh, ww = D.shape[1:]
        for j in range(5):
            ax = fig.add_subplot(gs[1 + i, j])
            if j < 3:
                ax.imshow(disp(D[j], *lev[j]), cmap="gray", vmin=0, vmax=1, interpolation="lanczos")
            elif j == 3:
                ax.imshow(composite(D, lev), interpolation="lanczos")
            else:
                ax.imshow(disp(D[2], *lev[2]) * 0.75, cmap="gray", vmin=0, vmax=1, interpolation="lanczos")
                for _, r_ in N[N.neun_positive].iterrows():         # NeuN+ only: the nuclei that are measured
                    if not (2 < r_.x < ww - 2 and 2 < r_.y < hh - 2):
                        continue
                    ang = np.degrees(np.arctan2(np.cos(r_.theta_rad), np.sin(r_.theta_rad)))   # theta: from depth toward the surface axis
                    ax.add_patch(Ellipse((r_.x, r_.y), r_.major_px, r_.minor_px, angle=ang, fill=False,
                                         ec=NEUN, lw=1.0 if r_.eccentricity > ECC else 0.45))
            if j >= 3:                                     # the earlier analysis's boundaries
                for k in ("egl_ml", "ml_igl"):
                    ax.axhline(b[k], color="white", lw=0.6, ls=(0, (2.5, 1.8)), alpha=0.9)
            ax.set_xlim(0, ww)
            ax.set_ylim(nv, 0)
            ax.set_xticks([])
            ax.set_yticks([])
            for sp in ax.spines.values():
                sp.set_visible(False)
            if i == 0:
                ax.set_title(names[j], fontsize=6.5, pad=3)
            if j == 3:
                ax.plot([ww * 0.62, ww * 0.62 + 50 / PX], [hh * 0.95] * 2, color="white", lw=1.6, solid_capstyle="butt")
                ax.text(ww * 0.62 + 25 / PX, hh * 0.93, "50 µm", color="white", fontsize=5.5, ha="center", va="bottom")
            if j == 0:
                yy = [b["surface"], b["egl_ml"], b["ml_igl"], hh]
                for (a_, b_), lab in zip(zip(yy[:-1], yy[1:]), ("EGL", "ML", "IGL")):
                    ax.annotate("", xy=(-0.03 * ww, a_ + 2), xytext=(-0.03 * ww, b_ - 2), arrowprops=dict(arrowstyle="-", color=S.INK2, lw=0.8), annotation_clip=False)
                    ax.text(-0.07 * ww, (a_ + b_) / 2, lab, fontsize=5.5, color=S.INK2, ha="right", va="center", rotation=90)
                g = CP.meta(id_)["genotype"]
                ax.text(-0.36 * ww, nv / 2, f"{'CD'[i]}  {g}", fontsize=7, fontweight="bold", ha="center", va="center", rotation=90)
        print(id_, nm, {k: round(v * PX, 1) for k, v in b.items()}, "nuclei", len(N), flush=True)
    fig.text(0.5, 0.005,
             "P7 sagittal sections, 20x (0.51 µm/px), from one slide; display range set per section and stain (0.5th–99.7/99.8th percentile of its tissue). C, D: the straight\n"
             "lobule 4/5 crops of the earlier analysis (the lobule 5 side of the fissure), transposed (a quarter turn and a mirror) so the surface is at the top; 307 µm wide. Dashed: the earlier analysis's EGL/ML and ML/IGL\n"
             "boundaries (DAPI rule). NeuN+ ML nuclei: Cellpose segmentation of DAPI, cut to the DAPI outline; the NeuN+ ones, which are measured; thick outline, elongated (eccentricity > 0.85).\n"
             "Above the surface: the fused EGL of lobule 4. Merge: NeuN green, p27 magenta, DAPI blue.",
             ha="center", va="bottom", fontsize=5.6, color=S.INK2)
    return fig


# ------------------------------------------------------------------------------------------------- quantification
def _prof_rel_ml(df, P, st):
    return {r.section: P[f"{r.section}__layer_{st}"] / max(r[f"{st}_ML"], 1e-6) for _, r in df.iterrows()}


def fig_layers():
    """NeuN by layer and layer size, all 25 sections."""
    df = pd.read_csv(Q / "sections.csv")
    P = np.load(Q / "profiles.npz")
    fig = plt.figure(figsize=(7.1, 4.9))
    gs = fig.add_gridspec(2, 4, hspace=0.78, wspace=0.62, left=0.075, right=0.985, top=0.86, bottom=0.15)
    stats_ = []
    ax = fig.add_subplot(gs[0, :2])
    nb = int(P["nbin"])
    x = (np.arange(3 * nb) + 0.5) / nb
    prof = _prof_rel_ml(df, P, "NeuN")
    for g, m, ls, lw in (("WT", "10x", "-", 1.4), ("cKO", "10x", "-", 1.4), ("WT", "20x", (0, (3, 1.6)), 1.0), ("cKO", "20x", (0, (3, 1.6)), 1.0)):
        am = [np.nanmean(np.stack([prof[s_] for s_ in d.section]), 0) for _, d in df[(df.genotype == g) & (df.imaging == m)].groupby("animal")]
        if not am:
            continue
        A = np.stack(am)
        mu = np.nanmean(A, 0)
        if len(A) > 1:
            se = np.nanstd(A, 0, ddof=1) / np.sqrt(len(A))
            ax.fill_between(x, mu - se, mu + se, color=S.COL[g], alpha=0.16, lw=0)
        ax.plot(x, mu, color=S.COL[g], ls=ls, lw=lw, label=f"{g}, {S.LITTER[m]} ({len(A)} {'mouse' if len(A) == 1 else 'mice'})")
    for v in (1, 2):
        ax.axvline(v, color=S.MUTED, lw=0.6, ls=(0, (2, 2)), zorder=0)
    ax.axhline(1, color=S.AXIS, lw=0.5, zorder=0)
    for v, nm in ((0.5, "EGL"), (1.5, "ML"), (2.5, "IGL, first 40 µm")):
        ax.text(v, 1.0, nm, transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6, color=S.INK2)
    ax.set_xlim(0, 3)
    ax.set_xticks([0, 1, 2, 3], ["surface", "", "", ""])
    ax.set_ylabel("NeuN / section's ML")
    ax.set_xlabel("position in the layer (EGL, ML scaled to their thickness)")
    ax.set_title("A  NeuN through the layers", loc="left", fontweight="bold", pad=11)
    ax.legend(loc="upper left", fontsize=5.3, handlelength=1.8, frameon=False)
    for spec, col, yl, t in [(gs[0, 2], "NeuN_oEGL_rel_ML", "NeuN, outer EGL / ML", "B  Outer EGL"),
                             (gs[0, 3], "NeuN_iEGL_rel_ML", "NeuN, inner EGL / ML", "C  Inner EGL"),
                             (gs[1, 0], "NeuN_IGL_rel_ML", "NeuN, IGL / ML", "D  IGL"),
                             (gs[1, 1], "EGL_thick_tm_um", "EGL thickness (µm)", "E  EGL"),
                             (gs[1, 2], "ML_thick_tm_um", "ML thickness (µm)", "F  ML"),
                             (gs[1, 3], "IGL_area_per_mm", "IGL area / surface (µm)", "G  IGL")]:
        ax = fig.add_subplot(spec)
        r = S.group_dots(ax, df, col, ylabel=yl, title=t)
        stats_.append(dict(measure=col, **r))
        if col.endswith("rel_ML"):
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.2f}"))
    S.legend_groups(fig)
    fig.text(0.5, 0.004,
             "All 25 sections (4 WT, 7 cKO mice; 2017 litter 10x, 2018 litter 20x). A-D: NeuN intensity relative to the same section's ML, on the columns that run\n"
             "from the EGL into the IGL; A: mean ± SEM over mice. E, F: 10 % trimmed mean thickness over those columns; G: IGL area divided by surface length.\n"
             "p: cKO − WT on mouse means with litter as a factor.",
             ha="center", va="bottom", fontsize=5.6, color=S.INK2)
    return fig, pd.DataFrame(stats_)


def crawford_howell(case, ref):
    """one case (the WT mouse) against a small reference sample (the cKO mice): t, df, two-sided p."""
    ref = np.asarray(ref, float)
    n = len(ref)
    t = (case - ref.mean()) / (ref.std(ddof=1) * np.sqrt((n + 1) / n))
    return float(t), n - 1, float(2 * stats.t.sf(abs(t), n - 1))


def crop_table():
    """the earlier analysis's per-crop values (make_neun_figure.R definitions): NeuN+ share of ML nuclei; over NeuN+
    nuclei the mean eccentricity, the share elongated (> 0.85) and the share within 30 deg of radial."""
    B = pd.read_csv(BATCH)
    B["section"] = B.image_name.str.extract(r"_(s\d_\d)_")[0]
    B["animal"] = "2018-" + B.section.str[-1]
    B["genotype"] = np.where(B.genotype == "WT", "WT", "cKO")
    rows = []
    for (im, sec, a, g), d in B.groupby(["image_name", "section", "animal", "genotype"]):
        p = d[d.neun_positive]
        rows.append(dict(unit=im, section=sec, animal=a, genotype=g, neun_frac=d.neun_positive.mean(), ecc=p.eccentricity.mean(),
                         elong_frac=(p.eccentricity > ECC).mean(), radial30=(p.abs_theta_deg < RADIAL).mean(), n=len(d), n_pos=len(p)))
    return pd.DataFrame(rows)


def mouse_dots(ax, d, col, ylabel, title, unit_word):
    """the 2018 litter per mouse: small marks = crops or sections, large = the mouse's mean; WT = one mouse.
    Returns the Crawford-Howell test of the WT mouse against the cKO mice."""
    rng = np.random.default_rng(3)
    am = d.groupby(["animal", "genotype"], as_index=False)[col].mean()
    for gi, g in enumerate(("WT", "cKO")):
        mice = sorted(am[am.genotype == g].animal)
        offs = [0.0] if len(mice) == 1 else np.linspace(-0.27, 0.27, len(mice))
        for o, a in zip(offs, mice):
            v = d[d.animal == a][col].to_numpy(float)
            ax.scatter(gi + o + rng.uniform(-0.035, 0.035, len(v)), v, s=7, marker="^", facecolor="none", edgecolor=S.COL[g], lw=0.55, alpha=0.6, zorder=3)
            ax.scatter([gi + o], [v.mean()], s=30, marker="^", facecolor="white", edgecolor=S.COL[g], lw=1.1, zorder=4)
            ax.text(gi + o, 0.0, a.split("-")[1], transform=ax.get_xaxis_transform(), fontsize=5, color=S.MUTED, ha="center", va="bottom")
        if g == "cKO":
            mu = am[am.genotype == g][col]
            ax.plot([gi - 0.36, gi + 0.36], [mu.mean()] * 2, color=S.INK, lw=1.0, zorder=5)
            ax.plot([gi] * 2, [mu.mean() - mu.std(ddof=1) / np.sqrt(len(mu)), mu.mean() + mu.std(ddof=1) / np.sqrt(len(mu))], color=S.INK, lw=0.8, zorder=5)
    ax.set_xticks([0, 1], ["WT\n1 mouse", "cKO\n4 mice"])
    ax.set_xlim(-0.55, 1.55)
    ax.tick_params(axis="x", length=0)
    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="left", fontweight="bold")
    y0, y1 = ax.get_ylim()
    ax.set_ylim(y0 - 0.1 * (y1 - y0), y1 + 0.12 * (y1 - y0))
    wt = am[am.genotype == "WT"][col].iloc[0]
    t, df_, p = crawford_howell(wt, am[am.genotype == "cKO"][col])
    ax.text(0.5, 0.985, f"p = {p:.2g}", transform=ax.transAxes, ha="center", va="top", fontsize=6, color=S.INK2)
    return dict(measure=col, wt=wt, cko_mean=float(am[am.genotype == "cKO"][col].mean()),
                cko_min=float(am[am.genotype == "cKO"][col].min()), cko_max=float(am[am.genotype == "cKO"][col].max()), t=t, df=df_, p=p)


def fig_nuclei_20x():
    crops = crop_table()
    sec = pd.read_csv(Q / "ml_nuclei_per_section.csv")
    sec = sec[sec.imaging == "20x"].copy()
    fig = plt.figure(figsize=(7.1, 4.75))
    gs = fig.add_gridspec(2, 4, hspace=0.95, wspace=0.62, left=0.075, right=0.985, top=0.9, bottom=0.18)
    panels = [("neun_frac", "NeuN+ share of ML nuclei", "NeuN+"), ("ecc", "eccentricity, NeuN+", "Nucleus shape"),
              ("elong_frac", "share elongated (> 0.85)", "Elongated"), ("radial30", "share within 30° of radial", "Radial")]
    rows = []
    for i, (d, unit, src) in enumerate(((crops, "crops", "straight crops (Cellpose)"), (sec, "sections", "whole sections (pipeline)"))):
        for j, (col, yl, t) in enumerate(panels):
            ax = fig.add_subplot(gs[i, j])
            r = mouse_dots(ax, d, col, yl, f"{'ABCDEFGH'[4 * i + j]}  {t}", unit)
            rows.append(dict(source=src, **r))
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.2f}"))
        n_w, n_k = (d.genotype == "WT").sum(), (d.genotype == "cKO").sum()
        fig.text(0.075, [0.955, 0.505][i], f"{'Straight lobule crops of the earlier analysis' if i == 0 else 'Whole 20x sections, automated pipeline'} ({n_w} WT, {n_k} cKO {unit})",
                 fontsize=7, fontweight="bold", color=S.INK, ha="left", va="center")
    fig.text(0.5, 0.004,
             "2018 litter only (20x, 0.51 µm/px): nuclear shape cannot be measured on the 10x images. Small triangles: crops (A-D) or sections (E-H); large: the mouse's mean;\n"
             "bar: mean ± SEM of the 4 cKO mice; numbers under the marks: slide position (mouse). B-D, F-H over NeuN+ nuclei; radial = long axis within 30° of the line\n"
             "perpendicular to the surface (A-D) or to the IGL (E-H). Nuclei: Cellpose-SAM on DAPI, cut to the DAPI outline. p: Crawford & Howell test of the one WT mouse\n"
             "against the 4 cKO mice (3 df).",
             ha="center", va="bottom", fontsize=5.6, color=S.INK2)
    return fig, pd.DataFrame(rows)


def main(what=("layers", "nuclei", "images")):
    S.FIG.mkdir(parents=True, exist_ok=True)
    pd.set_option("display.width", 200)
    if "layers" in what:
        fig, st = fig_layers()
        S.save(fig, "R5b_neun_layers")
        st.to_csv(S.FIG / "R5b_stats.csv", index=False)
        print(st.drop(columns=[c for c in ("t", "df") if c in st]).round(4).to_string(index=False))
    if "nuclei" in what:
        fig, st = fig_nuclei_20x()
        S.save(fig, "R5c_ml_nuclei_20x")
        st.to_csv(S.FIG / "R5c_stats.csv", index=False)
        print(st.round(4).to_string(index=False))
    if "images" in what:
        fig = fig_images()
        fig.savefig(S.FIG / "R5a_neun_images_600dpi.pdf", dpi=600)
        S.save(fig, "R5a_neun_images", dpi=300)


if __name__ == "__main__":
    main(tuple(sys.argv[1:]) or ("layers", "nuclei", "images"))
