"""
Figures for the H3K27me3 depth profile on the flattened H3K27me3 slides (2026-11-29; the user: "make the figures for the
H3K27me3 depth profile"). Style and layout check from figstyle (WT blue, cKO orange; Arial 7 pt).

Data: h3k27_flatten best/ (per section the layer set with less error left; positions 1-5, one section per mouse,
3 WT, the others Ezh2 cKO). H3K27me3 per nucleus = DAPI maximum, 2.5 um disk minus a floor, H3K27me3 / DAPI, divided by
the median of the section's white-matter nuclei, so 1 = the white-matter level; drawn on a log2 axis. Nuclei with a DAPI
or H3K27me3 pixel at the camera's maximum (4095) are left out (DAPI is clipped on 14-91 % of the EGL nuclei: positions 4
and 5 most); every nucleus, and H3K27me3 without DAPI, are in H1s and give the same WT-cKO direction. Relative depth:
each strip column's own EGL bottom, IGL top and IGL bottom (0-1 EGL, 1-2 ML, 2-3 IGL, 3-4 the first 100 um below).

H1  A raw crops of straight stretches (DAPI, H3K27me3), WT and cKO, with the layer boundaries; B median by depth,
    each mouse; C per layer, each mouse; D EGL nuclei, distribution per mouse.
H1s A clipped DAPI by layer; B every nucleus; C H3K27me3 alone; D by depth in um; E the two layer sets (DAPI + NeuN
    against DAPI alone); F IGL nuclei, distribution per mouse.

    python3 scripts/h3k27_figures.py      # -> figures/h3k27/H1_depth_profile.*, H1s_depth_checks.*, h3k27_bands.csv
"""
import json
import os
import sys
from pathlib import Path

os.environ.setdefault("H3_LAYERS", "best")
sys.path.insert(0, str(Path(__file__).parent))
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402

import figstyle as S  # noqa: E402
import h3k27_flatten as HF  # noqa: E402

S.FIG = S.ROOT / "figures/h3k27"
BASE = S.ROOT / "outputs/h3k27_flatten"
STEP = HF.STEP
BANDS = [("egl_outer", "outer\nEGL"), ("egl_inner", "inner\nEGL"), ("ml", "ML"), ("igl", "IGL")]
MODE = os.environ.get("H3_MEASURE", "unclipped")   # h3k27_flatten.profile: DAPI is clipped on 14-91 % of EGL nuclei
EX_WT, EX_KO = "h3_pos3", "h3_pos4"           # example strips: the WT, and the cKO nearest the cKO median in the EGL
CROP_W = 420                                  # um of line in each example crop


def load(src="best", mode=None):
    """the strip profiles of a flattened set for one measure (h3k27_flatten.profile: "all", "unclipped", "h3_alone")."""
    mode = mode or MODE
    raw = json.loads((BASE / src / "profile.json").read_text())
    prof = {k: (p if mode == "all" else dict(p[mode], pos=p["pos"], genotype=p["genotype"])) for k, p in raw.items()}
    fs = pd.read_csv(BASE / src / "summary.csv").set_index("id")
    return prof, fs


def nuclei(id_, src="best", mode=None, clipped=False):
    """the nuclei on the strip's usable columns: relative depth u, depth d (um), log ratio vs white matter (the measure
    of h3k27_flatten.profile's mode); with clipped=True also whether the nucleus has a DAPI pixel at the camera's
    maximum (every nucleus, mode ignored)."""
    mode = mode or MODE
    Z = np.load(BASE / src / f"{id_}.npz")
    eb, ft, fb, good = HF.depth(Z)
    pk = Z["pk"]
    use = good[pk[:, 0]] & Z["pk_good"]
    v = Z["pk_h3"]
    if clipped:
        i, k = pk[use, 0], pk[use, 1]
        d, u = HF.rel_depth(k, eb[i], ft[i], fb[i])
        return u, d, Z["pk_satd"][use]
    if mode == "unclipped":
        use, v = use & ~Z["pk_satd"] & ~Z["pk_sath"], Z["pk_h3u"]
    elif mode == "h3_alone":
        use, v = use & ~Z["pk_sath"], Z["pk_h3a"]
    i, k = pk[use, 0], pk[use, 1]
    d, u = HF.rel_depth(k, eb[i], ft[i], fb[i])
    return u, d, v[use]


def fold_axis(ax, lo=0.25, hi=2.0, which="y"):
    t = [v for v in (0.125, 0.25, 0.5, 1, 2, 4) if lo * 0.999 <= v <= hi * 1.001]
    lab = {0.125: "⅛", 0.25: "¼", 0.5: "½", 1: "1", 2: "2", 4: "4"}
    if which == "y":
        ax.set_yscale("log", base=2)
        ax.set_ylim(lo, hi)
        ax.set_yticks(t, [lab[v] for v in t])
        ax.yaxis.set_minor_locator(plt.NullLocator())
    else:
        ax.set_xscale("log", base=2)
        ax.set_xlim(lo, hi)
        ax.set_xticks(t, [lab[v] for v in t])
        ax.xaxis.set_minor_locator(plt.NullLocator())


def layer_guides(ax, top_labels=True):
    for v in (1, 2, 3):
        ax.axvline(v, color=S.MUTED, lw=0.6, ls=(0, (2, 2)), zorder=0)
    ax.axvline(0.5, color=S.GRID, lw=0.6, ls=(0, (1, 2)), zorder=0)
    if top_labels:
        for v, nm in ((0.5, "EGL"), (1.5, "ML"), (2.5, "IGL"), (3.5, "WM")):
            ax.text(v, 1.01, nm, transform=ax.get_xaxis_transform(), ha="center", va="bottom", fontsize=6, color=S.INK2)
    ax.set_xlim(0, 4)
    ax.set_xticks([0, 1, 2, 3, 4])


def series(prof, key):
    """{id: (genotype, array)} with None -> nan."""
    return {k: (p["genotype"], np.array([np.nan if v is None else v for v in p[key]], float)) for k, p in sorted(prof.items(), key=lambda kv: (kv[1]["genotype"] != "WT", kv[1]["pos"]))}


def draw_profiles(ax, x, S_, fold=True):
    for id_, (g, v) in S_.items():
        y = np.exp(v) if fold else v
        ax.plot(x, y, color=S.COL[g], lw=1.6 if g == "WT" else 0.9, alpha=1 if g == "WT" else 0.85, zorder=3 if g == "WT" else 2)


def legend_mice(ax, loc="lower right", n_ko=4, **kw):
    h = [Line2D([], [], color=S.WT, lw=1.6, label="WT (1 mouse)"), Line2D([], [], color=S.CKO, lw=0.9, label=f"cKO ({n_ko} mice)")]
    ax.legend(handles=h, loc=loc, handlelength=1.6, **kw)


# ------------------------------------------------------------------------------------------------------ example crops
def straight(Z, n):
    """the straightest stretch of n points of the line with usable columns (>= 95 %) and layer boundaries near the
    section's medians: the start index, and the sag (um) of the line off its chord."""
    eb, ft, fb, good = HF.depth(Z)
    Q = Z["Q"].astype(np.float64)
    med = [np.nanmedian(x[good]) for x in (eb, ft, fb)]
    dev = sum(np.abs(np.nan_to_num(x, nan=1e3) - m) for x, m in zip((eb, ft, fb), med))
    best, arg = np.inf, None
    for a in range(0, len(Q) - n, 5):
        if good[a:a + n].mean() < 0.95:
            continue
        c = Q[a + n - 1] - Q[a]
        if np.linalg.norm(c) * HF.GRID < 0.85 * n * 1.87:
            continue
        t = c / np.linalg.norm(c)
        sag = np.ptp((Q[a:a + n] - Q[a]) @ np.array([-t[1], t[0]])) * HF.GRID
        sc = sag + 0.5 * dev[a:a + n].mean()
        if sc < best:
            best, arg, sg = sc, a, sag
    return arg, sg


def rigid_crop(id_, width_um=CROP_W, depth_um=(-12, 300), res_um=0.5):
    """the raw DAPI and H3K27me3 on a rigid grid (no flattening): x along the chord of the straightest stretch of the
    line (straight()), y inward from it, surface at the top; the walked layer labels on the same grid. H3K27me3 white
    point = the 99th percentile of the raw H3K27me3 over the section's white matter (the layers' WM), DAPI = the
    99.5th percentile over the section's tissue; black = the 1st percentile over the section's tissue."""
    import h3k27_layers as HL
    from scipy import ndimage as ndi
    Z = np.load(BASE / "best" / f"{id_}.npz")
    G = HF.GRID
    n = int(width_um / 1.87)
    a, sag = straight(Z, n)
    Q = Z["Q"][a:a + n].astype(np.float64)
    c = Q[-1] - Q[0]
    t = c / np.linalg.norm(c)
    nrm = np.array([-t[1], t[0]])
    if (Z["n"][a:a + n] @ nrm).mean() < 0:
        nrm = -nrm
    off = np.median((Q - Q[0]) @ nrm)                     # chord onto the line's median height
    L = np.linalg.norm(c) * G
    u = np.arange(0, min(L, width_um), res_um)
    v = np.arange(depth_um[0], depth_um[1], res_um)
    P = Q[0][None, None, :] + (u[None, :, None] / G) * t + (v[:, None, None] / G + off) * nrm
    g = Z["g"]
    lab = ndi.map_coordinates(g, P.reshape(-1, 2).T, order=0, mode="constant").reshape(P.shape[:2])
    sy, sx = Z["scale"]
    raw = HL.load(HF.meta(id_))
    pts = np.stack([P[..., 0].ravel() * sy, P[..., 1].ravel() * sx])
    img = {k: ndi.map_coordinates(raw[pg].astype(np.float32), pts, order=1, mode="constant").reshape(P.shape[:2]) for k, pg in (("dapi", 2), ("h3", 0))}
    yy = np.clip(np.round(np.arange(0, raw.shape[1], 2) / sy).astype(int), 0, g.shape[0] - 1)
    xx = np.clip(np.round(np.arange(0, raw.shape[2], 2) / sx).astype(int), 0, g.shape[1] - 1)
    gs_ = g[np.ix_(yy, xx)]
    wm, tis = gs_ == 5, gs_ >= 2
    lo = dict(h3=float(np.percentile(raw[0, ::2, ::2][tis], 1)), dapi=float(np.percentile(raw[2, ::2, ::2][tis], 1)))
    hi = dict(h3=float(np.percentile(raw[0, ::2, ::2][wm], 99)), dapi=float(np.percentile(raw[2, ::2, ::2][tis], 99.5)))
    print(id_, f"crop at {a * STEP:.0f} um along the line, sag {sag:.0f} um, chord {L:.0f} um", flush=True)
    return img, lab, lo, hi, (u, v)


def crop_panel(fig, gs, ids):
    """one row: for each mouse DAPI then H3K27me3, raw (not flattened), with the layer boundaries the strips use."""
    from scipy import ndimage as ndi
    sub = gs.subgridspec(1, 2 * len(ids), wspace=0.05)
    axes = []
    for r, (id_, title) in enumerate(ids):
        img, lab, lo, hi, (u, v) = rigid_crop(id_)
        labs = ndi.median_filter(lab, 9)
        ext = (u[0], u[-1], v[-1], v[0])
        for c, (k, nm) in enumerate((("dapi", "DAPI"), ("h3", "H3K27me3"))):
            ax = fig.add_subplot(sub[0, 2 * r + c])
            ax.imshow(np.clip((img[k] - lo[k]) / max(hi[k] - lo[k], 1e-6), 0, 1), cmap="gray", vmin=0, vmax=1, extent=ext,
                      aspect="equal", interpolation="antialiased")
            ax.contour(u, v, labs, levels=[2.5, 3.5, 4.5], colors="white", linewidths=0.5, linestyles=[(0, (2, 2))], alpha=0.8)
            ax.set_xlim(u[0], u[-1])
            ax.set_ylim(v[-1], v[0])
            ax.set_xticks([])
            ax.set_yticks([])
            ax.grid(False)
            for s_ in ax.spines.values():
                s_.set_visible(False)
            ax.set_title(f"{title} · {nm}", fontsize=6.3, color=S.COL["WT" if title.startswith("WT") else "cKO"], pad=2)
            if r == 0 and c == 0:
                mid = labs[:, labs.shape[1] // 3: 2 * labs.shape[1] // 3]
                for code, nm2 in ((2, "EGL"), (3, "ML"), (4, "IGL"), (5, "WM")):
                    rows = np.flatnonzero((mid == code).mean(1) > 0.5)
                    if len(rows):
                        ax.text(u[0] - 6, v[int(np.median(rows))], nm2, ha="right", va="center", fontsize=5.5, color=S.INK2)
            if r == len(ids) - 1 and c == 1:
                ax.plot([u[-1] - 110, u[-1] - 10], [v[-1] - 14] * 2, color="white", lw=1.2, solid_capstyle="butt")
                ax.text(u[-1] - 60, v[-1] - 20, "100 µm", ha="center", va="bottom", fontsize=5.5, color="white")
            axes.append(ax)
    return axes


# ------------------------------------------------------------------------------------------------------ panels
def dots(ax, vals, fold=True, ylabel=None):
    """per layer band: the WT mouse and the cKO mice side by side; bar = the cKO mice's mean (geometric when fold).
    vals: {id: (genotype, [value per band])} (log values when fold)."""
    rng = np.random.default_rng(2)
    for j in range(len(BANDS)):
        for g, off in (("WT", -0.17), ("cKO", 0.17)):
            v = np.array([x[j] for g_, x in vals.values() if g_ == g], float)
            y = np.exp(v) if fold else v
            ax.scatter(j + off + rng.uniform(-0.04, 0.04, len(y)), y, s=22, color=S.COL[g], edgecolor="white", linewidth=0.7, zorder=4)
            if len(y) > 1:
                mu = np.exp(np.nanmean(v)) if fold else np.nanmean(v)
                ax.plot([j + off - 0.13, j + off + 0.13], [mu, mu], color=S.INK, lw=0.9, zorder=5)
    ax.set_xticks(range(len(BANDS)), [nm for _, nm in BANDS])
    ax.set_xlim(-0.55, len(BANDS) - 0.45)
    ax.tick_params(axis="x", length=0)
    if ylabel:
        ax.set_ylabel(ylabel)


def band_meds(prof):
    return {k: (p["genotype"], [p["layers"][b]["med"] for b, _ in BANDS]) for k, p in prof.items()}


def clipped_share(id_):
    u, d, c = nuclei(id_, clipped=True)
    bands = [u < 0.5, (u >= 0.5) & (u < 1), (u >= 1) & (u < 2), (u >= 2) & (u < 3)]
    return [float(c[m].mean()) * 100 for m in bands]


def dist(ax, prof, band, src="best", xlabel="H3K27me3/DAPI per nucleus\n(× white-matter level)"):
    bins = np.linspace(np.log(1 / 8), np.log(4), 45)
    cen = np.exp((bins[:-1] + bins[1:]) / 2)
    for id_, p in sorted(prof.items(), key=lambda kv: (kv[1]["genotype"] != "WT", kv[1]["pos"])):
        u, d, v = nuclei(id_, src)
        m = (u < 1) if band == "egl" else ((u >= 2) & (u < 3))
        h, _ = np.histogram(v[m], bins=bins)
        h = h / max(h.sum(), 1) / np.diff(bins / np.log(2))         # density per log2 unit
        g = p["genotype"]
        ax.plot(cen, h, color=S.COL[g], lw=1.6 if g == "WT" else 0.9, alpha=1 if g == "WT" else 0.85, zorder=3 if g == "WT" else 2)
    fold_axis(ax, 1 / 8, 4, which="x")
    ax.axvline(1, color=S.INK2, lw=0.6, zorder=1)
    ax.set_ylim(0, None)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("nuclei (density per log2 unit)")


YL = "H3K27me3/DAPI, median\n(× white-matter level)"


# ------------------------------------------------------------------------------------------------------ figures
def fig_main(prof):
    fig = plt.figure(figsize=(7.1, 4.75))
    gs = fig.add_gridspec(2, 3, height_ratios=[0.78, 1], hspace=0.55, wspace=0.42, left=0.08, right=0.985, top=0.94, bottom=0.16)
    cax = crop_panel(fig, gs[0, :], [(EX_WT, "WT, position 3"), (EX_KO, "cKO, position 4")])
    cax[0].text(-0.2, 1.16, "A", transform=cax[0].transAxes, fontsize=7.5, fontweight="bold", va="bottom")
    cax[0].text(-0.2 + 0.11, 1.16, f"Sections (raw, not flattened): {CROP_W} µm of surface, surface at the top; dashed: the layer boundaries",
                transform=cax[0].transAxes, fontsize=7, va="bottom")
    x = np.array([round(0.05 + 0.1 * i, 2) for i in range(40)])
    ax = fig.add_subplot(gs[1, 0])
    draw_profiles(ax, x, series(prof, "med_u"))
    fold_axis(ax, 0.18, 2.6)
    ax.axhline(1, color=S.INK2, lw=0.6, zorder=1)
    layer_guides(ax)
    ax.set_xlabel("relative depth\n(each column's own layer boundaries)")
    ax.set_ylabel(YL)
    ax.set_title("B  By depth", loc="left", fontweight="bold", pad=12)
    ax = fig.add_subplot(gs[1, 1])
    dots(ax, band_meds(prof), ylabel=YL)
    fold_axis(ax, 0.18, 2.6)
    ax.axhline(1, color=S.INK2, lw=0.6, zorder=1)
    ax.set_title("C  By layer, each mouse", loc="left", fontweight="bold", pad=12)
    ax = fig.add_subplot(gs[1, 2])
    dist(ax, prof, "egl")
    ax.set_title("D  EGL nuclei", loc="left", fontweight="bold", pad=12)
    legend_mice(ax, loc="upper right")
    fig.text(0.5, 0.005, "One section per mouse (positions 1–5; 3 WT). H3K27me3/DAPI per nucleus divided by the median of the section's "
             "white-matter nuclei; nuclei with a DAPI or H3K27me3\npixel at the camera's maximum are left out (Fig. H1s). "
             "C: bar = geometric mean of the cKO mice.", ha="center", va="bottom", fontsize=5.8, color=S.INK2)
    return fig


def fig_supp(prof):
    pa, _ = load("neun")
    pb, _ = load("dapi")
    p_all, _ = load("best", "all")
    p_h3, _ = load("best", "h3_alone")
    fig, axs = plt.subplots(2, 3, figsize=(7.1, 4.9))
    ax = axs[0, 0]
    dots(ax, {k: (p["genotype"], clipped_share(k)) for k, p in prof.items()}, fold=False, ylabel="nuclei with a DAPI pixel\nat the camera's maximum (%)")
    ax.set_ylim(0, 100)
    ax.set_title("A  Clipped DAPI", loc="left", fontweight="bold", pad=12)
    ax = axs[0, 1]
    dots(ax, band_meds(p_all), ylabel=YL)
    fold_axis(ax, 0.18, 2.6)
    ax.axhline(1, color=S.INK2, lw=0.6, zorder=1)
    ax.set_title("B  H3K27me3/DAPI, all nuclei", loc="left", fontweight="bold", pad=12)
    ax = axs[0, 2]
    dots(ax, band_meds(p_h3), ylabel="H3K27me3 alone, median\n(× white-matter level)")
    fold_axis(ax, 0.18, 2.6)
    ax.axhline(1, color=S.INK2, lw=0.6, zorder=1)
    ax.set_title("C  H3K27me3 alone, no DAPI", loc="left", fontweight="bold", pad=12)
    ax = axs[1, 0]
    xd = np.array([5 + 10 * i for i in range(30)])
    draw_profiles(ax, xd, series(prof, "med_d"))
    fold_axis(ax, 0.18, 2.6)
    ax.axhline(1, color=S.INK2, lw=0.6, zorder=1)
    ax.set_xlim(0, 300)
    ax.set_xlabel("depth below the surface (µm)")
    ax.set_ylabel(YL)
    ax.set_title("D  By depth in µm", loc="left", fontweight="bold", pad=12)
    legend_mice(ax, loc="upper right")
    ax = axs[1, 1]
    mk = dict(egl_outer="o", egl_inner="s", ml="D", igl="^")
    for id_ in sorted(pa):
        g = pa[id_]["genotype"]
        for b_, _ in BANDS:
            ax.scatter(np.exp(pb[id_]["layers"][b_]["med"]), np.exp(pa[id_]["layers"][b_]["med"]), s=20, marker=mk[b_], color=S.COL[g],
                       edgecolor="white", linewidth=0.6, zorder=4)
    fold_axis(ax, 0.25, 2, "x")
    fold_axis(ax, 0.25, 2, "y")
    ax.plot([0.25, 2], [0.25, 2], color=S.MUTED, lw=0.6, zorder=1)
    ax.set_xlabel("layers from DAPI alone")
    ax.set_ylabel("layers from DAPI + NeuN")
    ax.set_title("E  The two layer sets", loc="left", fontweight="bold", pad=12)
    h = [Line2D([], [], marker=mk[b_], ls="", color=S.MUTED, markeredgecolor="white", markersize=4.5, label=nm.replace("\n", " ")) for b_, nm in BANDS]
    ax.legend(handles=h, loc="upper left", ncol=1, handletextpad=0.2)
    ax.grid(True, axis="both")
    ax = axs[1, 2]
    dist(ax, prof, "igl")
    ax.set_title("F  IGL nuclei", loc="left", fontweight="bold", pad=12)
    legend_mice(ax, loc="upper left")
    fig.text(0.5, 0.005, "Same sections as Fig. H1. A: share of the nuclei on the strips with a DAPI pixel at 4095 (12 bit) in the 2.5 µm disk. "
             "B, C: the measure with every nucleus, and H3K27me3 without DAPI\n(nuclei with clipped H3K27me3 left out). "
             "D–F: the measure of Fig. H1. E: band medians (× white-matter level) on the strips flattened from each layer set.",
             ha="center", va="bottom", fontsize=5.8, color=S.INK2)
    fig.subplots_adjust(left=0.085, right=0.985, top=0.93, bottom=0.15, wspace=0.42, hspace=0.62)
    return fig


def table(fs):
    """per mouse and layer band: the three measures (× white-matter level), nuclei counted and the clipped-DAPI share."""
    P = {m: load("best", m)[0] for m in ("unclipped", "all", "h3_alone")}
    rows = []
    for id_, p in sorted(P["unclipped"].items(), key=lambda kv: kv[1]["pos"]):
        r = dict(section=id_, position=p["pos"], genotype=p["genotype"], layers=fs.loc[id_, "layers"],
                 egl_um=p["egl_um"], ml_um=p["ml_um"], igl_um=p["igl_um"])
        cs = clipped_share(id_)
        for j, (b, _) in enumerate(BANDS + [("below", "")]):
            for m, q in P.items():
                L = q[id_]["layers"][b]
                r[f"{b}_{m}"] = round(float(np.exp(L["med"])), 3)
                r[f"{b}_{m}_n"] = L["n"]
            if j < len(BANDS):
                r[f"{b}_dapi_clipped_pct"] = round(cs[j], 1)
        rows.append(r)
    df = pd.DataFrame(rows)
    S.FIG.mkdir(parents=True, exist_ok=True)
    df.to_csv(S.FIG / "h3k27_bands.csv", index=False)
    return df


def main():
    prof, fs = load("best")
    df = table(fs)
    cols = [f"{b}_{m}" for b, _ in BANDS for m in ("unclipped", "all", "h3_alone")]
    print(df[["section", "genotype"] + cols].to_string(index=False))
    S.save(fig_main(prof), "H1_depth_profile")
    S.save(fig_supp(prof), "H1s_depth_checks")


if __name__ == "__main__":
    main()
