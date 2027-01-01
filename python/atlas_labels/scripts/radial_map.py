"""
How radial the NeuN+ molecular-layer nuclei are along the folia, at folium tips, straight walls and fissure bases
(2026-12-20, exploratory). 20x litter, the measured nuclei of the NeuN figure (core ML, NeuN+, radial field defined).

    python3 scripts/radial_map.py     # -> figures/neun/radial_map.{pdf,png}, radial_map_all.{pdf,png},
                                      #    outputs/pipeline/quant/radial_map_bins.csv

Radial nucleus: elongated (eccentricity >= 0.85) with its long axis within 30 deg of the local radial direction (the
Laplace field line across the ML), i.e. the green class of the figure's overviews. Map value: the share of measured
nuclei that are radial, smoothed with a Gaussian of the distance *through the ML* (geodesic, sigma 50 um, cut at
150 um), so the two walls of a fissure do not mix. ML painted grey where the smoothing holds < 6 nuclei.

Layer shape: the curvature of the ML at the nucleus (ml_radial: divergence of the unit field, smoothed over 10 um;
< 0 at folium tips, > 0 at fissure bases), in 5 classes with the radii the windows use (150 um; straight > 400 um):
tip R < 150, tip 150-400, straight, base 150-400, base R < 150 um.
Per mouse: nuclei pooled over its sections; WT = 1 mouse (3 sections), cKO = 4 mice; p per class: Crawford & Howell.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import ml_radial as MR  # noqa: E402
import ml_nuclei_sections_figure as NS  # noqa: E402
from ml_radial import crawford_howell  # noqa: E402

plt = S.plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap  # noqa: E402

OUT = CP.ROOT / "figures/neun"
SIGMA, CUT, MIN_N = 50.0, 150.0, 6.0
ECC, RAD = 0.85, 30.0
EDGES = [-np.inf, -1000 / 150, -2.5, 2.5, 1000 / 150, np.inf]                    # curvature, 1/mm
BINS = ["tip\nR<150", "tip\n150–400", "straight\nR>400", "base\n150–400", "base\nR<150"]
GENO = {"WT": "WT", "cKO": "Ezh2 cKO"}
SHARE_CM = LinearSegmentedColormap.from_list("radial", ["#eef8ea", "#9fdc94", "#3fbf4a", "#1f7a28", "#0b3f12"])
CURV_CM = LinearSegmentedColormap.from_list("curv", ["#8c510a", "#d8b365", "#ececec", "#5ab4ac", "#01665e"])
VMAX = 0.6
plt.rcParams.update({"font.size": 7, "axes.titlesize": 8, "legend.fontsize": 6.5})


def nuclei(id_):
    T = pd.read_csv(MR.OUTR / f"{id_}.csv.gz")
    T = T[T.neun_positive & (T.d_igl_um >= 15) & (T.d_egl_um >= 8) & T.angle_lap_deg.notna()].copy()
    T["elong"] = T.eccentricity >= ECC
    T["radial"] = T.elong & (T.angle_lap_deg < RAD)
    T["kappa_mm"] = T.curv_per_um * 1000
    T["bin"] = pd.cut(T.kappa_mm, EDGES, labels=range(5)).astype(int)
    return T


def smooth_map(id_, F, T):
    """geodesic Gaussian smoothing through the solved ML: (share radial, nuclei held) per fine cell."""
    from skimage.graph import MCP_Geometric
    keep = F["keep"]
    kr, kc = MR.fine_per_px(id_)
    rr = np.clip(np.round(T.r.to_numpy() * kr).astype(int), 0, keep.shape[0] - 1)
    cc = np.clip(np.round(T.c.to_numpy() * kc).astype(int), 0, keep.shape[1] - 1)
    h = int(np.ceil(CUT / MR.FINE)) + 1
    W = np.zeros(keep.shape)
    Rs = np.zeros(keep.shape)
    for r, c, v in zip(rr, cc, T.radial.to_numpy().astype(float)):
        r0, r1, c0, c1 = max(r - h, 0), min(r + h + 1, keep.shape[0]), max(c - h, 0), min(c + h + 1, keep.shape[1])
        k = keep[r0:r1, c0:c1]
        if not k[r - r0, c - c0]:
            k = k.copy()
            k[r - r0, c - c0] = True
        cost = np.where(k, 1.0, np.inf)
        d, _ = MCP_Geometric(cost, fully_connected=True).find_costs([(r - r0, c - c0)], max_cumulative_cost=CUT / MR.FINE)
        d = d * MR.FINE
        w = np.where(np.isfinite(d) & (d <= CUT), np.exp(-d ** 2 / (2 * SIGMA ** 2)), 0.0)
        W[r0:r1, c0:c1] += w
        Rs[r0:r1, c0:c1] += w * v
    share = np.where(keep & (W >= MIN_N), Rs / np.maximum(W, 1e-9), np.nan)
    return share, W


def paint(ax, F, val, cmap, vmin, vmax, crop):
    L = F["L"]
    rgb = np.ones(L.shape + (3,))
    rgb[L > 0] = 0.90
    ml = F["keep"]
    rgb[ml] = 0.72
    ok = np.isfinite(val) & ml
    rgb[ok] = cmap(np.clip((val[ok] - vmin) / (vmax - vmin), 0, 1))[:, :3]
    r0, r1, c0, c1 = crop
    ax.imshow(rgb[r0:r1, c0:c1], interpolation="nearest")
    ax.set_xticks([])
    ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(False)
    bar = 500 / MR.FINE
    ax.plot([c1 - c0 - 20 - bar, c1 - c0 - 20], [r1 - r0 - 18] * 2, color=S.INK, lw=1.5, solid_capstyle="butt")


def tissue_crop(F, pad=20):
    ys, xs = np.nonzero(F["L"] > 0)
    return max(ys.min() - pad, 0), min(ys.max() + pad, F["L"].shape[0]), max(xs.min() - pad, 0), min(xs.max() + pad, F["L"].shape[1])


def per_mouse(N):
    rows = []
    for (a, g, b), d in N.groupby(["animal", "genotype", "bin"]):
        e = d[d.elong]
        rows.append(dict(animal=a, genotype=g, bin=b, n=len(d), radial=d.radial.mean(), elong=d.elong.mean(),
                         angle=e.angle_lap_deg.mean(), radial_of_elong=(e.angle_lap_deg < RAD).mean()))
    for (a, g), d in N.groupby(["animal", "genotype"]):
        e = d[d.elong]
        rows.append(dict(animal=a, genotype=g, bin=-1, n=len(d), radial=d.radial.mean(), elong=d.elong.mean(),
                         angle=e.angle_lap_deg.mean(), radial_of_elong=(e.angle_lap_deg < RAD).mean()))
    return pd.DataFrame(rows)


def bin_plot(ax, M, col, ylabel, title, ref=None):
    x = np.arange(5)
    ko = M[(M.genotype == "cKO") & (M.bin >= 0)].pivot(index="animal", columns="bin", values=col)
    wt = M[(M.genotype == "WT") & (M.bin >= 0)].set_index("bin")[col].reindex(x)
    for _, row in ko.iterrows():
        ax.plot(x, row.reindex(x).to_numpy(), color=S.COL["cKO"], lw=0.6, alpha=0.45)
    mu, se = ko.mean(0).reindex(x), ko.std(0, ddof=1).reindex(x) / np.sqrt(len(ko))
    ax.fill_between(x, mu - se, mu + se, color=S.COL["cKO"], alpha=0.18, lw=0)
    ax.plot(x, mu, color=S.COL["cKO"], lw=1.4, marker="o", ms=3, label=f"Ezh2 cKO ({len(ko)} mice; thin: each)")
    ax.plot(x, wt.to_numpy(), color=S.COL["WT"], lw=1.4, marker="o", ms=3, label="WT (1 mouse)")
    ps = []
    for b in x:
        t, p = crawford_howell(wt[b], ko[b].to_numpy())
        ps.append(p)
    y0, y1 = ax.get_ylim()
    for b, p in zip(x, ps):
        ax.text(b, y1 + 0.02 * (y1 - y0), "p " + (f"{p:.2f}" if p >= 0.01 else f"{p:.3f}"), ha="center", va="bottom", fontsize=5.5,
                color=S.INK2)
    ax.set_ylim(y0, y1 + 0.12 * (y1 - y0))
    if ref is not None:
        ax.axhline(ref, color=S.MUTED, lw=0.6, ls=(0, (2, 2)), zorder=0)
    ax.set_xticks(x, BINS, fontsize=6)
    ax.set_ylabel(ylabel)
    ax.set_title(title, loc="left", fontweight="bold", pad=12)
    S.despine(ax) if hasattr(S, "despine") else None
    return ps


def main():
    sec = NS.sections()
    maps, N = {}, []
    for id_ in sec:
        F = MR.section_field(id_)
        T = nuclei(id_)
        share, Wn = smooth_map(id_, F, T)
        maps[id_] = dict(F=dict(L=F["L"], keep=F["keep"], div=F["div"]), share=share, W=Wn, crop=tissue_crop(F),
                         g=str(T.genotype.iloc[0]), a=str(T.animal.iloc[0]))
        ok = np.isfinite(share)
        print(f"{id_} {T.genotype.iloc[0]:3s} {len(T):5d} nuclei, radial {T.radial.mean():.3f}; map covers "
              f"{ok.sum() / F['keep'].sum():.0%} of the ML; map share p5-p95 {np.nanpercentile(share, 5):.2f}-{np.nanpercentile(share, 95):.2f}",
              flush=True)
        N.append(T)
    N = pd.concat(N, ignore_index=True)
    M = per_mouse(N)
    M.to_csv(CP.OUT / "quant" / "radial_map_bins.csv", index=False)

    # ---- sheet 1: the figure pair + shape classes
    W_, H_ = 8.5, 9.4
    HM = 2.75                                     # map height, in
    fig = plt.figure(figsize=(W_, H_))
    ax_at = lambda x, y, w, h: fig.add_axes([x / W_, 1 - (y + h) / H_, w / W_, h / H_])
    pair = ("s3_3", "s3_5")
    um_in = max((maps[k]["crop"][1] - maps[k]["crop"][0]) * MR.FINE for k in pair) / HM
    x = 0.35
    for k in pair:
        r0, r1, c0, c1 = maps[k]["crop"]
        w, h = (c1 - c0) * MR.FINE / um_in, (r1 - r0) * MR.FINE / um_in
        ax = ax_at(x, 0.45, w, h)
        paint(ax, maps[k]["F"], maps[k]["share"], SHARE_CM, 0, VMAX, maps[k]["crop"])
        ax.set_title(f"{GENO[maps[k]['g']]} ({k}): share of radial nuclei", loc="left", fontweight="bold", fontsize=8)
        ax2 = ax_at(x, 0.45 + HM + 0.55, w * 0.62, h * 0.62)
        paint(ax2, maps[k]["F"], np.where(maps[k]["F"]["keep"], maps[k]["F"]["div"] * 1000, np.nan), CURV_CM, -12, 12, maps[k]["crop"])
        ax2.set_title(f"{k}: layer curvature", loc="left", fontweight="bold", fontsize=7.5)
        x += w + 0.25
    cax = ax_at(x - 0.05, 0.6, 0.1, 1.6)
    sm = plt.cm.ScalarMappable(cmap=SHARE_CM, norm=plt.Normalize(0, VMAX))
    cb = fig.colorbar(sm, cax=cax)
    cb.set_label("radial nuclei, share of NeuN+\n(geodesic σ 50 µm)", fontsize=6.5)
    cb.ax.tick_params(labelsize=6)
    cax2 = ax_at(x - 0.05, 0.45 + HM + 0.6, 0.1, 1.5)
    sm2 = plt.cm.ScalarMappable(cmap=CURV_CM, norm=plt.Normalize(-12, 12))
    cb2 = fig.colorbar(sm2, cax=cax2, ticks=[-12, -6.7, -2.5, 0, 2.5, 6.7, 12])
    cb2.set_label("curvature (1/mm)\n< 0 folium tip, > 0 fissure base", fontsize=6.5)
    cb2.ax.tick_params(labelsize=5.5)
    fig.text(0.35 / W_, 1 - (0.45 + HM + 0.06) / H_, "grey ML: < 6 nuclei within reach; light grey: other layers; bar 500 µm",
             fontsize=6, color=S.INK2, va="top")
    y3 = 0.45 + HM + 0.55 + HM * 0.62 + 0.75
    specs = [("radial", "share of measured nuclei", "Radial nuclei", None),
             ("elong", "share of measured nuclei", "Elongated nuclei", None),
             ("angle", "angle to radial (°)", "Angle of the elongated nuclei", 45)]
    allp = {}
    for i, (col, yl, t, ref) in enumerate(specs):
        ax = ax_at(0.75 + i * 2.6, y3, 1.95, 1.65)
        allp[col] = bin_plot(ax, M, col, yl, t, ref)
        ax.spines[["top", "right"]].set_visible(False)
        if i == 0:
            ax.legend(loc="lower left", frameon=False, fontsize=6, bbox_to_anchor=(0, -0.55))
    fig.text(0.75 / W_, 1 - (y3 + 1.65 + 0.32) / H_, "layer shape at the nucleus (radius in µm)", fontsize=6.5, color=S.INK2, va="top")
    fig.canvas.draw()
    probs = S.qa(fig)
    fig.savefig(OUT / "radial_map.pdf", dpi=400)
    fig.savefig(OUT / "radial_map.png", dpi=int(S.MAX_PX / H_))
    plt.close(fig)
    print("radial_map: layout problems:", len(probs))
    for p_ in probs:
        print("   ", p_)

    # ---- sheet 2: every 20x section, same colour scale, same um per inch
    W2, H2 = 8.5, 9.6
    fig = plt.figure(figsize=(W2, H2))
    um_in2 = max(max(m["crop"][1] - m["crop"][0], m["crop"][3] - m["crop"][2]) * MR.FINE for m in maps.values()) / 1.85
    for i, k in enumerate(sec):
        r, c = divmod(i, 4)
        m = maps[k]
        r0, r1, c0, c1 = m["crop"]
        w, h = (c1 - c0) * MR.FINE / um_in2, (r1 - r0) * MR.FINE / um_in2
        ax = fig.add_axes([(0.3 + c * 2.05) / W2, 1 - (0.4 + r * 2.3 + h) / H2, w / W2, h / H2])
        paint(ax, m["F"], m["share"], SHARE_CM, 0, VMAX, m["crop"])
        rad = N[N.section == k].radial.mean()
        ax.set_title(f"{k}  {m['g']} {m['a']}  ({rad:.0%} radial)", loc="left", fontsize=7, fontweight="bold",
                     color=S.COL[m["g"]])
    cax = fig.add_axes([(0.3 + 2 * 2.05 + 0.2) / W2, 1 - (0.4 + 3 * 2.3 + 1.4) / H2, 1.6 / W2, 0.1 / H2])
    cb = fig.colorbar(plt.cm.ScalarMappable(cmap=SHARE_CM, norm=plt.Normalize(0, VMAX)), cax=cax, orientation="horizontal")
    cb.set_label("radial nuclei, share of NeuN+ (geodesic σ 50 µm); bar 500 µm", fontsize=6.5)
    fig.canvas.draw()
    probs2 = S.qa(fig)
    fig.savefig(OUT / "radial_map_all.pdf", dpi=300)
    fig.savefig(OUT / "radial_map_all.png", dpi=int(S.MAX_PX / H2))
    plt.close(fig)
    print("radial_map_all: layout problems:", len(probs2))
    for p_ in probs2:
        print("   ", p_)

    pd.set_option("display.width", 200)
    tab = M.copy()
    tab["bin"] = tab.bin.map({-1: "all", **{i: b.replace("\n", " ") for i, b in enumerate(BINS)}})
    print(tab.round(3).to_string(index=False))
    for col, ps in allp.items():
        print(col, "Crawford-Howell p per class:", [round(p, 3) for p in ps])
    # within cKO: tip vs base (paired over mice), and both vs straight
    from scipy import stats
    ko = M[(M.genotype == "cKO") & (M.bin >= 0)].pivot(index="animal", columns="bin", values="radial")
    wt = M[(M.genotype == "WT") & (M.bin >= 0)].set_index("bin").radial
    print("cKO radial share, curved tip / straight / curved base (mean of mice):", ko[0].mean().round(3), ko[2].mean().round(3), ko[4].mean().round(3))
    print("WT  radial share, curved tip / straight / curved base:", round(wt[0], 3), round(wt[2], 3), round(wt[4], 3))
    print("cKO paired t, curved tip vs curved base: p %.3f; straight vs curved base: p %.3f" % (stats.ttest_rel(ko[0], ko[4]).pvalue,
                                                                                         stats.ttest_rel(ko[2], ko[4]).pvalue))
    # how much of the overall difference is where the nuclei sit: cKO class means weighted by the WT mouse's class mix
    nwt = N[N.genotype == "WT"].bin.value_counts(normalize=True).sort_index()
    nko = N[N.genotype == "cKO"].bin.value_counts(normalize=True).sort_index()
    allm = M[M.bin == -1].set_index("animal")
    raw = allm.loc[allm.genotype == "WT", "radial"].iloc[0] - allm.loc[allm.genotype == "cKO", "radial"].mean()
    adj = allm.loc[allm.genotype == "WT", "radial"].iloc[0] - float((ko.mean(0).sort_index() * nwt).sum())
    print("class mix WT", nwt.round(3).tolist(), "cKO", nko.round(3).tolist())
    print("WT - cKO radial share: raw %.3f; with cKO weighted to the WT class mix %.3f" % (raw, adj))
    # the WT mouse's own sections, tip vs base
    sw = N[N.genotype == "WT"].groupby(["section", "bin"]).radial.mean().unstack()
    print("WT sections radial share by class:\n", sw.round(3).to_string())


if __name__ == "__main__":
    main()
