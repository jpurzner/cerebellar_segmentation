"""
The NeuN+ row's lower edge at the scale of single cells (2026-12-29; the user: "yes, run the single-cell edge measure",
after junction_neun.py found the NeuN edge more uneven in the cKO in 12 um blocks and junction_row.py found no
difference in porosity / gaps / lacunarity of the row).

    python3 scripts/junction_edge_cell.py run       # 20x sections -> outputs/pipeline/junction/cell_sections.csv, cell_curves.npz
    python3 scripts/junction_edge_cell.py stats     # -> outputs/pipeline/junction/cell_stats.csv
    python3 scripts/junction_edge_cell.py figure    # -> figures/junction/junction_edge_cell.pdf|png|svg

1. The straightened 20x images of junction_row.py (every 0.5 um along the surface and in depth, columns used by
   junction_neun.py, reference = the DAPI edge's +-25 um running line), here from 16 um above to 16 um below the line,
   smoothed 0.75 um.
2. NeuN edge, per 0.5 um of surface: the deepest pixel of the NeuN+ region (NeuN >= 1.44 x local ML background, the
   nucleus cut-off) that is connected (4-neighbours) to the row core (4-8 um above the reference line), refined to the
   crossing of the cut-off between that pixel and the one below. So a NeuN+ cell stepping down out of the row moves the
   edge, an isolated NeuN+ nucleus further down in the ML does not, and gaps between nuclei inside the row do not stop it.
   No NeuN+ row core in the column -> no edge (a gap in the row). Edges at the window's bottom are counted (censored).
   DAPI edge (control): the same with DAPI over its local ML background and the pooled, genotype-blind DAPI cut-off of
   junction_row.py (same pore share as NeuN).
3. Roughness by scale: RMS difference of the edge depth between two points Delta apart along the surface (pairs inside
   one stretch, both with an edge), Delta = 0.5 to 100 um. 5 um ~ neighbouring granule cells (single-cell line-up);
   25-50 um ~ the band wavering. The difference at 1 um (sub-cell jitter, pixel noise included) is removed in quadrature
   ("beyond jitter"), which is conservative: it also removes any real sub-cell structure.
4. 20x only (2018 litter): the WT mouse against the four cKO mice by Crawford-Howell; each cKO section against the WT
   section of its own slide.
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import junction_row as R  # noqa: E402
from ml_radial import crawford_howell  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)
OUT = R.OUT
FIGD = R.FIGD
PX = CP.STEP / R.SUB                       # 0.5 um
DZ = np.arange(-16.0, 16.01, PX)
SMOOTH_UM = 0.75
CORE = (-8.0, -4.0)
LAGS_UM = np.r_[np.arange(0.5, 10.01, 0.5), np.arange(11, 30.01, 1.0), np.arange(32, 100.01, 4.0)]
REPORT = (2, 5, 10, 25, 50)
JITTER_UM = 1.0


def edges(img, level):
    """per column: depth (um, from the reference line) of the lower edge of the region >= level connected to the row core."""
    P = ndi.gaussian_filter(img, SMOOTH_UM / PX)
    M = P >= level
    core = (DZ >= CORE[0]) & (DZ < CORE[1])
    lab, n = ndi.label(M)
    keep = np.zeros(n + 1, bool)
    keep[np.unique(lab[core][M[core]])] = True
    keep[0] = False
    C = keep[lab]
    has = C.any(0)
    nz = len(DZ)
    deep = nz - 1 - np.argmax(C[::-1], 0)
    e = np.full(C.shape[1], np.nan)
    cols = np.flatnonzero(has)
    d = deep[cols]
    e[cols] = DZ[d]
    inner = d < nz - 1
    c2, d2 = cols[inner], d[inner]
    a, b = P[d2, c2], P[d2 + 1, c2]
    e[c2] = DZ[d2] + np.clip((a - level) / np.maximum(a - b, 1e-6), 0, 1) * PX
    return e, has & (deep == nz - 1)


def rms_by_lag(series, lags=LAGS_UM):
    """RMS difference of the edge between points lag apart, pooled over stretches; and the pair counts."""
    ss, nn = np.zeros(len(lags)), np.zeros(len(lags))
    for e in series:
        for i, L in enumerate(lags):
            k = int(round(L / PX))
            if k >= len(e):
                continue
            d = e[k:] - e[:-k]
            d = d[np.isfinite(d)]
            ss[i] += (d * d).sum()
            nn[i] += len(d)
    return np.sqrt(ss / np.maximum(nn, 1)), nn


def at(lags, v, L):
    return float(np.interp(L, lags, v))


def section(id_, tD):
    st = R.section_strips(id_, dz=DZ)
    eN, eD, cens, gap, n = [], [], 0, 0, 0
    for x in st:
        en, cn = edges(x["rel"], R.NEUN_THR)
        ed, _ = edges(x["dapi"], tD)
        x["eN"], x["eD"] = en, ed
        eN.append(en)
        eD.append(ed)
        cens += cn.sum()
        gap += np.isnan(en).sum()
        n += len(en)
    rN, nnN = rms_by_lag(eN)
    rD, _ = rms_by_lag(eD)
    rND, _ = rms_by_lag([a - b for a, b in zip(eN, eD)])
    r = dict(row_mm=round(n * PX / 1000, 2), neun_no_edge=gap / n, neun_censored=cens / n,
             neun_edge_vs_dapi_edge=float(np.nanmedian(np.concatenate(eN) - np.concatenate(eD))))
    for nm, v in (("neun", rN), ("dapi", rD), ("nd", rND)):
        j = at(LAGS_UM, v, JITTER_UM)
        r[f"{nm}_jitter"] = j
        for L in REPORT:
            raw = at(LAGS_UM, v, L)
            r[f"{nm}_rms{L}"] = raw
            r[f"{nm}_rms{L}_bj"] = float(np.sqrt(max(raw ** 2 - j ** 2, 0)))
    # single-cell share of the large-scale roughness (beyond jitter)
    r["neun_cell_share"] = r["neun_rms5_bj"] ** 2 / max(r["neun_rms50_bj"] ** 2, 1e-9)
    r["dapi_cell_share"] = r["dapi_rms5_bj"] ** 2 / max(r["dapi_rms50_bj"] ** 2, 1e-9)
    return r, dict(rN=rN, rD=rD, rND=rND), st


def ids20():
    return R.ids20()


def run():
    tD = float(pd.read_csv(OUT / "row_sections.csv").dapi_cut.iloc[0])
    rows, C = [], dict(LAGS=LAGS_UM, tD=tD)
    for id_ in ids20():
        s = CP.meta(id_)
        r, cv, _ = section(id_, tD)
        r.update(section=id_, animal=s["animal"], genotype=s["genotype"], imaging=s["imaging"])
        rows.append(r)
        for k, v in cv.items():
            C[f"{id_}_{k}"] = v
        print(f"{id_} {s['genotype']:3s} {r['row_mm']:5.1f} mm  no edge {r['neun_no_edge']:.3f} censored {r['neun_censored']:.3f}  "
              f"NeuN RMS 1/5/25/50 um {r['neun_jitter']:.2f}/{r['neun_rms5']:.2f}/{r['neun_rms25']:.2f}/{r['neun_rms50']:.2f}  "
              f"beyond jitter 5 um {r['neun_rms5_bj']:.2f}  DAPI 1/5/25 {r['dapi_jitter']:.2f}/{r['dapi_rms5']:.2f}/{r['dapi_rms25']:.2f} "
              f"(5 bj {r['dapi_rms5_bj']:.2f})  NeuN-DAPI 5 bj {r['nd_rms5_bj']:.2f}", flush=True)
    pd.DataFrame(rows).to_csv(OUT / "cell_sections.csv", index=False)
    np.savez_compressed(OUT / "cell_curves.npz", **C)


def stats():
    d = pd.read_csv(OUT / "cell_sections.csv")
    d["slide"] = d.section.str[1]
    cols = [c for c in d.columns if c not in ("section", "animal", "genotype", "imaging", "slide", "row_mm")]
    rows = []
    for c in cols:
        am = S.animal_means(d, c)
        w = am[am.genotype == "WT"][c].iloc[0]
        k = am[am.genotype == "cKO"][c]
        n_above = sum(int((g[g.genotype == "cKO"][c] > g[g.genotype == "WT"][c].iloc[0]).sum()) for _, g in d.groupby("slide"))
        rows.append(dict(measure=c, wt=w, cko_min=k.min(), cko_max=k.max(), cko_mean=k.mean(),
                         p_ch=crawford_howell(w, k.values)[1], same_slide_cko_above=f"{n_above}/{(d.genotype == 'cKO').sum()}"))
    o = pd.DataFrame(rows)
    o.to_csv(OUT / "cell_stats.csv", index=False)
    with pd.option_context("display.width", 200):
        print(o.round(4).to_string(index=False))
    return o


def pick(st, target, n=2, length_um=150.0):
    """stretches whose 5 um RMS is closest to the section's own (representative, not the best)."""
    L = int(length_um / PX)
    k = int(round(5 / PX))
    cand = []
    for si, x in enumerate(st):
        e = x["eN"]
        for a in range(0, len(e) - L + 1, 40):
            seg = e[a:a + L]
            if np.isnan(seg).mean() > 0.1:
                continue
            dd = seg[k:] - seg[:-k]
            cand.append((abs(np.sqrt(np.nanmean(dd * dd)) - target), si, a))
    out = []
    for _, si, a in sorted(cand):
        if all(si != o[0] or abs(a - o[1]) >= L for o in out):
            out.append((si, a))
        if len(out) == n:
            break
    return [(st[si], a, a + L) for si, a in out]


def figure(ex=(("s3_3", "WT"), ("s3_5", "cKO"))):
    import matplotlib.pyplot as plt
    S.FIG = FIGD
    d = pd.read_csv(OUT / "cell_sections.csv")
    C = np.load(OUT / "cell_curves.npz")
    tD = float(C["tD"])
    fig = plt.figure(figsize=(7.1, 9.6))
    gs = fig.add_gridspec(4, 1, height_ratios=[3.0, 1.6, 1.45, 1.45], hspace=0.6, left=0.085, right=0.98, top=0.955, bottom=0.05)
    ga = gs[0].subgridspec(4, 1, hspace=0.45)
    k = 0
    for id_, gt in ex:
        _, _, st = section(id_, tD)
        tgt = float(d[d.section == id_].neun_rms5.iloc[0])
        for x, a0, a1 in pick(st, tgt):
            ax = fig.add_subplot(ga[k])
            sl = slice(a0, a1)
            ext = (0, (a1 - a0) * PX, DZ[-1], DZ[0])
            ax.imshow(x["rel"][:, sl], cmap="gray", vmin=0.6, vmax=3.0, aspect="equal", interpolation="bilinear", extent=ext)
            xs = np.arange(a1 - a0) * PX
            ax.plot(xs, x["eD"][sl], color="#00e5ff", lw=0.7)
            ax.plot(xs, x["eN"][sl], color="#ffc800", lw=0.9)
            ax.axhline(0, color="white", lw=0.5, ls=(0, (3, 2)))
            ax.set_ylim(12, -14)
            ax.set_yticks([-10, 0, 10])
            ax.set_ylabel("µm from\nDAPI line", fontsize=6)
            ax.set_xticks([] if k < 3 else np.arange(0, 151, 25))
            ax.grid(False)
            seg = x["eN"][sl]
            kk = int(round(5 / PX))
            here = np.sqrt(np.nanmean((seg[kk:] - seg[:-kk]) ** 2))
            ax.set_title(f"{gt} {id_}, surface {(x['j0'] * CP.STEP + a0 * PX) / 1000:.2f} mm: NeuN edge 5 µm RMS here {here:.1f} µm "
                         f"(section {tgt:.1f})", loc="left", fontsize=6.5, color=S.COL[gt], pad=2)
            if k == 0:
                ax.text(0, 1.5, "A", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
            k += 1
    ax.set_xlabel("µm along the surface (NeuN ÷ local background; yellow = NeuN edge, cyan = DAPI edge, dashed = DAPI line)")
    gb = gs[1].subgridspec(1, 3, wspace=0.45)
    for i, (key, ttl) in enumerate((("rN", "B  NeuN edge"), ("rD", "C  DAPI edge (control)"), ("rND", "D  NeuN edge − DAPI edge"))):
        ax = fig.add_subplot(gb[i])
        for a, g in d.groupby("animal"):
            ax.plot(C["LAGS"], np.mean([C[f"{s}_{key}"] for s in g.section], 0), color=S.COL[g.genotype.iloc[0]], lw=1.0)
        ax.set_xscale("log")
        ax.set_xticks([1, 2, 5, 10, 25, 50, 100], ["1", "2", "5", "10", "25", "50", "100"])
        ax.axvline(5, color=S.MUTED, lw=0.5, ls=":")
        ax.set_xlabel("distance along the surface (µm)")
        ax.set_ylabel("RMS depth difference (µm)")
        ax.set_title(ttl, loc="left", fontweight="bold")
    pan = [("neun_rms5_bj", "E  NeuN edge, 5 µm apart", "RMS difference beyond jitter (µm)", "{:.1f}"),
           ("neun_rms2_bj", "F  NeuN edge, 2 µm apart", "RMS difference beyond jitter (µm)", "{:.1f}"),
           ("neun_rms25_bj", "G  NeuN edge, 25 µm apart", "RMS difference beyond jitter (µm)", "{:.1f}"),
           ("dapi_rms5_bj", "H  DAPI edge, 5 µm (control)", "RMS difference beyond jitter (µm)", "{:.1f}"),
           ("nd_rms5_bj", "I  NeuN − DAPI edge, 5 µm", "RMS difference beyond jitter (µm)", "{:.1f}"),
           ("neun_jitter", "J  NeuN jitter, 1 µm (noise)", "RMS difference at 1 µm (µm)", "{:.2f}")]
    for r in range(2):
        gr = gs[2 + r].subgridspec(1, 3, wspace=0.6)
        for c in range(3):
            col, ttl, yl, fm = pan[3 * r + c]
            ax = fig.add_subplot(gr[c])
            S.group_dots(ax, d, col, ylabel=yl, title=ttl, fmt=fm, pooled=True, test=False)
            am = S.animal_means(d, col)
            w = am[am.genotype == "WT"][col].iloc[0]
            p = crawford_howell(w, am[am.genotype == "cKO"][col].values)[1]
            y0, y1 = ax.get_ylim()
            ax.set_ylim(y0, y1 + 0.16 * (y1 - y0))
            ax.text(0.5, 0.98, f"C–H {S.fmt_p(p)}", transform=ax.transAxes, ha="center", va="top", fontsize=6, color=S.INK2)
    S.legend_groups(fig, y=0.997, litters=("20x",))
    FIGD.mkdir(parents=True, exist_ok=True)
    S.save(fig, "junction_edge_cell", dpi=300)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    {"run": run, "stats": stats, "figure": figure}[cmd]()
