"""
NeuN+ cells at the junction of the inner EGL and the ML (2026-12-28; the user: "I wanted to look at the neun positive
cells between at the junction of the ML and inner EGL, in the WT they line up nicely but in the Ezh2 they look like they
are uneven and moving too early into the ML, can you explore this using our segmentation.").

    python3 scripts/junction_neun.py run       # all 25 sections -> outputs/pipeline/junction/sections.csv, blocks_<id>.csv.gz,
                                               #   nuclei_<id>.csv.gz (20x), profiles.npz
    python3 scripts/junction_neun.py stats     # -> outputs/pipeline/junction/stats.csv
    python3 scripts/junction_neun.py figure    # -> figures/junction/junction_neun.pdf|png|svg

Everything is measured on the flattened strips of cerebellum_pipeline (outputs/pipeline/<id>.npz: columns 2 um apart at
right angles to the surface, the stains sampled every 2 um in depth), on the columns the layer measures use (egl_split
"counted": off the cut surface, reaching the IGL, away from flattening errors), minus the columns at torn EGL, and only
where the column has >= 10 um of EGL and >= 20 um of ML.

1. Each stain is divided by the column's ML level (median over the ML core: 10 um below the EGL to 5 um above the IGL;
   running median over +-25 columns = 100 um), so 1 = ML neuropil.
2. Reference line: the segmented EGL/ML border (quant_layers.column_layers "eb"), running median over 100 um ("smoothed
   border"). It is used only to place the search window and as the zero of the profiles.
3. The NeuN band: per block of 6 neighbouring columns (12 um of surface), the mean NeuN profile from 40 um above to 16 um
   below the smoothed border (never above the EGL's top). Its lower edge ("NeuN edge") = the depth where NeuN falls, below
   the band's peak, through half way between the peak and the ML level (linear interpolation between samples). Blocks
   whose peak is < 0.15 above the ML level have no edge.
4. Unevenness = SD of the edge about its own running median (blocks within +-50 um of surface). Measurement noise is
   estimated per section from the edge of the block's even columns against its odd columns (noise SD of the full block
   = SD(even - odd) / 2) and removed in quadrature ("noise-corrected SD"). The same is done for DAPI (the lower edge of
   the dense EGL) and p27 (the lower edge of the p27+ inner EGL) as controls: if the EGL/ML border itself were ragged,
   they would be uneven too. "NeuN - DAPI" = unevenness of the distance between the two edges, block by block.
   Excursions: share of blocks whose NeuN edge lies > 6 um below (into the ML) or above its running line (noise included).
5. 20x only: the ML nuclei of the pipeline (Cellpose, NeuN+ = NeuN >= 1.44 x the local ML background over 30 % of the
   nucleus; outputs/pipeline/quant/ml_nuclei_<id>.csv.gz, which leaves out nuclei < 3 um from the EGL label) placed in
   the strip (nearest column sample within 3 um): depth below the column's EGL border; NeuN+ share and NeuN+ nuclei per
   mm of surface in bands 3-12, 12-21 and 21-45 um below the EGL.

Not used: Cellpose nuclei inside the EGL. Cellpose finds about a third of the expected nuclei in the dense EGL and finds
fewer, larger objects in the cKO (s3_3 WT iEGL 11.6k / mm2, median 39 um2; s3_5 cKO 8.3k / mm2, 52 um2), so counts on the
EGL side of the junction would compare detection, not cells.

Stats as the layer measures: mouse means; cKO - WT by least squares with litter as a factor (figstyle.tests, all 25
sections); the 2018 litter's WT mouse against its four cKO mice by Crawford-Howell (20x, where NeuN is best).
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import ml_nuclei as MN  # noqa: E402
import quant_layers as QL  # noqa: E402
from ml_radial import crawford_howell  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)
ROOT = Path(__file__).resolve().parents[1]
OUT = CP.OUT / "junction"
FIGD = ROOT / "figures" / "junction"
ST = CP.STEP                      # 2 um
B = 6                             # columns per block (12 um)
WIN_UM = 50.0                     # running line for the residuals: +- 50 um of surface
EXC_UM = 6.0                      # excursion threshold
TOP_UM, BOT_UM = 40.0, 16.0       # search window above / below the smoothed border
STAINS = ("NeuN", "DAPI", "p27")
U = np.arange(-40, 31, 2)         # profile offsets from the smoothed border (um)
UF = np.arange(-20, 21, 2)        # profile offsets from the block's NeuN edge (um)
BANDS = ((3, 12), (12, 21), (21, 45))


def runmed(v, ok, piece, w):
    """running median over +-w columns of the same piece, over the ok columns only."""
    out = np.full(len(v), np.nan)
    for p in np.unique(piece):
        idx = np.flatnonzero((piece == p) & ok)
        if len(idx) < 5:
            continue
        out[idx] = pd.Series(np.asarray(v, float)[idx]).rolling(2 * w + 1, center=True, min_periods=w).median().to_numpy()
    return out


def edge(prof, z, floor=1.0):
    """(edge, 20-80 % width, peak) of a band profile: the first crossing below the peak of floor + frac * (peak - floor)."""
    j = int(np.nanargmax(prof))
    pk = prof[j]
    if not np.isfinite(pk) or pk < floor + 0.15:
        return np.nan, np.nan, pk
    out = []
    for frac in (0.5, 0.8, 0.2):
        h = floor + frac * (pk - floor)
        below = np.flatnonzero(prof[j:] < h)
        if not len(below):
            return np.nan, np.nan, pk
        a = j + below[0]
        out.append(z[a - 1] + (prof[a - 1] - h) / max(prof[a - 1] - prof[a], 1e-6) * (z[a] - z[a - 1]))
    return out[0], out[2] - out[1], pk


def residual(d, col, w_cols):
    """value minus the median of the blocks of the same piece within +- w_cols columns."""
    r = np.full(len(d), np.nan)
    for p, g in d.groupby("piece"):
        c, v = g.col.to_numpy(), g[col].to_numpy()
        for i, ix in enumerate(g.index):
            m = (np.abs(c - c[i]) <= w_cols) & np.isfinite(v)
            if m.sum() >= 5:
                r[d.index.get_loc(ix)] = v[i] - np.median(v[m])
    return r


def strips(id_):
    """the section's strip, columns used, the stains relative to the ML, the EGL border (raw, smoothed)."""
    Z = np.load(CP.OUT / f"{id_}.npz")
    E = np.load(CP.OUT / "egl_split" / f"{id_}.npz")
    L, valid, piece = Z["L"], Z["valid"], Z["piece"]
    C = QL.column_layers(L, valid, ST)
    lead, eb, it = C["lead"], C["eb"], C["it"]
    use = E["counted"] & ~E["damaged"] & (it - eb >= 20 / ST) & (eb - lead >= 10 / ST)
    k = np.arange(L.shape[1])[None, :]
    core = (k >= eb[:, None] + 10 / ST) & (k < it[:, None] - 5 / ST) & valid
    R, mls = {}, {}
    for st in STAINS:
        A = np.nan_to_num(Z[f"S_{st}"].astype(np.float32))
        ml = np.nanmedian(np.where(core, A, np.nan), 1)
        mls[st] = runmed(ml, use & np.isfinite(ml), piece, 25)
        R[st] = A / np.maximum(mls[st], 1)[:, None]
    ebs = runmed(eb, use, piece, 25)
    return dict(Z=Z, C=C, use=use, R=R, ml=mls, eb=eb, ebs=ebs, lead=lead, piece=piece, valid=valid)


def blocks(T, b_cols=B):
    """per block: each stain's edge (all, even, odd columns), width, peak; NeuN spill below its edge; NeuN profile."""
    use, ebs, lead, piece, valid = T["use"], T["ebs"], T["lead"], T["piece"], T["valid"]
    D = valid.shape[1]
    rows, profs = [], []
    for p in np.unique(piece):
        idx = np.flatnonzero((piece == p) & use & np.isfinite(ebs))
        for a in range(0, len(idx) - b_cols + 1, b_cols):
            b = idx[a:a + b_cols]
            if b[-1] - b[0] > b_cols + 1:
                continue
            r0 = int(np.round(np.median(ebs[b])))
            k0 = max(r0 - int(TOP_UM / ST), int(lead[b].max()))
            ks = np.arange(k0, r0 + int(BOT_UM / ST))
            if len(ks) < 12 or ks[-1] >= D or not valid[b][:, ks].all():
                continue
            z = ks * ST
            row = dict(piece=p, col=int(b[len(b) // 2]), ebs=ebs[b[len(b) // 2]] * ST)
            for st in STAINS:
                Rb = T["R"][st][b][:, ks]
                f, w, pk = edge(Rb.mean(0), z)
                row.update({f"{st}_edge": f, f"{st}_width": w, f"{st}_peak": pk,
                            f"{st}_even": edge(Rb[0::2].mean(0), z)[0], f"{st}_odd": edge(Rb[1::2].mean(0), z)[0]})
            prN = T["R"]["NeuN"][b][:, ks].mean(0)
            f = row["NeuN_edge"]
            if np.isfinite(f):
                row["NeuN_spill"] = float(np.interp(np.arange(f + 2, f + 12.1, 2), z, prN).mean() - 1)
                profs.append(np.interp(f + UF, z, prN, left=np.nan, right=np.nan))
            else:
                row["NeuN_spill"] = np.nan
                profs.append(np.full(len(UF), np.nan))
            rows.append(row)
    d = pd.DataFrame(rows)
    return d, np.array(profs)


def summarise(d, w_um=WIN_UM, b_cols=B):
    """section values from the block table."""
    w_cols = int(round(w_um / ST))
    r = {}
    for st in STAINS:
        d[f"{st}_res"] = residual(d, f"{st}_edge", w_cols)
        ok = np.isfinite(d[f"{st}_res"])
        sd = float(d.loc[ok, f"{st}_res"].std())
        noise = float((d[f"{st}_even"] - d[f"{st}_odd"]).std() / 2)
        r.update({f"{st}_edge_sd": sd, f"{st}_noise": noise, f"{st}_edge_sdc": float(np.sqrt(max(sd ** 2 - noise ** 2, 0))),
                  f"{st}_edge_below_border": float(np.nanmedian(d[f"{st}_edge"] - d.ebs)),
                  f"{st}_width": float(np.nanmedian(d[f"{st}_width"])), f"{st}_blocks": int(ok.sum()),
                  f"{st}_edge_found": float(np.isfinite(d[f"{st}_edge"]).mean())})
    d["ND"] = d.NeuN_edge - d.DAPI_edge
    d["ND_res"] = residual(d, "ND", w_cols)
    sd = float(d.ND_res.std())
    noise = float(np.sqrt(((d.NeuN_even - d.NeuN_odd).std() / 2) ** 2 + ((d.DAPI_even - d.DAPI_odd).std() / 2) ** 2))
    ok = np.isfinite(d.NeuN_res)
    r.update(ND_sd=sd, ND_sdc=float(np.sqrt(max(sd ** 2 - noise ** 2, 0))), ND_median=float(np.nanmedian(d.ND)),
             NeuN_down=float((d.NeuN_res[ok] > EXC_UM).mean()), NeuN_up=float((d.NeuN_res[ok] < -EXC_UM).mean()),
             NeuN_peak=float(np.nanmedian(d.NeuN_peak)), NeuN_spill=float(np.nanmedian(d.NeuN_spill)))
    return r


def nuclei_in_strip(id_, T):
    """the section's ML nuclei (20x) at their place in the strip."""
    nu = pd.read_csv(CP.QOUT / f"ml_nuclei_{id_}.csv.gz")
    Z = T["Z"]
    H, W = CP.image_shape(CP.meta(id_))
    fy, fx = MN.grid_per_px(Z["grid_labels"].shape, (H, W))
    sel = T["valid"] & T["use"][:, None]
    ii, kk = np.nonzero(sel)
    dd, j = cKDTree(Z["X"][ii, kk]).query(np.c_[nu.r * fy, nu.c * fx])
    ok = dd < 3.0 / CP.GRID
    nu = nu[ok].copy()
    nu["col"], nu["depth_um"] = ii[j[ok]], kk[j[ok]] * ST
    nu["below_egl_um"] = nu.depth_um - T["eb"][nu.col] * ST
    return nu


def run(ids=None):
    OUT.mkdir(parents=True, exist_ok=True)
    ids = ids or list(pd.read_csv(CP.QOUT / "sections.csv").section)
    rows, P = [], {}
    for id_ in ids:
        s = CP.meta(id_)
        T = strips(id_)
        d, pf = blocks(T)
        r = dict(section=id_, animal=s["animal"], genotype=s["genotype"], imaging=s["imaging"],
                 surface_mm=round(T["use"].sum() * ST / 1000, 2), blocks=len(d))
        r.update(summarise(d))
        for w in (25.0, 100.0):                               # checks: other running lines
            r[f"NeuN_edge_sdc_w{int(w)}"] = summarise(d.copy(), w_um=w)["NeuN_edge_sdc"]
            r[f"DAPI_edge_sdc_w{int(w)}"] = summarise(d.copy(), w_um=w)["DAPI_edge_sdc"]
        for bc in (4, 10):                                    # checks: other block sizes
            dd, _ = blocks(T, bc)
            sm = summarise(dd, b_cols=bc)
            r[f"NeuN_edge_sdc_b{bc}"], r[f"DAPI_edge_sdc_b{bc}"] = sm["NeuN_edge_sdc"], sm["DAPI_edge_sdc"]
        d.to_csv(OUT / f"blocks_{id_}.csv.gz", index=False)
        # profiles: NeuN / DAPI / p27 against the smoothed border (median over columns); NeuN against the block's edge
        N, D = T["valid"].shape
        for st in STAINS:
            pr = []
            for u in U:
                kk = np.round(T["ebs"] + u / ST)
                ok = T["use"] & np.isfinite(kk) & (kk >= 0) & (kk < D)
                kk = np.clip(np.nan_to_num(kk), 0, D - 1).astype(int)
                ok &= T["valid"][np.arange(N), kk]
                pr.append(np.nanmedian(T["R"][st][np.arange(N)[ok], kk[ok]]))
            P[f"{id_}_{st}"] = np.array(pr)
        P[f"{id_}_NeuN_edge"] = np.nanmedian(pf, 0)
        if s["imaging"] == "20x":
            nu = nuclei_in_strip(id_, T)
            nu.to_csv(OUT / f"nuclei_{id_}.csv.gz", index=False)
            mm = T["use"].sum() * ST / 1000
            for a, b in BANDS:
                q = nu[(nu.below_egl_um >= a) & (nu.below_egl_um < b)]
                r[f"ml_{a}_{b}_per_mm"] = len(q) / mm
                r[f"ml_{a}_{b}_pos_per_mm"] = q.neun_positive.sum() / mm
                r[f"ml_{a}_{b}_pos_share"] = q.neun_positive.mean()
                pos = q[q.neun_positive]
                r[f"ml_{a}_{b}_pos_elong"] = (pos.eccentricity >= 0.85).mean()
            r["ml_top_core_share_ratio"] = r["ml_3_12_pos_share"] / r["ml_21_45_pos_share"]
        rows.append(r)
        print(f"{id_} {s['genotype']:3s} {s['imaging']} {r['surface_mm']:5.1f} mm  NeuN edge SDc {r['NeuN_edge_sdc']:.2f} "
              f"(noise {r['NeuN_noise']:.2f})  DAPI {r['DAPI_edge_sdc']:.2f}  p27 {r['p27_edge_sdc']:.2f}  NeuN-DAPI {r['ND_sdc']:.2f}  "
              f"down {r['NeuN_down']:.3f} up {r['NeuN_up']:.3f}"
              + (f"  ML 3-12 um NeuN+ {r['ml_3_12_pos_share']:.2f} vs 21-45 {r['ml_21_45_pos_share']:.2f}" if s["imaging"] == "20x" else ""),
              flush=True)
    pd.DataFrame(rows).to_csv(OUT / "sections.csv", index=False)
    np.savez_compressed(OUT / "profiles.npz", U=U, UF=UF, **P)


MEASURES = [
    ("NeuN_edge_sdc", "NeuN edge unevenness, noise-corrected SD (um)"),
    ("DAPI_edge_sdc", "DAPI edge (EGL bottom) unevenness (um)"),
    ("p27_edge_sdc", "p27 edge (inner EGL bottom) unevenness (um)"),
    ("ND_sdc", "NeuN edge - DAPI edge, unevenness (um)"),
    ("NeuN_edge_sd", "NeuN edge SD, noise included (um)"),
    ("NeuN_noise", "NeuN edge measurement noise (um)"),
    ("NeuN_down", "share of NeuN edge > 6 um below its line (into the ML)"),
    ("NeuN_up", "share of NeuN edge > 6 um above its line"),
    ("NeuN_edge_below_border", "NeuN edge - segmented EGL border (um)"),
    ("DAPI_edge_below_border", "DAPI edge - segmented EGL border (um)"),
    ("ND_median", "NeuN edge - DAPI edge (um)"),
    ("NeuN_width", "NeuN edge width, 80 to 20 % (um)"),
    ("NeuN_peak", "NeuN band peak (x ML)"),
    ("NeuN_spill", "NeuN 2-12 um below the edge, above the ML level"),
    ("NeuN_edge_sdc_w25", "check: NeuN unevenness, running line +-25 um"),
    ("NeuN_edge_sdc_w100", "check: NeuN unevenness, running line +-100 um"),
    ("NeuN_edge_sdc_b4", "check: NeuN unevenness, 8 um blocks"),
    ("NeuN_edge_sdc_b10", "check: NeuN unevenness, 20 um blocks"),
    ("DAPI_edge_sdc_w25", "check: DAPI unevenness, running line +-25 um"),
    ("DAPI_edge_sdc_w100", "check: DAPI unevenness, running line +-100 um"),
    ("DAPI_edge_sdc_b4", "check: DAPI unevenness, 8 um blocks"),
    ("DAPI_edge_sdc_b10", "check: DAPI unevenness, 20 um blocks"),
] + [(f"ml_{a}_{b}_{m}", f"20x ML nuclei {a}-{b} um below the EGL: {t}") for a, b in BANDS
     for m, t in (("pos_share", "NeuN+ share"), ("pos_per_mm", "NeuN+ per mm"), ("per_mm", "all per mm"),
                  ("pos_elong", "elongated share of NeuN+"))] + [
    ("ml_top_core_share_ratio", "20x NeuN+ share 3-12 um / 21-45 um below the EGL")]


def stats():
    d = pd.read_csv(OUT / "sections.csv")
    rows = []
    for col, label in MEASURES:
        am = S.animal_means(d, col)
        r = dict(measure=col, label=label, WT=am[am.genotype == "WT"][col].mean(), cKO=am[am.genotype == "cKO"][col].mean())
        if am[col].notna().groupby(am.imaging).sum().get("10x", 0) > 0:
            r.update(S.tests(am, col))
        w = am[(am.imaging == "20x") & (am.genotype == "WT")][col].dropna()
        k = am[(am.imaging == "20x") & (am.genotype == "cKO")][col].dropna()
        if len(w) == 1 and len(k) > 1:
            r.update(wt_20x=w.iloc[0], cko_20x_min=k.min(), cko_20x_max=k.max(), p_ch_20x=crawford_howell(w.iloc[0], k.values)[1])
        rows.append(r)
    o = pd.DataFrame(rows)
    o.to_csv(OUT / "stats.csv", index=False)
    with pd.option_context("display.width", 250, "display.max_colwidth", 60):
        print(o[[c for c in ("label", "WT", "cKO", "diff", "p", "p_pooled", "p_10x", "wt_20x", "cko_20x_min", "cko_20x_max",
                             "p_ch_20x") if c in o]].round(4).to_string(index=False))
    return o


# ------------------------------------------------------------------------------------------------------------ figure
def straight_image(id_, T, img, j0, j1, top_um=36.0, bot_um=24.0, sub=4):
    """the native image resampled along columns j0..j1, depth relative to the smoothed border, at ST / sub um."""
    Z = T["Z"]
    X = Z["X"].astype(np.float64)
    H, W = img.shape
    fy, fx = MN.grid_per_px(Z["grid_labels"].shape, (H, W))
    jj = np.arange(j0, j1, 1 / sub)
    ebs = np.interp(jj, np.arange(len(T["ebs"])), np.nan_to_num(T["ebs"]))
    zz = np.arange(-top_um, bot_um, ST / sub) / ST
    K = ebs[None, :] + zz[:, None]
    J = np.broadcast_to(jj[None, :], K.shape)
    gr = ndi.map_coordinates(X[..., 0], [J, K], order=1)
    gc = ndi.map_coordinates(X[..., 1], [J, K], order=1)
    im = ndi.map_coordinates(img, [gr / fy, gc / fx], order=1)
    ml = np.interp(jj, np.arange(len(T["ml"]["NeuN"])), np.nan_to_num(T["ml"]["NeuN"], nan=np.nanmedian(T["ml"]["NeuN"])))
    return im / np.maximum(ml, 1)[None, :], jj, zz * ST


def pick_stretches(T, d, n=2, length_um=300.0):
    """stretches of consecutive used columns whose NeuN edge SD is closest to the section's own (not the best ones)."""
    L = int(length_um / ST)
    sd_all = d.NeuN_res.std()
    cand = []
    use = T["use"]
    for s0 in range(0, len(use) - L, 10):
        seg = slice(s0, s0 + L)
        if use[seg].mean() < 0.97 or len(np.unique(T["piece"][seg])) > 1:
            continue
        q = d[(d.col >= s0) & (d.col < s0 + L)]
        if np.isfinite(q.NeuN_edge).sum() < 0.85 * L / B:
            continue
        cand.append((abs(q.NeuN_res.std() - sd_all), s0))
    out = []
    for _, s0 in sorted(cand):
        if all(abs(s0 - o) >= L for o in out):
            out.append(s0)
        if len(out) == n:
            break
    return [(s0, s0 + L) for s0 in out]


def figure(ex=(("s3_3", "WT"), ("s3_5", "cKO"))):
    import matplotlib.pyplot as plt
    S.FIG = FIGD
    d = pd.read_csv(OUT / "sections.csv")
    P = np.load(OUT / "profiles.npz")
    fig = plt.figure(figsize=(7.1, 9.6))
    gs = fig.add_gridspec(4, 1, height_ratios=[3.5, 1.55, 1.65, 1.65], hspace=0.55, left=0.08, right=0.98, top=0.95, bottom=0.05)
    # A: straightened examples
    ga = gs[0].subgridspec(4, 1, hspace=0.35)
    k = 0
    for id_, gt in ex:
        T = strips(id_)
        dd = pd.read_csv(OUT / f"blocks_{id_}.csv.gz")
        A, _ = CP.read(CP.meta(id_))
        neun = A[1]
        del A
        for (j0, j1) in pick_stretches(T, dd):
            ax = fig.add_subplot(ga[k])
            im, jj, zz = straight_image(id_, T, neun, j0, j1)
            ax.imshow(im, cmap="gray", vmin=0.7, vmax=3.2, aspect="equal", interpolation="bilinear",
                      extent=(0, (j1 - j0) * ST, zz[-1], zz[0]))
            q = dd[(dd.col >= j0) & (dd.col < j1)].sort_values("col")
            x = (q.col - j0 + 0.5) * ST
            ax.plot(x, q.NeuN_edge - q.ebs, color="#ffc800", lw=1.0, marker="o", ms=1.6)
            ax.plot(x, (q.NeuN_edge - q.NeuN_res) - q.ebs, color="white", lw=0.6, ls=(0, (3, 2)))
            ax.axhline(0, color="#00e5ff", lw=0.6, ls=(0, (1, 1.5)))
            ax.set_yticks([-30, -15, 0, 15])
            ax.set_ylabel("µm from\nEGL border", fontsize=6)
            ax.set_xticks([] if k < 3 else np.arange(0, 301, 50))
            ax.grid(False)
            sdl = q.NeuN_res.std()
            ax.set_title(f"{gt} {id_}, surface {j0 * ST / 1000:.2f}–{j1 * ST / 1000:.2f} mm: NeuN edge SD here {sdl:.1f} µm "
                         f"(section {dd.NeuN_res.std():.1f} µm)", loc="left", fontsize=6.5, color=S.COL[gt], pad=2)
            if k == 0:
                ax.text(0, 1.55, "A", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
            k += 1
    ax.set_xlabel("µm along the surface (straightened along the columns; NeuN ÷ ML level, 0.7–3.2)")
    # B, C: profiles by litter
    gb = gs[1].subgridspec(1, 3, wspace=0.42)
    for i, (im_, ttl) in enumerate((("20x", "B  NeuN across the junction, 2018 litter (20x)"),
                                    ("10x", "C  2017 litter (10x)"))):
        ax = fig.add_subplot(gb[i])
        for a, g in d[d.imaging == im_].groupby("animal"):
            pr = np.nanmean([P[f"{sid}_NeuN"] for sid in g.section], 0)
            ax.plot(P["U"], pr, color=S.COL[g.genotype.iloc[0]], lw=1.0, alpha=0.9)
        ax.axvline(0, color=S.MUTED, lw=0.6, ls=":")
        ax.axhline(1, color=S.MUTED, lw=0.5)
        ax.set_xlabel("µm from the EGL border (− EGL, + ML)")
        ax.set_ylabel("NeuN ÷ ML level")
        ax.set_title(ttl, loc="left", fontweight="bold")
    ax = fig.add_subplot(gb[2])
    for a, g in d.groupby("animal"):
        pr = np.nanmean([P[f"{sid}_NeuN_edge"] for sid in g.section], 0)
        ax.plot(P["UF"], pr, color=S.COL[g.genotype.iloc[0]], lw=1.0, ls="-" if g.imaging.iloc[0] == "20x" else (0, (3, 1.5)))
    ax.axvline(0, color=S.MUTED, lw=0.6, ls=":")
    ax.axhline(1, color=S.MUTED, lw=0.5)
    ax.set_xlabel("µm from the NeuN edge, per 12 µm block")
    ax.set_ylabel("NeuN ÷ ML level")
    ax.set_title("D  Aligned on the edge", loc="left", fontweight="bold")
    # E-J: dot plots
    pan = [("NeuN_edge_sdc", "E  NeuN edge unevenness", "SD about its 100 µm line (µm)", d, "{:.1f}"),
           ("DAPI_edge_sdc", "F  DAPI edge (control)", "SD about its 100 µm line (µm)", d, "{:.1f}"),
           ("ND_sdc", "G  NeuN edge − DAPI edge", "SD about its 100 µm line (µm)", d, "{:.1f}"),
           ("NeuN_down", "H  NeuN edge dips into the ML", "share of blocks > 6 µm below line", d, "{:.2f}"),
           ("ml_3_12_pos_share", "I  NeuN+ just below the EGL", "NeuN+ share, ML 3–12 µm (20x)", d[d.imaging == "20x"], "{:.2f}"),
           ("ml_top_core_share_ratio", "J  Top vs core ML", "NeuN+ share 3–12 / 21–45 µm (20x)", d[d.imaging == "20x"], "{:.2f}")]
    for r in range(2):
        gr = gs[2 + r].subgridspec(1, 3, wspace=0.55)
        for c in range(3):
            col, ttl, yl, df, fm = pan[3 * r + c]
            ax = fig.add_subplot(gr[c])
            res = S.group_dots(ax, df, col, ylabel=yl, title=ttl, fmt=fm, pooled=True, test=df.imaging.nunique() > 1)
            if df.imaging.nunique() == 1:
                am = S.animal_means(df, col)
                w = am[am.genotype == "WT"][col].iloc[0]
                p = crawford_howell(w, am[am.genotype == "cKO"][col].values)[1]
                y0, y1 = ax.get_ylim()
                ax.set_ylim(y0, y1 + 0.12 * (y1 - y0))
                ax.text(0.5, 0.97, f"Crawford–Howell {S.fmt_p(p)}", transform=ax.transAxes, ha="center", va="top", fontsize=6, color=S.INK2)
    S.legend_groups(fig, y=0.995, litters=("10x",))
    FIGD.mkdir(parents=True, exist_ok=True)
    S.save(fig, "junction_neun", dpi=300)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    if cmd == "run":
        run(sys.argv[2:] or None)
    elif cmd == "stats":
        stats()
    elif cmd == "figure":
        figure()
