"""
Is there a row of NeuN+ nuclei along the bottom of the EGL? Porosity, gaps, lacunarity and regular spacing of the NeuN+
row at the inner EGL / ML junction, 20x (2026-12-29; the user, after junction_neun.py: "I think it is that there is
missing line up of the NeuN nuclei ... is there another measurement like porosity?"; then "please go ahead and run these").

    python3 scripts/junction_row.py profile    # NeuN+ / nuclear share by depth from the DAPI line, all 20x sections (places the band)
    python3 scripts/junction_row.py run        # -> outputs/pipeline/junction/row_sections.csv, row_curves.npz
    python3 scripts/junction_row.py stats      # -> outputs/pipeline/junction/row_stats.csv
    python3 scripts/junction_row.py figure     # -> figures/junction/junction_row.pdf|png|svg

The 20x sections only (row structure needs the 0.51 um pixels; 2018 litter, 1 WT mouse with 3 sections, 4 cKO mice with
11): WT mouse against the cKO mice by Crawford-Howell, and each cKO section against the WT section of its own slide.

1. Straightened images. Along the columns that junction_neun.py uses (counted, not damaged, >= 10 um EGL, >= 20 um ML),
   the native NeuN and DAPI images are resampled every 0.5 um along the surface and every 0.5 um in depth
   (map_coordinates through the strip's column positions), in stretches of >= 100 um of consecutive columns.
2. Reference line = the DAPI edge (lower edge of the dense EGL, half way from the EGL peak to the ML level; per 12 um
   block, junction_neun.blocks), running median over +-25 um. It is equally smooth in WT and cKO (junction_neun: DAPI
   edge unevenness p .72), so it is a ruler that does not depend on NeuN.
3. NeuN+ pixels: NeuN (smoothed 0.4 um) >= 1.44 x the local ML background (ml_nuclei.neun_background, the cut-off of the
   nucleus calls, PRM_CP2). The bottom row is brighter than the ML's NeuN+ nuclei (band median 1.73 vs 1.54 in s3_3), so
   pixels below the cut-off inside it are holes in the NeuN+ row, not blur. DAPI control: DAPI over its own local ML
   background, cut at the level that gives the same pore share as NeuN over all 20x sections pooled (genotype-blind), so
   the two porosities are on one scale. Nuclear pixels (for the NeuN+ share of nuclei only): DAPI above its local mean
   (ml_nuclei.foreground's rule on the whole image; about half of any densely packed area by construction).
4. The row band: BAND_UM above to BAND_LO_UM below the reference line (placed with `profile` on all 20x sections pooled,
   the same band for both genotypes).
5. Measures, NeuN and DAPI (control) alike:
   porosity        share of the band that is not NeuN+ (DAPI: not nuclear)
   NeuN+ share     NeuN+ nuclear pixels / nuclear pixels in the band (is the bottom row made of NeuN+ cells?)
   gaps            per 0.5 um of surface, the band is "covered" if >= COVER of its depth is NeuN+; gaps = uncovered runs;
                   share of the row's length in gaps >= 5 um and >= 10 um, gaps >= 5 um per mm
   lacunarity      gliding box along the row (box = band thickness x r um): L(r) = E[M^2] / E[M]^2 of the NeuN+ area
                   M in the box, r = 2..32 um; > 1, higher = gappier / clumpier at that scale
   grain           autocorrelation of the band's mean signal along the row (minus its 60 um running mean): lag where it
                   falls to 0.5 (um). Larger = coarser pattern (longer runs of bright and dim). A peak at the nuclear
                   spacing was the plan, but neither genotype shows one at 20x (nuclei too densely packed for the blur:
                   the autocorrelation decays without a peak), so it is not measured.
"""
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from skimage.filters import threshold_otsu

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import junction_neun as J  # noqa: E402
import ml_nuclei as MN  # noqa: E402
from ml_radial import crawford_howell  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)
OUT = J.OUT
FIGD = J.FIGD
ST = CP.STEP
SUB = 4                                   # 0.5 um
DZ = np.arange(-16.0, 8.01, ST / SUB)     # depth from the reference line (um), - = EGL
LINE_UM = 25.0
NEUN_THR = 1.44
BAND_UM, BAND_LO_UM = 8.0, 0.0            # placed by `profile` (see the docstring)
COVER = 0.25
R_UM = (2, 4, 8, 16, 32)
LAGS = np.arange(0, 30.01, ST / SUB)
MIN_RUN = 50                              # columns (100 um)


def images(id_):
    """native NeuN / local background, DAPI nuclear mask, and the raw DAPI of a 20x section."""
    s = CP.meta(id_)
    px = s["px"]
    A, _ = CP.read(s)
    neun, dapi = A[1], A[2]
    del A
    lab = np.load(CP.OUT / f"{id_}.npz")["grid_labels"]
    ml = MN.native_labels(lab, dapi.shape, px, corner=True) == 3
    fg_ml, bs = MN.foreground(dapi, ml, px, MN.PRM_CP2)
    neuropil = ml & ~ndi.binary_dilation(fg_ml, iterations=max(1, int(round(1.0 / px))))
    bg = MN.neun_background(neun, neuropil, px, MN.PRM_CP2["neun_bg_um"], MN.PRM_CP2["neun_bg_blk_um"])
    rel = ndi.gaussian_filter(neun, 0.4 / px) / np.maximum(bg, 1.0)
    # nuclear pixels everywhere (foreground's rule without the "near the ML" limit)
    p = MN.PRM_CP2
    v = bs[ml]
    med = np.median(v)
    mad = np.median(np.abs(v - med)) * 1.4826
    loc = ndi.uniform_filter(bs, MN._odd(p["adaptive_um"] / px))
    otsu = threshold_otsu(v[np.isfinite(v)])
    nuc = (bs > loc + p["adaptive_k"] * mad) & (bs > med + p["otsu_frac"] * (otsu - med))
    nuc = ndi.binary_opening(nuc, iterations=1)
    dbg = MN.neun_background(dapi, neuropil, px, MN.PRM_CP2["neun_bg_um"], MN.PRM_CP2["neun_bg_blk_um"])
    drel = ndi.gaussian_filter(dapi, 0.4 / px) / np.maximum(dbg, 1.0)
    return rel.astype(np.float32), nuc, drel.astype(np.float32)


def reference(T, d):
    """per column: the DAPI edge's running line (um from the surface), NaN where there is none."""
    line = d.DAPI_edge - J.residual(d, "DAPI_edge", int(round(LINE_UM / ST)))
    ref = np.full(len(T["use"]), np.nan)
    for p, g in d.assign(line=line).dropna(subset=["line"]).groupby("piece"):
        idx = np.flatnonzero((T["piece"] == p) & T["use"])
        if len(g) >= 3 and len(idx):
            ref[idx] = np.interp(idx, g.col, g.line, left=np.nan, right=np.nan)
    return ref


def runs(ok, piece, min_len=MIN_RUN):
    """(start, stop) of runs of consecutive ok columns in one piece."""
    out, i, N = [], 0, len(ok)
    while i < N:
        if not ok[i]:
            i += 1
            continue
        j = i
        while j + 1 < N and ok[j + 1] and piece[j + 1] == piece[i]:
            j += 1
        if j + 1 - i >= min_len:
            out.append((i, j + 1))
        i = j + 1
    return out


def straighten(T, ref, j0, j1, imgs, shape, dz=None):
    """the images resampled along columns j0..j1 every 0.5 um, at depths dz (default DZ) from the reference line."""
    dz = DZ if dz is None else dz
    Z = T["Z"]
    X = Z["X"].astype(np.float64)
    fy, fx = MN.grid_per_px(Z["grid_labels"].shape, shape)
    jj = np.arange(j0, j1 - 1 + 1e-9, 1 / SUB)
    r = np.interp(jj, np.arange(j0, j1), ref[j0:j1]) / ST
    K = r[None, :] + dz[:, None] / ST
    Jm = np.broadcast_to(jj[None, :], K.shape)
    gr = ndi.map_coordinates(X[..., 0], [Jm, K], order=1) / fy
    gc = ndi.map_coordinates(X[..., 1], [Jm, K], order=1) / fx
    return [ndi.map_coordinates(im.astype(np.float32), [gr, gc], order=1 if im.dtype != bool else 0) for im in imgs], jj


def section_strips(id_, dz=None):
    """all straightened stretches of a section: list of dict(j0, j1, jj, rel, nuc, dapi); depths dz (default DZ)."""
    T = J.strips(id_)
    d = pd.read_csv(OUT / f"blocks_{id_}.csv.gz")
    ref = reference(T, d)
    rel, nuc, dapi = images(id_)
    ok = T["use"] & np.isfinite(ref)
    out = []
    for j0, j1 in runs(ok, T["piece"]):
        (r_, n_, d_), jj = straighten(T, ref, j0, j1, (rel, nuc, dapi), rel.shape, dz)
        out.append(dict(j0=j0, j1=j1, jj=jj, rel=r_, nuc=n_ > 0.5, dapi=d_))
    return out


def band_mask(lo=BAND_LO_UM, hi=BAND_UM):
    return (DZ >= -hi) & (DZ < lo)


def gaps(cov, step=ST / SUB):
    """lengths (um) of the uncovered runs inside a stretch (runs touching its ends left out)."""
    x = np.r_[1, cov.astype(int), 1]
    dd = np.diff(x)
    st, en = np.flatnonzero(dd == -1), np.flatnonzero(dd == 1)
    L = (en - st) * step
    inner = (st > 0) & (en < len(cov))
    return L[inner]


def lacunarity(mass_rows, r_um):
    """gliding-box lacunarity along the row: M = mass in windows of r um, pooled over stretches."""
    out = []
    for r in r_um:
        w = int(round(r / (ST / SUB)))
        ms = []
        for m in mass_rows:
            if len(m) > w:
                c = np.cumsum(np.r_[0, m])
                ms.append(c[w:] - c[:-w])
        M = np.concatenate(ms)
        out.append(float((M ** 2).mean() / max(M.mean() ** 2, 1e-12)))
    return np.array(out)


def acf(sig_rows, lags=LAGS):
    """mean autocorrelation of the band signal minus its 60 um running mean, over stretches (weighted by length)."""
    nl = len(lags)
    acc, wsum = np.zeros(nl), 0
    for s in sig_rows:
        if len(s) < 4 * nl:
            continue
        x = s - ndi.uniform_filter1d(s, int(60 / (ST / SUB)), mode="nearest")
        x = x - x.mean()
        v = (x * x).mean()
        if v <= 0:
            continue
        a = np.array([(x[:len(x) - k] * x[k:]).mean() / v for k in range(nl)])
        acc += a * len(x)
        wsum += len(x)
    return acc / max(wsum, 1)


def grain(a, lags=LAGS, level=0.5):
    """lag (um) where the autocorrelation first falls to level (linear interpolation)."""
    i = np.flatnonzero(a < level)
    if not len(i) or i[0] == 0:
        return np.nan
    i = i[0]
    return float(lags[i - 1] + (a[i - 1] - level) / max(a[i - 1] - a[i], 1e-9) * (lags[i] - lags[i - 1]))


def measure(strips_, tD, band=None, cover=COVER, thr=NEUN_THR):
    """section values; tD = the DAPI cut-off (pooled, see the docstring)."""
    band = band_mask() if band is None else band
    out = {}
    curves = {}
    length = sum(x["rel"].shape[1] for x in strips_) * ST / SUB
    mm = length / 1000
    for nm, key, t in (("neun", "rel", thr), ("dapi", "dapi", tD)):
        mass, sig, gp, on, npx = [], [], [], 0, 0
        for x in strips_:
            P = x[key][band] >= t
            mass.append(P.sum(0).astype(float))
            sig.append(x[key][band].mean(0))
            gp.append(gaps(P.mean(0) >= cover))
            on += P.sum()
            npx += P.size
        gp = np.concatenate(gp)
        a = acf(sig)
        lac = lacunarity(mass, R_UM)
        out.update({f"{nm}_porosity": 1 - on / npx, f"{nm}_gap5_share": gp[gp >= 5].sum() / length,
                    f"{nm}_gap10_share": gp[gp >= 10].sum() / length, f"{nm}_gap5_per_mm": (gp >= 5).sum() / mm,
                    f"{nm}_grain": grain(a)})
        for i, rr in enumerate(R_UM):
            out[f"{nm}_lac{rr}"] = lac[i]
        curves[f"acf{nm[0].upper()}"], curves[f"lac{nm[0].upper()}"] = a, lac
    nuc = sum(x["nuc"][band].sum() for x in strips_)
    posnuc = sum(((x["rel"][band] >= thr) & x["nuc"][band]).sum() for x in strips_)
    out.update(row_mm=round(mm, 2), neun_share_of_nuclei=posnuc / max(nuc, 1))
    return out, curves


def dapi_cut(all_strips, band=None, thr=NEUN_THR):
    """the DAPI level whose pooled pore share in the band equals NeuN's at thr (all sections, both genotypes)."""
    band = band_mask() if band is None else band
    pn = np.mean(np.concatenate([(x["rel"][band] >= thr).ravel() for st in all_strips for x in st]))
    dv = np.concatenate([x["dapi"][band].ravel() for st in all_strips for x in st])
    return float(np.quantile(dv, 1 - pn)), float(pn)


def ids20():
    q = pd.read_csv(CP.QOUT / "sections.csv")
    return list(q[q.imaging == "20x"].section)


def profile():
    rows = []
    for id_ in ids20():
        s = CP.meta(id_)
        st = section_strips(id_)
        pos = np.mean(np.concatenate([x["rel"] >= NEUN_THR for x in st], 1), 1)
        nuc = np.mean(np.concatenate([x["nuc"] for x in st], 1), 1)
        rel = np.median(np.concatenate([x["rel"] for x in st], 1), 1)
        rows.append((id_, s["genotype"], pos, nuc, rel))
        print(id_, s["genotype"], "stretches", len(st), "mm", round(sum((x["j1"] - x["j0"]) for x in st) * ST / 1000, 1), flush=True)
    print("depth from DAPI line (um), NeuN+ pixel share / nuclear share, mean of WT and of cKO sections:")
    for g in ("WT", "cKO"):
        P = np.mean([r[2] for r in rows if r[1] == g], 0)
        N = np.mean([r[3] for r in rows if r[1] == g], 0)
        R = np.mean([r[4] for r in rows if r[1] == g], 0)
        for i in range(0, len(DZ), 4):
            print(f"  {g:3s} {DZ[i]:6.1f}  NeuN+ {P[i]:.3f}  nuclear {N[i]:.3f}  NeuN/bg median {R[i]:.2f}")


def run():
    ids = ids20()
    allst = {}
    for id_ in ids:
        allst[id_] = section_strips(id_)
        print(id_, "stretches", len(allst[id_]), flush=True)
    tD, pn = dapi_cut(list(allst.values()))
    print(f"pooled NeuN+ share of the band {pn:.3f}; DAPI cut-off {tD:.3f} x local ML background", flush=True)
    rows, C = [], dict(tD=tD)
    for id_ in ids:
        s = CP.meta(id_)
        st = allst[id_]
        r, cv = measure(st, tD)
        r.update(section=id_, animal=s["animal"], genotype=s["genotype"], imaging=s["imaging"], stretches=len(st), dapi_cut=tD)
        # checks: band thickness / position, coverage, NeuN cut-off (DAPI cut-off matched again each time)
        for tag, kw in (("_band6", dict(band=band_mask(hi=6.0))), ("_band10", dict(band=band_mask(hi=10.0))),
                        ("_up2", dict(band=band_mask(lo=-2.0, hi=BAND_UM + 2))), ("_down2", dict(band=band_mask(lo=2.0, hi=BAND_UM - 2))),
                        ("_cov15", dict(cover=0.15)), ("_cov40", dict(cover=0.40)), ("_thr130", dict(thr=1.30)), ("_thr160", dict(thr=1.60))):
            kd = {k: v for k, v in kw.items() if k in ("band", "thr")}
            tDc = CHECK_CUTS.setdefault(tag, dapi_cut(list(allst.values()), **kd)[0])
            rc, _ = measure(st, tDc, **kw)
            for m in ("neun_porosity", "dapi_porosity", "neun_gap5_share", "dapi_gap5_share", "neun_lac8", "dapi_lac8",
                      "neun_grain", "neun_share_of_nuclei"):
                r[m + tag] = rc[m]
        rows.append(r)
        for k, v in cv.items():
            C[f"{id_}_{k}"] = v
        C[f"{id_}_posprof"] = np.mean(np.concatenate([x["rel"] >= NEUN_THR for x in st], 1), 1)
        C[f"{id_}_dapiprof"] = np.mean(np.concatenate([x["dapi"] >= tD for x in st], 1), 1)
        print(f"{id_} {s['genotype']:3s} {r['row_mm']:5.1f} mm  porosity NeuN {r['neun_porosity']:.3f} DAPI {r['dapi_porosity']:.3f}  "
              f"NeuN+ of nuclei {r['neun_share_of_nuclei']:.3f}  gaps>=5 NeuN {r['neun_gap5_share']:.3f} ({r['neun_gap5_per_mm']:.0f}/mm) "
              f"DAPI {r['dapi_gap5_share']:.3f}  lac8 NeuN {r['neun_lac8']:.3f} DAPI {r['dapi_lac8']:.3f}  "
              f"grain NeuN {r['neun_grain']:.2f} DAPI {r['dapi_grain']:.2f} um", flush=True)
    pd.DataFrame(rows).to_csv(OUT / "row_sections.csv", index=False)
    np.savez_compressed(OUT / "row_curves.npz", DZ=DZ, R=np.array(R_UM), LAGS=LAGS, **C)


CHECK_CUTS = {}


ROWM = [("neun_porosity", "NeuN porosity of the row band"), ("dapi_porosity", "DAPI (non-nuclear) porosity of the band"),
        ("neun_share_of_nuclei", "NeuN+ share of nuclear pixels in the band"),
        ("neun_gap5_share", "share of row length in NeuN gaps >= 5 um"), ("neun_gap10_share", "share of row length in NeuN gaps >= 10 um"),
        ("neun_gap5_per_mm", "NeuN gaps >= 5 um per mm"), ("dapi_gap5_share", "share of row length in DAPI gaps >= 5 um"),
        ("neun_lac4", "NeuN lacunarity, 4 um"), ("neun_lac8", "NeuN lacunarity, 8 um"), ("neun_lac16", "NeuN lacunarity, 16 um"),
        ("neun_lac32", "NeuN lacunarity, 32 um"), ("dapi_lac8", "DAPI lacunarity, 8 um"), ("dapi_lac16", "DAPI lacunarity, 16 um"),
        ("dapi_gap5_per_mm", "DAPI gaps >= 5 um per mm"), ("dapi_lac4", "DAPI lacunarity, 4 um"), ("dapi_lac32", "DAPI lacunarity, 32 um"),
        ("neun_grain", "NeuN grain: autocorrelation half-width (um)"), ("dapi_grain", "DAPI grain (um)")]


def stats():
    d = pd.read_csv(OUT / "row_sections.csv")
    d["slide"] = d.section.str[1]
    cols = [c for c, _ in ROWM] + [c for c in d.columns if any(c.endswith(t) for t in
                                   ("_band6", "_band10", "_up2", "_down2", "_cov15", "_cov40", "_thr130", "_thr160"))]
    lab = dict(ROWM)
    rows = []
    for c in cols:
        am = S.animal_means(d, c)
        w = am[am.genotype == "WT"][c].iloc[0]
        k = am[am.genotype == "cKO"][c]
        n_above = 0
        for _, g in d.groupby("slide"):
            n_above += int((g[g.genotype == "cKO"][c] > g[g.genotype == "WT"][c].iloc[0]).sum())
        rows.append(dict(measure=c, label=lab.get(c, "check"), wt=w, cko_min=k.min(), cko_max=k.max(), cko_mean=k.mean(),
                         p_ch=crawford_howell(w, k.values)[1], same_slide_cko_above=f"{n_above}/{(d.genotype == 'cKO').sum()}"))
    o = pd.DataFrame(rows)
    o.to_csv(OUT / "row_stats.csv", index=False)
    with pd.option_context("display.width", 220, "display.max_colwidth", 50):
        print(o.round(4).to_string(index=False))
    return o


def pick_row(st, target, n=2, length_um=200.0):
    """stretches (strip, j0, j1) of length_um whose band porosity is closest to the section's own (not the best ones)."""
    L = int(length_um / ST)
    bm = band_mask()
    cand = []
    for si, x in enumerate(st):
        P = x["rel"][bm] >= NEUN_THR
        for a in range(x["j0"], x["j1"] - L + 1, 10):
            i0, i1 = (a - x["j0"]) * SUB, (a + L - x["j0"]) * SUB
            cand.append((abs(1 - P[:, i0:i1].mean() - target), si, a))
    out = []
    for _, si, a in sorted(cand):
        if all(si != o[0] or abs(a - o[1]) >= L for o in out):
            out.append((si, a))
        if len(out) == n:
            break
    return [(st[si], a, a + L) for si, a in out]


def figure(ex=(("s3_3", "WT"), ("s3_5", "cKO"))):
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    S.FIG = FIGD
    d = pd.read_csv(OUT / "row_sections.csv")
    C = np.load(OUT / "row_curves.npz")
    fig = plt.figure(figsize=(7.1, 9.8))
    gs = fig.add_gridspec(5, 1, height_ratios=[2.5, 1.5, 1.45, 1.45, 1.45], hspace=0.62, left=0.085, right=0.98, top=0.955, bottom=0.045)
    ga = gs[0].subgridspec(4, 1, hspace=0.5)
    bm = band_mask()
    yb0, yb1 = -BAND_UM, BAND_LO_UM
    k = 0
    for id_, gt in ex:
        st = section_strips(id_)
        sec_por = float(d[d.section == id_].neun_porosity.iloc[0])
        for s, a0, a1 in pick_row(st, sec_por):
            i0, i1 = (a0 - s["j0"]) * SUB, (a1 - s["j0"]) * SUB
            rel, nuc = s["rel"][:, i0:i1], s["nuc"][:, i0:i1]
            ax = fig.add_subplot(ga[k])
            ext = (0, (a1 - a0) * ST, DZ[-1], DZ[0])
            ax.imshow(rel, cmap="gray", vmin=0.6, vmax=3.0, aspect="equal", interpolation="bilinear", extent=ext)
            pos = np.where((rel >= NEUN_THR) & bm[:, None], 1.0, np.nan)
            ax.imshow(pos, cmap=ListedColormap(["#ffc800"]), alpha=0.45, aspect="equal", interpolation="nearest", extent=ext)
            ax.axhline(yb0, color="#00e5ff", lw=0.5, ls=(0, (2, 1.5)))
            ax.axhline(yb1, color="#00e5ff", lw=0.5, ls=(0, (2, 1.5)))
            cov = (rel[bm] >= NEUN_THR).mean(0) >= COVER
            x = np.arange(rel.shape[1]) * ST / SUB
            g = np.where(~cov, DZ[-1] - 1.2, np.nan)
            ax.plot(x, g, color="#ff3b30", lw=2.0, solid_capstyle="butt")
            ax.set_yticks([-15, -8, 0, 7])
            ax.set_ylabel("µm from\nDAPI edge", fontsize=6)
            ax.set_xticks([] if k < 3 else np.arange(0, 201, 25))
            ax.grid(False)
            ax.set_title(f"{gt} {id_}, surface {a0 * ST / 1000:.2f}–{a1 * ST / 1000:.2f} mm", loc="left", fontsize=6.5, color=S.COL[gt], pad=2)
            if k == 0:
                ax.text(0, 1.6, "A", transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom")
            k += 1
    ax.set_xlabel("µm along the surface (NeuN ÷ local background; yellow = NeuN+ in the row band, red = gaps ≥ coverage)")
    gb = gs[1].subgridspec(1, 3, wspace=0.45)
    ax = fig.add_subplot(gb[0])
    for a, g in d.groupby("animal"):
        ax.plot(C["DZ"], np.mean([C[f"{s}_posprof"] for s in g.section], 0), color=S.COL[g.genotype.iloc[0]], lw=1.0)
        ax.plot(C["DZ"], np.mean([C[f"{s}_dapiprof"] for s in g.section], 0), color=S.COL[g.genotype.iloc[0]], lw=0.8, ls=(0, (3, 1.5)))
    ax.axvspan(-BAND_UM, BAND_LO_UM, color=S.GRID, alpha=0.6, lw=0)
    ax.set_xlabel("µm from the DAPI edge (− EGL, + ML)")
    ax.set_ylabel("share of pixels above cut-off")
    ax.set_title("B  NeuN+ (solid), DAPI+ (dashed)", loc="left", fontweight="bold")
    ax = fig.add_subplot(gb[1])
    for a, g in d.groupby("animal"):
        col = S.COL[g.genotype.iloc[0]]
        ax.plot(C["R"], np.mean([C[f"{s}_lacN"] for s in g.section], 0), color=col, lw=1.0, marker="o", ms=2)
        ax.plot(C["R"], np.mean([C[f"{s}_lacD"] for s in g.section], 0), color=col, lw=0.8, ls=(0, (3, 1.5)))
    ax.set_xscale("log", base=2)
    ax.set_xticks(C["R"], [str(r) for r in C["R"]])
    ax.set_xlabel("box length along the row (µm)")
    ax.set_ylabel("lacunarity")
    ax.set_title("C  Lacunarity, NeuN / DAPI", loc="left", fontweight="bold")
    ax = fig.add_subplot(gb[2])
    for a, g in d.groupby("animal"):
        col = S.COL[g.genotype.iloc[0]]
        ax.plot(C["LAGS"], np.mean([C[f"{s}_acfN"] for s in g.section], 0), color=col, lw=1.0)
        ax.plot(C["LAGS"], np.mean([C[f"{s}_acfD"] for s in g.section], 0), color=col, lw=0.8, ls=(0, (3, 1.5)))
    ax.axhline(0, color=S.MUTED, lw=0.5)
    ax.set_xlabel("lag along the row (µm)")
    ax.set_ylabel("autocorrelation")
    ax.set_title("D  Grain along the row", loc="left", fontweight="bold")
    pan = [("neun_porosity", "E  NeuN porosity", "band share not NeuN+", "{:.2f}"),
           ("neun_share_of_nuclei", "F  NeuN+ share of nuclei", "NeuN+ / nuclear pixels in band", "{:.2f}"),
           ("dapi_porosity", "G  DAPI porosity (control)", "band share below DAPI cut-off", "{:.2f}"),
           ("neun_gap5_share", "H  Gaps in the NeuN row", "row length in gaps ≥ 5 µm", "{:.2f}"),
           ("neun_gap5_per_mm", "I  Gaps per mm", "NeuN gaps ≥ 5 µm per mm", "{:.0f}"),
           ("dapi_gap5_share", "J  DAPI gaps (control)", "row length in gaps ≥ 5 µm", "{:.3f}"),
           ("neun_lac8", "K  NeuN lacunarity, 8 µm", "lacunarity", "{:.2f}"),
           ("dapi_lac8", "L  DAPI lacunarity (control)", "lacunarity", "{:.2f}"),
           ("neun_grain", "M  NeuN grain", "autocorrelation half-width (µm)", "{:.2f}")]
    for r in range(3):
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
    S.save(fig, "junction_row", dpi=300)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    {"profile": profile, "run": run, "stats": stats, "figure": figure}[cmd]()
