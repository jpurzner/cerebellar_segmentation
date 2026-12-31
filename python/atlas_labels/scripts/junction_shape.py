"""
NeuN edge at the iEGL / ML junction by layer shape: the curated straight crops, and straight walls vs curved folium tips
and fissure bases along every section (2026-12-30; the user: "can you check our currated selection of straight
sections, the curving sections near the top are quite different then the straight sections").

    python3 scripts/junction_shape.py locate   # the 43 crops of ~/Dropbox/images/edu_repeat/p27/pieces in their panoramas
                                               #   -> outputs/pipeline/junction/crops_located.csv
    python3 scripts/junction_shape.py run      # -> outputs/pipeline/junction/shape_sections.csv (per section and class)
    python3 scripts/junction_shape.py stats    # -> outputs/pipeline/junction/shape_stats.csv
    python3 scripts/junction_shape.py figure   # -> figures/junction/junction_shape.pdf|png|svg

1. Curated crops: the 43 straight lobule crops of the earlier analysis (hand-cut from the same 20x panoramas, rotated so
   that depth runs along the TIFF columns; used by segment_ml_nuclei.R and ml_crops_cellpose.py). Each is found in its
   panorama by template matching on DAPI over rotation (3 deg steps at 4 um pixels, then 0.5 deg at 2 um) and mirror
   image, and checked at full resolution (correlation of the crop with the panorama resampled into the crop's frame).
   A column is "curated" when its EGL/ML border point lies inside a crop.
2. Layer shape per column: the curvature of the EGL/ML border, from how the columns spread between the surface and the
   border. On a circle of radius R, columns 2 um apart at the surface are 2 (R - d) / R apart at depth d, so
   curvature = (1 - spacing ratio) / d (> 0 folium tip, convex; < 0 fissure base, concave), smoothed over +-50 um;
   the border depth is its +-50 um running median (the raw 2 um steps would inflate the spacing). Checked against
   ml_radial's curvature of the ML (divergence of the Laplace field) at the ML nuclei.
   Classes as radial_map.py: tip (R < 400 um), straight (R > 400 um), base (R < 400 um); tight tips / bases R < 150 um.
3. The block measures of junction_neun.py (NeuN edge per 12 um block; residual about its +-50 um running line;
   noise from even / odd columns, removed in quadrature) are summarised per section within each class and within the
   curated crops. DAPI edge as the control.
4. Stats: per class, the 20x litter (WT mouse vs 4 cKO mice, Crawford-Howell; each cKO section against its slide's WT
   section) and all 25 sections (figstyle.tests, litter as a factor).
"""
import glob
import re
import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from scipy import ndimage as ndi
from skimage.feature import match_template

sys.path.insert(0, str(Path(__file__).resolve().parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import junction_neun as J  # noqa: E402
import ml_nuclei as MN  # noqa: E402
from ml_radial import crawford_howell  # noqa: E402

warnings.filterwarnings("ignore", category=RuntimeWarning)
OUT = J.OUT
FIGD = J.FIGD
PIECES = Path.home() / "Dropbox/images/edu_repeat/p27/pieces"
ST = CP.STEP
TIP, TIGHT = 1 / 400.0, 1 / 150.0          # curvature thresholds (1/um)
CLASSES = ("tip", "straight", "base")


# ------------------------------------------------------------------------------------------------ 1. locate the crops
def down(a, f):
    h, w = a.shape[0] // f * f, a.shape[1] // f * f
    return a[:h, :w].reshape(h // f, f, w // f, f).mean((1, 3))


def rot_matrix(theta_deg):
    t = np.deg2rad(theta_deg)
    return np.array([[np.cos(t), -np.sin(t)], [np.sin(t), np.cos(t)]])


def rotate(img, theta):
    """img rotated by theta about its centre into a canvas holding all of it; returns (out, M, off) with
    input = M @ output + off."""
    h, w = img.shape
    M = rot_matrix(theta)
    corners = np.array([[0, 0], [0, w], [h, 0], [h, w]], float) - [h / 2, w / 2]
    oc = corners @ np.linalg.inv(M).T
    H, W = np.ceil(oc.max(0) - oc.min(0)).astype(int)
    off = np.array([h / 2, w / 2]) - M @ np.array([H / 2, W / 2])
    out = ndi.affine_transform(img, M, offset=off, output_shape=(H, W), order=1, cval=0.0)
    return out, M, off


def best_match(pan, tmpl, thetas):
    best = (-1, 0, 0, 0)
    for th in thetas:
        R_, _, _ = rotate(pan, th)
        if R_.shape[0] < tmpl.shape[0] or R_.shape[1] < tmpl.shape[1]:
            continue
        sc = match_template(R_, tmpl)
        # windows with little texture (masked background, canvas corners) give spurious scores: require a window SD
        # of at least 30 % of the template's
        h, w = tmpl.shape
        m1 = ndi.uniform_filter(R_, (h, w), mode="constant")
        m2 = ndi.uniform_filter(R_ * R_, (h, w), mode="constant")
        sd = np.sqrt(np.maximum(m2 - m1 * m1, 0))[h // 2:h // 2 + sc.shape[0], w // 2:w // 2 + sc.shape[1]]
        sc = np.where(np.isfinite(sc) & (np.abs(sc) <= 1.0) & (sd >= 0.3 * tmpl.std()), sc, -1.0)
        r, c = np.unravel_index(np.argmax(sc), sc.shape)
        if sc[r, c] > best[0]:
            best = (float(sc[r, c]), th, int(r), int(c))
    return best


def locate():
    rows = []
    files = sorted(glob.glob(str(PIECES / "*.tif")))
    by_sec = {}
    for f in files:
        by_sec.setdefault(re.search(r"_(s\d_\d)_", Path(f).name).group(1), []).append(f)
    for sid, fl in by_sec.items():
        s = CP.meta(sid)
        A, _ = CP.read(s)
        pan = A[2]
        del A
        p8, p4 = down(pan, 8), down(pan, 4)
        for f in fl:
            c = tifffile.imread(f)[2].astype(np.float32)
            res = []
            for flip in (False, True):
                o = c[:, ::-1] if flip else c
                sc, th, _, _ = best_match(p8, down(o, 8), np.arange(0, 360, 3.0))
                res.append((sc, th, flip))
            sc8, th8, flip = max(res)
            o = c[:, ::-1] if flip else c
            sc4, th, r, cc = best_match(p4, down(o, 4), np.arange(th8 - 3, th8 + 3.01, 0.5))
            # crop pixel (i, j) -> panorama native: rotated-canvas (4x) coords -> input (4x) coords -> native
            _, M, off = rotate(p4, th)
            h, w = o.shape

            def to_pan(i, j):
                q = np.stack([r + np.asarray(i, float) / 4, cc + np.asarray(j, float) / 4])
                return (M @ q + off[:, None]) * 4
            # full-resolution check: the panorama resampled into the crop frame
            ii, jj = np.mgrid[0:h, 0:w]
            pr = to_pan(ii.ravel(), jj.ravel())
            samp = ndi.map_coordinates(pan, pr, order=1).reshape(h, w)
            corr = float(np.corrcoef(samp.ravel(), o.ravel())[0, 1])
            cor = to_pan([0, 0, h, h], [0, w, w, 0])
            rows.append(dict(crop=Path(f).name, section=sid, flip=flip, theta=th, score8=round(sc8, 3), score4=round(sc4, 3),
                             corr_full=round(corr, 3), h=h, w=w, **{f"r{k}": cor[0][k] for k in range(4)},
                             **{f"c{k}": cor[1][k] for k in range(4)}))
            print(f"{Path(f).name[-30:]} {sid} flip {flip} theta {th:6.1f} score {sc8:.2f}/{sc4:.2f} full-res r {corr:.3f}", flush=True)
    pd.DataFrame(rows).to_csv(OUT / "crops_located.csv", index=False)


# ------------------------------------------------------------------------------------------------ 2. column shape
def column_shape(T, id_):
    """per column: curvature of the EGL/ML border (1/um, > 0 tip) and the border point in native image pixels."""
    Z = T["Z"]
    X = Z["X"].astype(np.float64) * CP.GRID          # um in the grid frame
    N = len(T["eb"])
    # border point at the smoothed border depth (+-50 um running median): the raw depth steps 2 um from column to
    # column, and that jitter would add to the spacing at the border and read as fissure base everywhere
    ebs = np.where(np.isfinite(T["ebs"]), T["ebs"], T["eb"]).astype(float)
    ebs = np.clip(ebs, 0, X.shape[1] - 1.001)
    k0 = np.floor(ebs).astype(int)
    fr = (ebs - k0)[:, None]
    P = X[np.arange(N), k0] * (1 - fr) + X[np.arange(N), k0 + 1] * fr
    Q = Z["Q"].astype(np.float64) * CP.GRID
    use, piece = T["use"], T["piece"]
    kap = np.full(N, np.nan)
    for p in np.unique(piece):
        idx = np.flatnonzero((piece == p) & use)
        if len(idx) < 10:
            continue
        # spacing between consecutive used columns, at the surface and at the border
        a, b = idx[:-1], idx[1:]
        ok = (b - a) == 1
        a, b = a[ok], b[ok]
        ds = np.hypot(*(Q[b] - Q[a]).T)
        db = np.hypot(*(P[b] - P[a]).T)
        d = 0.5 * (ebs[a] + ebs[b]) * ST
        k = (1 - db / np.maximum(ds, 1e-6)) / np.maximum(d, 10.0)
        s = pd.Series(k).rolling(51, center=True, min_periods=15).median()
        kap[a] = s.to_numpy()
    H, W = CP.image_shape(CP.meta(id_))
    fy, fx = MN.grid_per_px(Z["grid_labels"].shape, (H, W))
    pn = np.stack([P[:, 0] / CP.GRID / fy, P[:, 1] / CP.GRID / fx], 1)
    return kap, pn


def shape_class(k):
    return np.where(np.isnan(k), "", np.where(k > TIP, "tip", np.where(k < -TIP, "base", "straight")))


# ------------------------------------------------------------------------------------------------ 3. measures
def summarise(d):
    """noise-corrected NeuN / DAPI edge SD and excursions over a set of blocks (their residuals as junction_neun)."""
    r = dict(blocks=int(np.isfinite(d.NeuN_res).sum()))
    if r["blocks"] < 15:
        return r
    for st in ("NeuN", "DAPI"):
        ok = np.isfinite(d[f"{st}_res"])
        sd = float(d.loc[ok, f"{st}_res"].std())
        nz = float((d[f"{st}_even"] - d[f"{st}_odd"]).std() / 2)
        r[f"{st}_edge_sdc"] = float(np.sqrt(max(sd ** 2 - nz ** 2, 0)))
        r[f"{st}_edge_sd"] = sd
        r[f"{st}_noise"] = nz
    ok = np.isfinite(d.NeuN_res)
    r["NeuN_down"] = float((d.NeuN_res[ok] > J.EXC_UM).mean())
    r["ND_sdc"] = float(np.sqrt(max(d.ND_res.std() ** 2 - r["NeuN_noise"] ** 2 - r["DAPI_noise"] ** 2, 0)))
    return r


def run():
    crops = pd.read_csv(OUT / "crops_located.csv") if (OUT / "crops_located.csv").exists() else None
    from matplotlib.path import Path as MPath
    rows = []
    for id_ in list(pd.read_csv(CP.QOUT / "sections.csv").section):
        s = CP.meta(id_)
        T = J.strips(id_)
        d = pd.read_csv(OUT / f"blocks_{id_}.csv.gz")
        kap, pn = column_shape(T, id_)
        # the block table's residuals, as junction_neun.summarise makes them
        w_cols = int(round(J.WIN_UM / ST))
        for st in ("NeuN", "DAPI"):
            d[f"{st}_res"] = J.residual(d, f"{st}_edge", w_cols)
        d["ND"] = d.NeuN_edge - d.DAPI_edge
        d["ND_res"] = J.residual(d, "ND", w_cols)
        d["kappa"] = kap[d.col]
        d["cls"] = shape_class(d.kappa.to_numpy())
        d["tight"] = np.abs(d.kappa) > TIGHT
        cur = np.zeros(len(kap), bool)
        if crops is not None and s["imaging"] == "20x":
            for _, c in crops[crops.section == id_].iterrows():
                poly = MPath(np.c_[[c[f"r{k}"] for k in range(4)], [c[f"c{k}"] for k in range(4)]])
                cur |= poly.contains_points(pn)
        d["curated"] = cur[d.col]
        base = dict(section=id_, animal=s["animal"], genotype=s["genotype"], imaging=s["imaging"])
        uu = T["use"] & np.isfinite(kap)
        mix = {f"share_{c}": float((shape_class(kap[uu]) == c).mean()) for c in CLASSES}
        mix["share_tight_tip"] = float((kap[uu] > TIGHT).mean())
        mix["curated_mm"] = round(float((cur & T["use"]).sum() * ST / 1000), 2)
        mix["curated_kappa_med"] = float(np.nanmedian(kap[cur & T["use"]])) if (cur & T["use"]).any() else np.nan
        mix["curated_straight_share"] = float((shape_class(kap[cur & uu]) == "straight").mean()) if (cur & uu).any() else np.nan
        sets = {"all": d, "curated": d[d.curated], "not_curated": d[~d.curated], "tight_tip": d[d.cls.eq("tip") & d.tight]}
        sets.update({c: d[d.cls == c] for c in CLASSES})
        for nm, q in sets.items():
            r = dict(base, set=nm, **mix)
            r.update(summarise(q))
            rows.append(r)
        o = {nm: next(x for x in rows[-len(sets):] if x["set"] == nm) for nm in sets}
        print(f"{id_} {s['genotype']:3s} {s['imaging']}  mix tip/straight/base {mix['share_tip']:.2f}/{mix['share_straight']:.2f}/{mix['share_base']:.2f}"
              f"  NeuN SDc tip {o['tip'].get('NeuN_edge_sdc', np.nan):.2f} straight {o['straight'].get('NeuN_edge_sdc', np.nan):.2f} "
              f"base {o['base'].get('NeuN_edge_sdc', np.nan):.2f}"
              + (f"  curated {mix['curated_mm']:.2f} mm ({mix['curated_straight_share']:.2f} straight): NeuN {o['curated'].get('NeuN_edge_sdc', np.nan):.2f} "
                 f"DAPI {o['curated'].get('DAPI_edge_sdc', np.nan):.2f}" if s["imaging"] == "20x" else ""), flush=True)
    pd.DataFrame(rows).to_csv(OUT / "shape_sections.csv", index=False)


MEAS = ("NeuN_edge_sdc", "DAPI_edge_sdc", "ND_sdc", "NeuN_down", "NeuN_noise", "blocks")


def stats():
    D = pd.read_csv(OUT / "shape_sections.csv")
    D["slide"] = D.section.str[1]
    out = []
    for nm, d in D.groupby("set"):
        for m in MEAS + ("share_tip", "share_straight", "share_base"):
            if m not in d or d[m].isna().all():
                continue
            am = S.animal_means(d, m)
            r = dict(set=nm, measure=m, WT=am[am.genotype == "WT"][m].mean(), cKO=am[am.genotype == "cKO"][m].mean())
            if (am.imaging == "10x").any() and am[am.imaging == "10x"][m].notna().sum() >= 4:
                t = S.tests(am, m)
                r.update(diff_all=t["diff"], p_all=t["p"], p_10x=t["p_10x"])
            a2 = am[am.imaging == "20x"]
            w = a2[a2.genotype == "WT"][m].dropna()
            k = a2[a2.genotype == "cKO"][m].dropna()
            if len(w) == 1 and len(k) > 1:
                d2 = d[d.imaging == "20x"]
                n_above = sum(int((g[g.genotype == "cKO"][m] > g[g.genotype == "WT"][m].iloc[0]).sum()) for _, g in d2.groupby("slide")
                              if (g.genotype == "WT").any() and np.isfinite(g[g.genotype == "WT"][m].iloc[0]))
                r.update(wt_20x=w.iloc[0], cko_20x_min=k.min(), cko_20x_max=k.max(), p_ch_20x=crawford_howell(w.iloc[0], k.values)[1],
                         same_slide=f"{n_above}/{int(d2[d2.genotype == 'cKO'][m].notna().sum())}")
            out.append(r)
    o = pd.DataFrame(out)
    o.to_csv(OUT / "shape_stats.csv", index=False)
    with pd.option_context("display.width", 230):
        print(o.round(4).to_string(index=False))
    return o


# ------------------------------------------------------------------------------------------------ figure
def figure():
    import matplotlib.pyplot as plt
    from matplotlib.patches import Polygon
    S.FIG = FIGD
    D = pd.read_csv(OUT / "shape_sections.csv")
    crops = pd.read_csv(OUT / "crops_located.csv")
    fig = plt.figure(figsize=(7.1, 9.4))
    gs = fig.add_gridspec(3, 1, height_ratios=[2.6, 1.5, 1.5], hspace=0.62, left=0.08, right=0.98, top=0.955, bottom=0.05)
    ga = gs[0].subgridspec(1, 2, wspace=0.08)
    ccol = {"tip": "#8c510a", "straight": "#9a9a9a", "base": "#01665e"}
    img_axes = []
    for i, (id_, gt) in enumerate((("s3_3", "WT"), ("s3_5", "cKO"))):
        ax = fig.add_subplot(ga[i])
        img_axes.append(ax)
        s = CP.meta(id_)
        A, _ = CP.read(s)
        dp = down(A[2], 8)
        del A
        ax.imshow(dp, cmap="gray", vmin=np.percentile(dp, 1), vmax=np.percentile(dp, 99.5), interpolation="bilinear")
        T = J.strips(id_)
        kap, pn = column_shape(T, id_)
        cl = shape_class(kap)
        for c in CLASSES:
            m = (cl == c) & T["use"]
            ax.scatter(pn[m, 1] / 8, pn[m, 0] / 8, s=0.6, color=ccol[c], linewidths=0, rasterized=True)
        for _, c in crops[crops.section == id_].iterrows():
            ax.add_patch(Polygon(np.c_[[c[f"c{k}"] / 8 for k in range(4)], [c[f"r{k}"] / 8 for k in range(4)]], closed=True,
                                 fill=False, edgecolor="#ffc800", lw=0.9))
        ax.set_xticks([])
        ax.set_yticks([])
        ax.grid(False)
        ax.set_title(f"{'AB'[i]}  {gt} {id_}: border coloured by shape, curated crops in yellow", loc="left", fontsize=6.5,
                     fontweight="bold", color=S.COL[gt])
    from matplotlib.lines import Line2D
    fig.legend(handles=[Line2D([], [], color=ccol["tip"], lw=2, label="folium tip (R < 400 µm)"),
                        Line2D([], [], color=ccol["straight"], lw=2, label="straight (R > 400 µm)"),
                        Line2D([], [], color=ccol["base"], lw=2, label="fissure base (R < 400 µm)"),
                        Line2D([], [], color="#ffc800", lw=1, label="curated straight crop")],
               loc="upper center", bbox_to_anchor=(0.5, min(a.get_position().y0 for a in img_axes) - 0.002), ncol=4, fontsize=6)
    d20 = D[D.imaging == "20x"]
    pan = [("curated", "NeuN_edge_sdc", "C  Curated straight crops", d20),
           ("straight", "NeuN_edge_sdc", "D  Straight walls (all)", d20),
           ("tip", "NeuN_edge_sdc", "E  Folium tips", d20),
           ("curated", "DAPI_edge_sdc", "F  Curated crops: DAPI edge", d20),
           ("straight", "DAPI_edge_sdc", "G  Straight walls: DAPI edge", d20),
           ("tip", "DAPI_edge_sdc", "H  Folium tips: DAPI edge", d20)]
    for r in range(2):
        gr = gs[1 + r].subgridspec(1, 3, wspace=0.55)
        for c in range(3):
            st, m, ttl, dd = pan[3 * r + c]
            q = dd[dd.set == st]
            ax = fig.add_subplot(gr[c])
            S.group_dots(ax, q, m, ylabel=("NeuN" if m.startswith("NeuN") else "DAPI") + " edge SD, noise-corrected (µm)",
                         title=ttl, fmt="{:.1f}", pooled=True, test=False)
            am = S.animal_means(q, m)
            w = am[am.genotype == "WT"][m].iloc[0]
            p = crawford_howell(w, am[am.genotype == "cKO"][m].dropna().values)[1]
            y0, y1 = ax.get_ylim()
            ax.set_ylim(y0, y1 + 0.16 * (y1 - y0))
            ax.text(0.5, 0.98, f"C–H {S.fmt_p(p)}", transform=ax.transAxes, ha="center", va="top", fontsize=6, color=S.INK2)
    S.legend_groups(fig, y=0.997, litters=("20x",))
    FIGD.mkdir(parents=True, exist_ok=True)
    S.save(fig, "junction_shape", dpi=300)


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "run"
    {"locate": locate, "run": run, "stats": stats, "figure": figure}[cmd]()
