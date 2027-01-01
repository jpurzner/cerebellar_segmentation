"""
Per-section figures of the measured molecular-layer nuclei, every 20x section (2018 litter, 14 sections), 2026-12-15.

    python3 scripts/ml_nuclei_sections_figure.py            # all 14 -> figures/response/sections/
    python3 scripts/ml_nuclei_sections_figure.py s1_3 s3_1  # some
    python3 scripts/ml_nuclei_sections_figure.py sheet      # the contact sheet of all 14 overviews only
    python3 scripts/ml_nuclei_sections_figure.py full       # full-resolution overlays (JPEG) for zooming in

Each page: the whole section (DAPI) with every measured nucleus as a dot (NeuN+ nuclei of the core ML, coloured as in
R5f by the angle of the long axis to the local radial direction; round nuclei white), and six 150 um windows turned
so the EGL is at the top (two folium tips, two fissure bases, two straight stretches, spread over the section) with
NeuN (green) + DAPI (blue) and every ML nucleus outlined: measured nuclei in their class colour, all others
(NeuN-negative, or outside the core ML) grey. Lines: ML borders (white), the core-ML limits (dashed), radial field
lines (thin grey, tips/bases only for clarity: all windows). The nuclei, NeuN call and classes are those of the
pipeline tables (outputs/pipeline/quant/ml_radial/<id>.csv.gz): Cellpose on DAPI, NeuN+ = >= 30% of the nucleus
above 1.44x the local NeuN background.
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
import radial_method_figure as R  # noqa: E402

plt = S.plt
S.FIG = CP.ROOT / "figures/response/sections"
R.HALF_W, R.ABOVE, R.BELOW = 75.0, 80.0, 70.0        # 150 x 150 um windows (R.View reads these when built)
GREY = "#8a8a8a"
KINDS = (("tip", 2), ("base", 2), ("straight", 2))
CURVED_UM = 150.0                                  # radius below which a mid-ML point counts as a tip or a base
STRAIGHT_UM = 500.0


def sections():
    sec = pd.read_csv(CP.OUT / "sections.csv")
    sec = sec[sec.imaging == "20x"]
    order = sorted(sec.section, key=lambda s: (CP.meta(s)["genotype"] != "WT", CP.meta(s)["animal"], s))
    return order


def measured(T):
    return T[T.neun_positive & T.core & T.angle_lap_deg.notna()]


def pick_sites(P, min_sep_um=350.0):
    """two tips, two fissure bases, two straight stretches: mid-ML points (u ~ 0.5) whose window holds the EGL at the
    top and the IGL at the bottom and enough measured nuclei, spread out (each pick as far as possible from earlier ones)."""
    F, px = P["F"], P["px"]
    sc = P["fine_px"]
    div = np.nan_to_num(F["div"])
    ok = F["keep"] & (np.abs(F["U"] - 0.5) < 0.06) & np.isfinite(F["ny"]) & np.isfinite(F["nx"])
    masks = {"tip": ok & (div < -1 / CURVED_UM), "base": ok & (div > 1 / CURVED_UM), "straight": ok & (np.abs(div) < 1 / STRAIGHT_UM)}
    Tm = measured(P["T"])
    step = int(15 / MR.FINE)
    picks = []
    for kind, n_want in KINDS:
        ys, xs = np.nonzero(masks[kind])
        if not len(ys):
            continue
        _, first = np.unique((ys // step) * 100000 + xs // step, return_index=True)
        cands = []
        for k in first:
            V = R.View(P, (ys[k] * sc[0], xs[k] * sc[1]), (F["ny"][ys[k], xs[k]], F["nx"][ys[k], xs[k]]))
            i, j = V.to_view(Tm.r.to_numpy(), Tm.c.to_numpy())
            n = int(V.inside(i, j, margin=3).sum())
            if n < 12:
                continue
            cl = V.sample(F["L"], order=0, scale=sc)[::6, ::6]
            hh = cl.shape[0]
            if (cl[: hh // 5] == MR.EGL).mean() < 0.15 or (cl[-hh // 5:] == MR.IGL).mean() < 0.15:
                continue
            cands.append((n, ys[k] * sc[0], xs[k] * sc[1], V, float(1 / max(abs(div[ys[k], xs[k]]), 1e-9))))
        got = 0
        while cands and got < n_want:
            if picks:
                dist = np.array([min(np.hypot(c[1] - p[1], c[2] - p[2]) for p in picks) * px for c in cands])
                far = [c for c, d_ in zip(cands, dist) if d_ >= min_sep_um]
                pool = far or [cands[int(np.argmax(dist))]]
            else:
                pool = cands
            best = max(pool, key=lambda c: c[0]) if not picks else \
                max(pool, key=lambda c: (min(np.hypot(c[1] - p[1], c[2] - p[2]) for p in picks), c[0]))
            picks.append((best[0], best[1], best[2], best[3], best[4], kind))
            cands = [c for c in cands if np.hypot(c[1] - best[1], c[2] - best[2]) * px >= 120]
            got += 1
    return [(kind, V, radius) for (_, _, _, V, radius, kind) in picks]


def overview_frame(P, f=8):
    """the overview's crop in image pixels: (r0, c0, h, w), the tissue's bounding box plus 8 grid cells, h and w
    multiples of f."""
    A = P["A"]
    g = np.load(CP.OUT / f"{P['s']['id']}.npz")["grid_labels"]
    ys, xs = np.nonzero(g > 0)
    gr_, gc_ = P["grid_px"]
    r0, r1 = max((ys.min() - 8) * gr_, 0), min((ys.max() + 8) * gr_, A[2].shape[0])
    c0, c1 = max((xs.min() - 8) * gc_, 0), min((xs.max() + 8) * gc_, A[2].shape[1])
    return r0, c0, (int(r1) - int(r0)) // f * f, (int(c1) - int(c0)) // f * f


def overview(ax, P, meas_all, views, dot_s=4.5):
    px, A = P["px"], P["A"]
    f = 8
    r0, c0, h, w = overview_frame(P, f)
    sub = A[2][int(r0):int(r0) + h, int(c0):int(c0) + w]
    d = sub[:h, :w].reshape(h // f, f, w // f, f).mean((1, 3))
    t = d > np.percentile(d, 40)
    dd = np.clip((d - np.percentile(d[t], 1)) / (np.percentile(d[t], 99.5) - np.percentile(d[t], 1)), 0, 1)
    ax.imshow(dd * 0.55, cmap="gray", vmin=0, vmax=1, extent=(c0, c0 + w, r0 + h, r0), interpolation="lanczos")
    allq = meas_all.sample(frac=1.0, random_state=0)
    cols = [R.klass(a_, ec) for a_, ec in zip(allq.angle_lap_deg, allq.eccentricity)]
    ax.scatter(allq.c, allq.r, s=dot_s, c=cols, lw=0.15 if dot_s > 2 else 0, edgecolors="#111111", rasterized=True)
    boxes = []
    for kind, V, _ in views:
        cr, cc = V.native(np.array([0, 0, V.h, V.h, 0]), np.array([0, V.w, V.w, 0, 0]))
        ax.plot(cc, cr, color="white", lw=0.8)
        boxes.append((cr, cc))
    ax.set_xlim(c0, c0 + w)
    ax.set_ylim(r0 + h, r0)
    ax.plot([c0 + 0.04 * w, c0 + 0.04 * w + 500 / px], [r0 + 0.965 * h] * 2, color="white", lw=1.3, solid_capstyle="butt")
    bar = ax.text(c0 + 0.04 * w + 250 / px, r0 + 0.95 * h, "500 µm", color="white", fontsize=5.5, ha="center", va="bottom")
    ax.set_xticks([])
    ax.set_yticks([])
    number_boxes(ax, boxes, allq, px, avoid=[bar])


def number_boxes(ax, boxes, dots, px, avoid=()):
    """put each window's number just outside its box where the label covers no dot, no box and no other label.

    Tries points around the box centre (every 15 deg, 35-150 um beyond the box's half-width) and keeps the first
    best one: fewest dots under the label (with a 2 px margin), then nearest the box. Works in display units, so it
    sees the label's real size."""
    from matplotlib.path import Path as MPath
    from matplotlib.transforms import Bbox
    fig = ax.figure
    fig.canvas.draw()                                   # fixes the axes box (equal aspect) and gives a renderer
    rend = fig.canvas.get_renderer()
    D = ax.transData.transform(np.c_[dots.c.to_numpy(), dots.r.to_numpy()])
    panel = ax.get_window_extent(rend)
    taken = [t.get_window_extent(rend) for t in avoid]
    polys = [MPath(ax.transData.transform(np.c_[cc, cr])) for cr, cc in boxes]
    for k, (cr, cc) in enumerate(boxes, 1):
        ycen, xcen = cr[:4].mean(), cc[:4].mean()
        half = 0.5 * np.hypot(cr[1] - cr[0], cc[1] - cc[0])
        t = ax.text(xcen, ycen, str(k), color="white", fontsize=6, fontweight="bold", ha="center", va="center",
                    bbox=dict(boxstyle="round,pad=0.15", fc="black", ec="none", alpha=0.65))
        best = None
        for d_um in (35, 55, 80, 110, 150):
            for a in np.deg2rad(np.arange(0, 360, 15)):
                ty, tx = ycen + (half + d_um / px) * np.sin(a), xcen + (half + d_um / px) * np.cos(a)
                t.set_position((tx, ty))
                bb = t.get_window_extent(rend)
                bb = Bbox.from_extents(bb.x0 - 2, bb.y0 - 2, bb.x1 + 2, bb.y1 + 2)
                if bb.x0 < panel.x0 + 2 or bb.x1 > panel.x1 - 2 or bb.y0 < panel.y0 + 2 or bb.y1 > panel.y1 - 2:
                    continue
                if any(p.intersects_bbox(bb, filled=True) for p in polys):
                    continue
                if any(bb.overlaps(o) for o in taken):
                    continue
                n = int(((D[:, 0] > bb.x0) & (D[:, 0] < bb.x1) & (D[:, 1] > bb.y0) & (D[:, 1] < bb.y1)).sum())
                if best is None or n < best[0]:
                    best = (n, tx, ty, bb, d_um, np.rad2deg(a))
                if n == 0:
                    break
            if best is not None and best[0] == 0:
                break
        if best is None:                                # nothing outside fits: inside the box's top-left corner
            t.set_position((cc[0], cr[0]))
            taken.append(t.get_window_extent(rend))
            print(f"    window {k}: no free spot outside, number at the box corner", flush=True)
            continue
        t.set_position((best[1], best[2]))
        taken.append(best[3])
        print(f"    window {k}: number {half * px + best[4]:.0f} um from the box centre (box half-width {half * px:.0f} um), "
              f"{best[0]} dots under it", flush=True)


def outlines_all(ax, V, T):
    """every kept ML nucleus in the window: measured ones in their class colour, the rest grey."""
    from skimage.segmentation import find_boundaries
    lb = V.sample(V.P["lbl"], order=0)
    rgba = np.zeros(lb.shape + (4,))
    b = find_boundaries(lb, mode="inner") & (lb > 0)
    m = measured(T)
    col = {int(q.label): R.klass(q.angle_lap_deg, q.eccentricity) for q in m.itertuples()}
    shown = set(np.unique(lb[b])) - {0}
    kept = set(T.label.astype(int))
    for lab_ in shown:
        if lab_ not in kept:
            continue
        rgba[b & (lb == lab_)] = (*plt.matplotlib.colors.to_rgb(col.get(lab_, GREY)), 1.0)
    ax.imshow(rgba, interpolation="nearest")


def window_stats(V, T):
    m = measured(T)
    i, j = V.to_view(m.r.to_numpy(), m.c.to_numpy())
    m = m[V.inside(i, j)]
    e = m[m.eccentricity >= MR.ECC]
    return len(m), len(e), (e.angle_lap_deg < 30).mean() if len(e) else np.nan


def page(id_):
    P = R.prepare(id_)
    s, px, T = P["s"], P["px"], P["T"]
    meas_all = measured(T)
    ea = meas_all[meas_all.eccentricity >= MR.ECC]
    views = pick_sites(P)
    fig = plt.figure(figsize=(7.1, 8.6))
    gs = fig.add_gridspec(3, 3, height_ratios=[1.45, 1, 1], left=0.02, right=0.98, top=0.93, bottom=0.075, hspace=0.2, wspace=0.05)
    ax0 = fig.add_subplot(gs[0, :2])
    overview(ax0, P, meas_all, views)
    ax0.set_title(f"{id_}: {s['genotype']}, mouse {s['animal']}", loc="left", fontweight="bold", fontsize=7.5)
    # the numbers
    axt = fig.add_subplot(gs[0, 2])
    axt.axis("off")
    kept_ml = len(T)
    core = T[T.core]
    lines = [("ML nuclei kept", f"{kept_ml:,}"),
             ("NeuN+ (all ML)", f"{T.neun_positive.mean():.0%}"),
             ("core-ML nuclei", f"{len(core):,}"),
             ("NeuN+ (core)", f"{core.neun_positive.mean():.0%}"),
             ("measured (core NeuN+, radial known)", f"{len(meas_all):,}"),
             ("not elongated", f"{1 - len(ea) / max(len(meas_all), 1):.0%}"),
             ("elongated: radial < 30°", f"{(ea.angle_lap_deg < 30).mean():.0%}"),
             ("elongated: oblique 30–60°", f"{((ea.angle_lap_deg >= 30) & (ea.angle_lap_deg <= 60)).mean():.0%}"),
             ("elongated: tangential > 60°", f"{(ea.angle_lap_deg > 60).mean():.0%}")]
    y = 0.98
    for k, v in lines:
        axt.text(0.02, y, k, fontsize=6, color=S.INK2, va="top", transform=axt.transAxes)
        axt.text(0.98, y, v, fontsize=6, color=S.INK, va="top", ha="right", fontweight="bold", transform=axt.transAxes)
        y -= 0.075
    y -= 0.03
    axt.text(0.02, y, "Windows (white boxes, numbered):", fontsize=6, color=S.INK2, va="top", transform=axt.transAxes)
    y -= 0.075
    for k, (kind, V, radius) in enumerate(views, 1):
        n, ne, rs = window_stats(V, T)
        rt = f"radius {radius:.0f} µm" if kind != "straight" else "straight"
        axt.text(0.02, y, f"{k}  {kind}, {rt}: {n} measured, {ne} elongated, {rs:.0%} radial" if ne else
                 f"{k}  {kind}, {rt}: {n} measured, none elongated", fontsize=5.6, color=S.INK2, va="top", transform=axt.transAxes)
        y -= 0.068
    for k, (kind, V, radius) in enumerate(views, 1):
        ax = fig.add_subplot(gs[1 + (k - 1) // 3, (k - 1) % 3])
        R.show(ax, V, None, "merge")
        R.field_lines(ax, V, spacing_um=10.0, lw=0.35)
        R.borders(ax, V)
        R.core_lines(ax, V)
        outlines_all(ax, V, T)
        ax.set_xlim(0, V.w)
        ax.set_ylim(V.h, 0)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.text(4, 4, f"{k}  {kind}", color="white", fontsize=6, fontweight="bold", va="top", ha="left")
        ax.plot([V.w - 6 - 25 / px, V.w - 6], [V.h - 7] * 2, color="white", lw=1.2, solid_capstyle="butt")
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    hs = [Patch(fc=R.RADIAL_C, ec="0.3", lw=0.3, label="radial, < 30°"), Patch(fc=R.OBLIQUE_C, ec="0.3", lw=0.3, label="oblique, 30–60°"),
          Patch(fc=R.TANG_C, ec="0.3", lw=0.3, label="tangential, > 60°"), Patch(fc=R.ROUND_C, ec="0.3", lw=0.3, label="not elongated"),
          Patch(fc=GREY, ec="0.3", lw=0.3, label="not measured (outlines only)"),
          Line2D([], [], color="0.35", lw=1.0, label="ML borders"), Line2D([], [], color="0.35", lw=0.8, ls=(0, (2.5, 2)), label="core-ML limits")]
    fig.legend(handles=hs, loc="upper center", ncol=7, bbox_to_anchor=(0.5, 0.985), fontsize=5.6, handlelength=1.2, columnspacing=0.9, frameon=False)
    fig.text(0.5, 0.004,
             f"P7 sagittal section {id_} (20x, 0.51 µm/px). Top: every measured nucleus as a dot: NeuN+ nuclei of the core ML (≥ 8 µm from the EGL, ≥ 15 µm from the IGL) where the radial\n"
             "direction is defined, elongated ones (eccentricity ≥ 0.85) coloured by the angle of their long axis to the local radial direction (field line of a Laplace field across the ML),\n"
             "round ones white; bar 500 µm. 1–6: 150 µm windows turned so the EGL is at the top (folium tips and fissure bases: mid-ML radius < 150 µm; straight: > 500 µm), NeuN green,\n"
             "DAPI blue, each at the section's own display range; outlines, every kept ML nucleus (Cellpose on DAPI): measured ones in their class colour, all others grey (NeuN-negative:\n"
             "< 30% of the nucleus above 1.44x the local NeuN background, or outside the core ML); thin grey lines, radial field lines; bar 25 µm.",
             ha="center", va="bottom", fontsize=5.4, color=S.INK2)
    probs = S.save(fig, f"ml_nuclei_{id_}", dpi=250)
    for pr in probs:
        print("   ", id_, pr, flush=True)
    row = dict(section=id_, genotype=s["genotype"], mouse=s["animal"], ml_kept=kept_ml, neun_pos_all=round(T.neun_positive.mean(), 3),
               core=len(core), neun_pos_core=round(core.neun_positive.mean(), 3), measured=len(meas_all),
               not_elongated=round(1 - len(ea) / max(len(meas_all), 1), 3), radial_of_elong=round((ea.angle_lap_deg < 30).mean(), 3),
               tangential_of_elong=round((ea.angle_lap_deg > 60).mean(), 3), windows=";".join(k for k, _, _ in views), layout_problems=len(probs))
    print(row, flush=True)
    return row


def sheet():
    """all 14 overviews on one page, WT first."""
    ids = sections()
    fig = plt.figure(figsize=(7.1, 8.2))
    gs = fig.add_gridspec(4, 4, left=0.01, right=0.99, top=0.955, bottom=0.06, hspace=0.22, wspace=0.04)
    for k, id_ in enumerate(ids):
        P = R.prepare(id_)
        T = P["T"]
        m = measured(T)
        e = m[m.eccentricity >= MR.ECC]
        ax = fig.add_subplot(gs[k // 4, k % 4])
        overview(ax, P, m, [], dot_s=1.2)
        for txt in ax.texts:
            txt.set_fontsize(4.5)
        ax.set_title(f"{id_} {P['s']['genotype']} ({P['s']['animal'][-1]}): {1 - len(e) / len(m):.0%} round, {(e.angle_lap_deg < 30).mean():.0%} radial",
                     loc="left", fontsize=5.6, fontweight="bold")
        del P
    from matplotlib.patches import Patch
    hs = [Patch(fc=R.RADIAL_C, ec="0.3", lw=0.3, label="radial, < 30°"), Patch(fc=R.OBLIQUE_C, ec="0.3", lw=0.3, label="oblique, 30–60°"),
          Patch(fc=R.TANG_C, ec="0.3", lw=0.3, label="tangential, > 60°"), Patch(fc=R.ROUND_C, ec="0.3", lw=0.3, label="not elongated")]
    fig.legend(handles=hs, loc="upper center", ncol=4, bbox_to_anchor=(0.5, 0.995), fontsize=6, handlelength=1.2, frameon=False)
    fig.text(0.5, 0.004, "The 14 sections of the 20x litter (WT mouse 2018-3 first, then the cKO mice 2018-1, -2, -4, -5; number in brackets = mouse). Dots: NeuN+ nuclei of the core ML,\n"
             "coloured by the angle of the long axis to the local radial direction (elongated nuclei, eccentricity ≥ 0.85) or white (not elongated). Title: share not elongated; share of the\n"
             "elongated that are radial. Bar 500 µm. Sections are shown as imaged (not turned or scaled to each other).", ha="center", va="bottom", fontsize=5.4, color=S.INK2)
    probs = S.save(fig, "ml_nuclei_all_sections", dpi=300)
    print("sheet layout problems:", probs)


def full(id_, out_dir=None):
    """the whole ML region at native resolution as a JPEG: NeuN green + DAPI blue, every kept ML nucleus outlined
    (measured: class colour; others grey), ML borders white. For zooming in, not for print."""
    from PIL import Image
    from skimage.segmentation import find_boundaries
    out_dir = out_dir or (S.FIG / "full")
    out_dir.mkdir(parents=True, exist_ok=True)
    P = R.prepare(id_)
    A, px, T, lbl = P["A"], P["px"], P["T"], P["lbl"]
    g = np.load(CP.OUT / f"{id_}.npz")["grid_labels"]
    ys, xs = np.nonzero(g == 3)
    gr_, gc_ = P["grid_px"]
    r0, r1 = max(int((ys.min() - 6) * gr_), 0), min(int((ys.max() + 6) * gr_), A[2].shape[0])
    c0, c1 = max(int((xs.min() - 6) * gc_), 0), min(int((xs.max() + 6) * gc_), A[2].shape[1])
    sl = (slice(r0, r1), slice(c0, c1))
    tis = g > 0
    def disp(a):
        v = a[::4, ::4][ndi.zoom(tis, (a[::4, ::4].shape[0] / tis.shape[0], a[::4, ::4].shape[1] / tis.shape[1]), order=0)[:a[::4, ::4].shape[0], :a[::4, ::4].shape[1]] > 0]
        lo, hi = np.percentile(v, 0.5), np.percentile(v, 99.7)
        return np.clip((a[sl].astype(np.float32) - lo) / (hi - lo), 0, 1)
    nn, dd = disp(A[1]), disp(A[2])
    rgb = dd[..., None] * np.array(plt.matplotlib.colors.to_rgb(R.DAPI), np.float32) + nn[..., None] * np.array(plt.matplotlib.colors.to_rgb(R.NEUN), np.float32)
    rgb = np.clip(rgb, 0, 1)
    lb = lbl[sl]
    b = find_boundaries(lb, mode="inner") & (lb > 0)
    m = measured(T)
    kept = np.zeros(int(lbl.max()) + 1, bool)
    kept[T.label.astype(int)] = True
    colour = np.zeros((int(lbl.max()) + 1, 3), np.float32)
    colour[:] = plt.matplotlib.colors.to_rgb(GREY)
    for q in m.itertuples():
        colour[int(q.label)] = plt.matplotlib.colors.to_rgb(R.klass(q.angle_lap_deg, q.eccentricity))
    bb = b & kept[lb]
    rgb[bb] = colour[lb[bb]]
    import ml_nuclei as MN
    Ln = (MN.native_labels(g, A[2].shape, px, corner=True) == 3)[sl]
    edge = Ln ^ ndi.binary_erosion(Ln)
    rgb[edge] = (1.0, 1.0, 1.0)
    Image.fromarray((rgb * 255).astype(np.uint8)).save(out_dir / f"ml_nuclei_{id_}_full.jpg", quality=88)
    print(id_, "full", rgb.shape, flush=True)


if __name__ == "__main__":
    args = sys.argv[1:]
    S.FIG.mkdir(parents=True, exist_ok=True)
    if args == ["sheet"]:
        sheet()
    elif args[:1] == ["full"]:
        for id_ in (args[1:] or sections()):
            full(id_)
    else:
        rows = pd.DataFrame([page(i) for i in (args or sections())])
        csv = S.FIG / "ml_nuclei_sections.csv"
        if args and csv.exists():                   # some sections: replace their rows, keep the others in order
            old = pd.read_csv(csv).set_index("section")
            new = rows.set_index("section")
            rows = pd.concat([old.drop(index=[x for x in new.index if x in old.index]), new])
            rows = rows.loc[[x for x in old.index] + [x for x in new.index if x not in old.index]].reset_index()
        rows.to_csv(csv, index=False)
