"""
R5f: how the radial alignment of ML nuclei is measured, on example IF images (2026-12-15; the user: "we need a couple
example if images showing how we measure the radial alignment", then "i would show it around the outside of the
folia it is more striking").

WT s1_3 and cKO s3_1 (2026-12-15, the user: "we are going to need a more similar cko slide"). s3_1 is the cKO section
most like s1_3 in shape (section_similarity.py: mean Dice of tissue, IGL and white matter after centring, scaling to the
same area and the best turn; s1_5 0.617, s1_2 0.614, s3_1 0.613, s1_4 0.606; the other WT sections 0.73-0.79) that has
a usable tip (s1_5 and s1_2 have none); it is also the closest in size (0.93 of s1_3's area) and orientation (8 deg;
s1_4 is turned 33 deg). Its differences from s1_3 are typical of the mice (current numbers in
figures/response/R5_legends_and_response.md; the run prints them).
It is on slide 3, not slide 1. Earlier versions (slide 2; s1_3 + s1_4) are in outputs/pipeline/backup_Q4_with10x_2026-12-15. Per section, a 200 x 190 um
window round a folium tip, turned so the tip points up (the raw image resampled at its own pixel size; v1, windows
where the surface already faced up, is in outputs/pipeline/backup_Q4_with10x_2026-12-15):
  A  DAPI + NeuN;
  B  the layers and the radial direction: the EGL/ML and ML/IGL borders and the field lines of the Laplace field
     across the ML (ml_radial.py), which leave the EGL and reach the IGL at right angles and fan out round the tip;
  C  the measured nuclei: NeuN+ nuclei of the core ML (>= 8 um from the EGL, >= 15 um from the IGL), outlined
     (Cellpose, cut to the DAPI nucleus) and coloured by the angle of their long axis to the local field line:
     elongated (eccentricity >= 0.85) within 30 deg radial, 30-60 deg oblique, > 60 deg tangential; round nuclei grey;
  D  a 24 um zoom (box in C): long axis (solid), the field line through the nucleus (dashed) and the angle between them.

Tip choice (automatic): mid-ML points of curved ML (radius < 200 um) at a folium tip; windows with EGL at the top,
IGL at the bottom, <= 2 % clipped DAPI, >= MIN_NUC core NeuN+ nuclei of which >= MIN_ELONG elongated, and a share of radial
elongated nuclei within 0.1 of the section's own share at folium tips, and >= 90 % of its elongated nuclei on field
lines that run from the top of the window down (one tip, not a neighbouring folium as well). WT: the window whose
field lines fan most (SD of the field direction over its elongated nuclei); cKO: of the windows whose fan is within
8 deg of the WT's (a similar tip) and whose radial share is within 0.05 of the section's at tips, the clearest fan. Zoom: a radial elongated nucleus on the flank, where radial
is tilted, next to a non-radial one if there is one.

    python3 scripts/radial_method_figure.py      # -> figures/response/R5f_radial_method.png|pdf|svg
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

plt = S.plt
S.FIG = CP.ROOT / "figures/response"
NEUN, DAPI = "#3fbf4a", "#4f8dff"
RADIAL_C, OBLIQUE_C, TANG_C, ROUND_C, FIELD_C = "#3fbf4a", "#4f9dff", "#ff5ad1", "#f2f2f2", "#d4d4d4"
# oblique was yellow (#ffd23f), too close to the radial green; blue passes the colour-blind check against green and magenta
# (dataviz validate_palette, dark surface, all pairs). Not elongated: white (was grey, lost on the DAPI); most cKO nuclei are round. Field lines moved from light blue to light grey so they do not read as oblique.
HALF_W, ABOVE, BELOW = 100.0, 105.0, 85.0          # um: window half-width; above / below the mid-ML tip point
ZOOM_UM = 24.0
MAX_R = 200.0                                      # um: curved enough to count as a tip
MIN_NUC, MIN_ELONG = 20, 8                         # per window; was 25 / 10 before the local-background NeuN call (2026-12-15), which calls ~20% fewer NeuN+ here
ROWS = (("s1_3", "WT"), ("s3_1", "cKO"))     # see the module notes


def klass(angle, ecc):
    if ecc < MR.ECC:
        return ROUND_C
    return RADIAL_C if angle < 30 else OBLIQUE_C if angle <= 60 else TANG_C


def prepare(id_):
    import cellpose_ml as CPL
    import ml_nuclei as MN
    s = CP.meta(id_)
    px = s["px"]
    A, _ = CP.read(s)
    lab = np.load(CP.OUT / f"{id_}.npz")["grid_labels"]
    _, _, lbl = MN.pipeline_instances(id_, A, lab, px)               # the pipeline's objects (the tables' label ids)
    d_igl, d_egl, _, _ = MN.fields_from_labels(lab, MN.PRM_CP2, 1.0)   # distances to the label edges, as the tables
    F = MR.section_field(id_)
    T = pd.read_csv(MR.OUTR / f"{id_}.csv.gz")
    T["core"] = (T.d_igl_um >= 15) & (T.d_egl_um >= 8)
    kr, kc = MR.fine_per_px(id_)                                     # fine cells per image pixel (corner-aligned grids)
    fy, fx = T.r * kr, T.c * kc
    T["fr"] = ndi.map_coordinates(np.nan_to_num(F["ny"]), [fy, fx], order=0)
    T["fc"] = ndi.map_coordinates(np.nan_to_num(F["nx"]), [fy, fx], order=0)
    return dict(s=s, px=px, A=A, lbl=lbl, d_igl=d_igl, d_egl=d_egl, F=F, T=T, G=MN.G,
                fine_px=(1 / kr, 1 / kc), grid_px=(MR.UP / kr, MR.UP / kc))   # image px per fine / per grid cell (rows, cols)


class View:
    """a window turned so that direction d (row, col; EGL -> IGL) points down; output pixels = native pixels in size.
    Output (i, j) <- native centre + (i - i0) * d + (j - j0) * p, p = (-d_col, d_row) (a rotation, not a mirror)."""

    def __init__(self, P, centre, d):
        self.P, self.px = P, P["px"]
        self.c0 = np.asarray(centre, float)
        self.d = np.asarray(d, float) / np.hypot(*d)
        self.p = np.array([-self.d[1], self.d[0]])
        self.h, self.w = int(round((ABOVE + BELOW) / self.px)), int(round(2 * HALF_W / self.px))
        self.i0, self.j0 = ABOVE / self.px, HALF_W / self.px

    def native(self, i, j):
        i, j = np.asarray(i, float), np.asarray(j, float)
        return (self.c0[0] + (i - self.i0) * self.d[0] + (j - self.j0) * self.p[0],
                self.c0[1] + (i - self.i0) * self.d[1] + (j - self.j0) * self.p[1])

    def to_view(self, r, c):
        v = np.stack([np.asarray(r, float) - self.c0[0], np.asarray(c, float) - self.c0[1]])
        return self.i0 + self.d @ v, self.j0 + self.p @ v          # (i, j)

    def vec(self, vr, vc):
        """a direction (row, col) in the view frame."""
        return self.d[0] * vr + self.d[1] * vc, self.p[0] * vr + self.p[1] * vc

    def sample(self, img, order=1, scale=1.0, cval=0.0, box=None):
        """img on a grid of `scale` native px per cell (a number, or (rows, cols)), sampled on the view (or on
        box = (i0, i1, j0, j1) of it)."""
        i0, i1, j0, j1 = box or (0, self.h, 0, self.w)
        ii, jj = np.mgrid[i0:i1, j0:j1].astype(float)
        r, c = self.native(ii, jj)
        sr, sc = scale if np.ndim(scale) else (scale, scale)
        return ndi.map_coordinates(img, [r / sr, c / sc], order=order, mode="constant", cval=cval)

    def inside(self, i, j, margin=0):
        return (i >= margin) & (i < self.h - margin) & (j >= margin) & (j < self.w - margin)


def choose_tip(P, like=None):
    px, F, T, A = P["px"], P["F"], P["T"], P["A"]
    sc = P["fine_px"]
    ks = T[T.neun_positive & T.core & T.angle_lap_deg.notna() & (T.eccentricity >= MR.ECC) & (T.shape_class == "curved") & (T.curve_kind == "tip")]
    target = (ks.angle_lap_deg < 30).mean()
    cand = F["keep"] & (np.abs(F["U"] - 0.5) < 0.06) & (np.nan_to_num(F["div"]) < -1 / MAX_R)
    ys, xs = np.nonzero(cand)
    step = int(15 / MR.FINE)
    _, first = np.unique((ys // step) * 100000 + xs // step, return_index=True)
    Tm = T[T.neun_positive & T.core & T.angle_lap_deg.notna()]
    out = []
    for k in first:
        d = (F["ny"][ys[k], xs[k]], F["nx"][ys[k], xs[k]])
        if not np.isfinite(d[0] + d[1]):
            continue
        V = View(P, (ys[k] * sc[0], xs[k] * sc[1]), d)
        i, j = V.to_view(Tm.r.to_numpy(), Tm.c.to_numpy())
        k_ = Tm[V.inside(i, j, margin=5)]
        e = k_[k_.eccentricity >= MR.ECC]
        if len(k_) < MIN_NUC or len(e) < MIN_ELONG:
            continue
        share = (e.angle_lap_deg < 30).mean()
        if abs(share - target) > 0.1:
            continue
        cl = V.sample(F["L"], order=0, scale=sc)[::8, ::8]
        hh = cl.shape[0]
        if (cl[: hh // 5] == MR.EGL).mean() < 0.25 or (cl[-hh // 5:] == MR.IGL).mean() < 0.25:
            continue
        if (V.sample(A[2], order=0)[::4, ::4] >= 4095).mean() > 0.02:
            continue
        fr, fc = V.vec(e.fr.to_numpy(), e.fc.to_numpy())
        if (fr > 0.3).mean() < 0.9:                       # one tip: field lines run down the window
            continue
        tilt = np.degrees(np.arctan2(fc, fr))
        out.append((float(np.std(tilt)), len(k_), V, share, float(1 / abs(F["div"][ys[k], xs[k]]))))
    if like is None:
        out.sort(key=lambda t: (-t[0], -t[1]))         # the clearest fan
    else:                                              # a fan like `like` (within 8 deg) and a radial share like the section's (within 0.05): the clearest fan
        near = [t for t in out if abs(t[0] - like) <= 8.0 and abs(t[3] - target) <= 0.05]
        if near:
            near.sort(key=lambda t: (-t[0], -t[1]))
            return near[0], target, len(out)
        out.sort(key=lambda t: (abs(t[0] - like), -t[1]))
    return out[0], target, len(out)


def choose_zoom(V, T):
    h = ZOOM_UM / 2 / V.px
    k = T[T.neun_positive & T.core & T.angle_lap_deg.notna() & (T.eccentricity >= MR.ECC)].copy()
    k["i"], k["j"] = V.to_view(k.r.to_numpy(), k.c.to_numpy())
    k = k[V.inside(k.i, k.j, margin=h + 2)]
    fr, fc = V.vec(k.fr.to_numpy(), k.fc.to_numpy())
    k["tilt"] = np.abs(np.degrees(np.arctan2(fc, fr)))
    rad, off = k[k.angle_lap_deg < 30], k[k.angle_lap_deg >= 30]
    rad = rad[rad.tilt >= 20] if (rad.tilt >= 20).any() else rad
    best = None
    for _, a in rad.sort_values("tilt", ascending=False).iterrows():
        if len(off):
            dd = np.hypot(off.i - a.i, off.j - a.j) * V.px
            j = int(np.argmin(dd.to_numpy()))
            if dd.iloc[j] < ZOOM_UM * 0.75:
                b = off.iloc[j]
                return (a.i + b.i) / 2, (a.j + b.j) / 2, [a.label, b.label]
        best = best or (a.i, a.j, [a.label])
    return best


def show(ax, V, box, mode):
    A = V.P["A"]
    d = V.sample(A[2], box=box)
    t = d > np.percentile(d, 20)
    lo, hi = np.percentile(d[t], 0.5), np.percentile(d[t], 99.7)
    dd = np.clip((d - lo) / (hi - lo), 0, 1)
    if mode == "merge":
        n = V.sample(A[1], box=box)
        nn = np.clip((n - np.percentile(n, 1)) / (np.percentile(n, 99.7) - np.percentile(n, 1)), 0, 1)
        rgb = dd[..., None] * np.array(plt.matplotlib.colors.to_rgb(DAPI)) + nn[..., None] * np.array(plt.matplotlib.colors.to_rgb(NEUN))
        ax.imshow(np.clip(rgb, 0, 1), interpolation="lanczos")
    else:
        ax.imshow(dd * 0.75, cmap="gray", vmin=0, vmax=1, interpolation="lanczos")


def borders(ax, V):
    F = V.P["F"]
    sc = V.P["fine_px"]
    valid = V.sample((F["keep"] | (F["L"] == MR.EGL) | (F["L"] == MR.IGL)).astype(float), order=0, scale=sc) > 0.5
    U = V.sample(np.nan_to_num(F["U"], nan=0.0), order=1, scale=sc)
    ax.contour(np.where(valid, U, np.nan), levels=[0.03, 0.97], colors="white", linewidths=0.9)


def core_lines(ax, V):
    g = V.P["grid_px"]
    for a, lv in ((V.P["d_egl"], 8), (V.P["d_igl"], 15)):
        ax.contour(V.sample(ndi.gaussian_filter(a, 0.7), order=1, scale=g, cval=np.nan), levels=[lv], colors="white", linewidths=0.6,
                   linestyles=[(0, (2.5, 2))], alpha=0.85)


def field_lines(ax, V, spacing_um=8.0, lw=0.5):
    F = V.P["F"]
    sc = V.P["fine_px"]
    r, c = V.native(np.array([0, 0, V.h, V.h]), np.array([0, V.w, 0, V.w]))
    box = (int(r.min() / sc[0]), int(r.max() / sc[0]) + 1, int(c.min() / sc[1]), int(c.max() / sc[1]) + 1)
    for ln in MR.trace(F, MR.seeds_on(F, spacing_um=spacing_um, box=box)):
        i, j = V.to_view(ln[:, 0] * sc[0], ln[:, 1] * sc[1])
        ax.plot(j, i, color=FIELD_C, lw=lw, alpha=0.75)


def outlines(ax, V, rows, box=None):
    from skimage.segmentation import find_boundaries
    lb = V.sample(V.P["lbl"], order=0, box=box)
    rgba = np.zeros(lb.shape + (4,))
    b = find_boundaries(lb, mode="inner") & (lb > 0)
    for _, q in rows.iterrows():
        rgba[b & (lb == q.label)] = (*plt.matplotlib.colors.to_rgb(klass(q.angle_lap_deg, q.eccentricity)), 1.0)
    ax.imshow(rgba, interpolation="nearest")


def axis_dir(V, q):
    a = np.array(V.vec(np.cos(q.orientation), np.sin(q.orientation)))
    f = np.array(V.vec(q.fr, q.fc))
    return a / np.hypot(*a), f / np.hypot(*f)


def zoom_panel(ax4, V, meas, zb, zl, px, hz, log, id_):
    """the close-up: outlines, long axis (white), field line through the nucleus (dashed) and the angle between them."""
    from matplotlib.patches import Arc
    show(ax4, V, zb, "merge")
    zn = meas[(meas.i > zb[0]) & (meas.i < zb[1]) & (meas.j > zb[2]) & (meas.j < zb[3])]
    outlines(ax4, V, zn, box=zb)
    for _, q in zn[zn.label.isin(zl)].iterrows():
        a, f = axis_dir(V, q)
        if a @ f < 0:
            a = -a
        ci, cj = q.i - zb[0], q.j - zb[2]
        La, Lf = q.major_um / px / 2 * 1.25, q.major_um / px / 2 * 1.35
        ax4.plot([cj - La * a[1], cj + La * a[1]], [ci - La * a[0], ci + La * a[0]], color="white", lw=1.1)
        ax4.plot([cj - Lf * f[1], cj + Lf * f[1]], [ci - Lf * f[0], ci + Lf * f[0]], color=FIELD_C, lw=1.1, ls=(0, (3, 2)))
        th_f, th_a = np.degrees(np.arctan2(f[0], f[1])), np.degrees(np.arctan2(a[0], a[1]))
        lo, hi = sorted([th_f, th_a])
        if hi - lo > 180:
            lo, hi = hi, lo + 360
        rad = q.major_um / px * 0.42
        ax4.add_patch(Arc((cj, ci), 2 * rad, 2 * rad, angle=0, theta1=lo, theta2=hi, color="white", lw=0.8))
        mid = np.radians((lo + hi) / 2)
        tx = np.clip(cj + 1.7 * rad * np.cos(mid), 5, 2 * hz - 5)
        ty = np.clip(ci + 1.7 * rad * np.sin(mid), 5, 2 * hz - 8)
        ax4.text(tx, ty, f"{q.angle_lap_deg:.0f}°", color="white", fontsize=6, fontweight="bold", ha="center", va="center")
        log.append(dict(section=id_, label=int(q.label), ecc=round(q.eccentricity, 3), angle=round(q.angle_lap_deg, 1)))
    ax4.plot([3, 3 + 5 / px], [2 * hz - 3] * 2, color="white", lw=1.3, solid_capstyle="butt")


def whole_section(ax, P, V, meas_all):
    """the whole section: DAPI (grey, 4 um px), the measured NeuN+ nuclei as dots by class, the turned tip window."""
    px, A = P["px"], P["A"]
    g = np.load(CP.OUT / f"{P['s']['id']}.npz")["grid_labels"]
    ys, xs = np.nonzero(g > 0)
    pad = 30
    gr_, gc_ = P["grid_px"]
    r0, r1 = max((ys.min() - pad // 4) * gr_, 0), min((ys.max() + pad // 4) * gr_, A[2].shape[0])
    c0, c1 = max((xs.min() - pad // 4) * gc_, 0), min((xs.max() + pad // 4) * gc_, A[2].shape[1])
    f = 8
    d = A[2][int(r0):int(r1)][:: f, :: f][:, int(c0) // f:int(c1) // f + 1].astype(float) if False else None
    sub = A[2][int(r0):int(r1), int(c0):int(c1)]
    h, w = sub.shape[0] // f * f, sub.shape[1] // f * f
    d = sub[:h, :w].reshape(h // f, f, w // f, f).mean((1, 3))
    t = d > np.percentile(d, 40)
    dd = np.clip((d - np.percentile(d[t], 1)) / (np.percentile(d[t], 99.5) - np.percentile(d[t], 1)), 0, 1)
    ax.imshow(dd * 0.55, cmap="gray", vmin=0, vmax=1, extent=(c0, c0 + w, r0 + h, r0), interpolation="lanczos")
    # every measured nucleus as an equal dot, drawn in one mixed order, so dot area follows the counts of each class
    allq = meas_all.sample(frac=1.0, random_state=0)
    cols = [klass(a_, ec) for a_, ec in zip(allq.angle_lap_deg, allq.eccentricity)]
    ax.scatter(allq.c, allq.r, s=4.5, c=cols, lw=0.15, edgecolors="#111111", rasterized=True)
    cr, cc = V.native(np.array([0, 0, V.h, V.h, 0]), np.array([0, V.w, V.w, 0, 0]))
    ax.plot(cc, cr, color="white", lw=0.9)
    # the box's label at the corner with the fewest nuclei round it
    near = [int((np.hypot(meas_all.r - cr[k], meas_all.c - cc[k]) < 120 / px).sum()) for k in range(4)]
    k = int(np.argmin(near))
    out = np.array([cr[k] - cr[:4].mean(), cc[k] - cc[:4].mean()])
    out = out / np.hypot(*out) * 45 / px
    ax.set_xlim(c0, c0 + w)
    ax.set_ylim(r0 + h, r0)
    ax.plot([c0 + 0.05 * w, c0 + 0.05 * w + 500 / px], [r0 + 0.96 * h] * 2, color="white", lw=1.4, solid_capstyle="butt")
    ax.text(c0 + 0.05 * w + 250 / px, r0 + 0.945 * h, "500 µm", color="white", fontsize=5.5, ha="center", va="bottom")
    # keep the label inside the panel, clear of the scale bar at the bottom
    return (float(np.clip(cr[k] + out[0], r0 + 0.04 * h, r0 + 0.88 * h)), float(np.clip(cc[k] + out[1], c0 + 0.03 * w, c0 + 0.97 * w)))


def main():
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Rectangle
    fig = plt.figure(figsize=(7.1, 6.35))
    outer = fig.add_gridspec(1, 2, left=0.02, right=0.985, top=0.9, bottom=0.135, wspace=0.07)
    log = []
    like = None
    letters = ("ABCD", "EFGH")
    for col, (id_, g) in enumerate(ROWS):
        P = prepare(id_)
        T, px = P["T"], P["px"]
        (spread, n_win, V, share, radius), target, n_ok = choose_tip(P, like)
        like = spread if like is None else like
        meas_all = T[T.neun_positive & T.core & T.angle_lap_deg.notna()]
        i_all, j_all = V.to_view(T.r.to_numpy(), T.c.to_numpy())
        T = T.assign(i=i_all, j=j_all)
        meas = T[T.neun_positive & T.core & T.angle_lap_deg.notna() & V.inside(T.i, T.j)]
        e = meas[meas.eccentricity >= MR.ECC]
        ea = meas_all[meas_all.eccentricity >= MR.ECC]
        zi, zj, zl = choose_zoom(V, T)
        hz = ZOOM_UM / 2 / px
        inner = outer[0, col].subgridspec(2, 3, height_ratios=[3.0, 1.0], hspace=0.24, wspace=0.05)
        L = letters[col]
        # the whole section
        ax0 = fig.add_subplot(inner[0, :])
        corner = whole_section(ax0, P, V, meas_all)
        ax0.text(corner[1], corner[0], L[1], color="white", fontsize=6.5, fontweight="bold", ha="center", va="center")
        ax0.set_title(f"{L[0]}  {g} ({id_}): every measured NeuN+ nucleus", loc="left", fontweight="bold")
        ax0.text(1.0, -0.012, f"{len(meas_all):,} NeuN+ nuclei in the core ML: {1 - len(ea) / len(meas_all):.0%} not elongated; of the elongated, {(ea.angle_lap_deg < 30).mean():.0%} radial",
                 transform=ax0.transAxes, fontsize=5.5, color=S.INK2, va="top", ha="right")
        # the tip window: IF, then measured nuclei with field lines
        ax1, ax2, ax3 = (fig.add_subplot(inner[1, k]) for k in range(3))
        show(ax1, V, None, "merge")
        show(ax2, V, None, "dapi")
        field_lines(ax2, V, lw=0.4)
        borders(ax2, V)
        outlines(ax2, V, meas)
        for _, q in e.iterrows():
            a, _ = axis_dir(V, q)
            Lh = q.major_um / px / 2
            ax2.plot([q.j - Lh * a[1], q.j + Lh * a[1]], [q.i - Lh * a[0], q.i + Lh * a[0]], color=klass(q.angle_lap_deg, q.eccentricity), lw=0.6)
        ax2.add_patch(Rectangle((zj - hz, zi - hz), 2 * hz, 2 * hz, fill=False, ec="white", lw=0.8))
        ax2.text(zj - hz + 2, zi - hz + 2, L[3], color="white", fontsize=5.5, fontweight="bold", va="top", ha="left")
        ax1.plot([6, 6 + 50 / px], [V.h - 8] * 2, color="white", lw=1.3, solid_capstyle="butt")
        zb = (int(round(zi - hz)), int(round(zi - hz)) + int(2 * hz), int(round(zj - hz)), int(round(zj - hz)) + int(2 * hz))
        zoom_panel(ax3, V, meas, zb, zl, px, hz, log, id_)
        for k, ax_ in enumerate((ax0, ax1, ax2, ax3)):
            ax_.set_xticks([])
            ax_.set_yticks([])
            for sp in ax_.spines.values():
                sp.set_visible(False)
        for ax_ in (ax1, ax2):
            ax_.set_xlim(0, V.w)
            ax_.set_ylim(V.h, 0)
        ax3.set_xlim(0, 2 * hz)
        ax3.set_ylim(2 * hz, 0)
        ax1.set_title(f"{L[1]}  Tip, IF", loc="left", fontweight="bold", fontsize=6.5)
        ax2.set_title(f"{L[2]}  Radial lines, nuclei", loc="left", fontweight="bold", fontsize=6.5)
        ax3.set_title(f"{L[3]}  Angle", loc="left", fontweight="bold", fontsize=6.5)
        log.append(dict(section=id_, genotype=g, turned_deg=round(float(np.degrees(np.arctan2(-V.d[1], V.d[0]))), 1), radius_um=round(radius),
                        field_spread_deg=round(spread, 1), tip_nuclei=len(meas), tip_elongated=len(e), tip_radial=round(float((e.angle_lap_deg < 30).mean()), 3),
                        section_tip_share=round(float(target), 3), section_nuclei=len(meas_all), section_elongated=len(ea),
                        section_radial=round(float((ea.angle_lap_deg < 30).mean()), 3)))
    hs = [Patch(fc=RADIAL_C, ec="0.3", lw=0.3, label="radial, < 30°"), Patch(fc=OBLIQUE_C, ec="0.3", lw=0.3, label="oblique, 30–60°"),
          Patch(fc=TANG_C, ec="0.3", lw=0.3, label="tangential, > 60°"), Patch(fc=ROUND_C, ec="0.3", lw=0.3, label="not elongated"),
          Line2D([], [], color="0.72", lw=0.8, label="radial (field) line"), Line2D([], [], color="0.35", lw=1.2, label="ML borders")]
    fig.legend(handles=hs, loc="upper center", ncol=6, bbox_to_anchor=(0.5, 0.985), fontsize=5.8, handlelength=1.2, columnspacing=1.2, frameon=False)
    fig.text(0.5, 0.004,
             "P7 sagittal sections (20x, 0.51 µm/px), WT s1_3 and cKO s3_1, the cKO section most like it in shape. A, E: the whole section (DAPI) with every NeuN+ nucleus of the core ML (≥ 8 µm from the EGL,\n"
             "≥ 15 µm from the IGL) as a dot: elongated nuclei (eccentricity ≥ 0.85) coloured by the angle of their long axis to the local radial direction, round ones white; white box, the\n"
             "window of B–D, F–H. B, F: that folium tip, turned so the tip points up (DAPI blue, NeuN green; bar 50 µm). C, G: the borders of the ML (white), the field lines of a Laplace field\n"
             "across it (0 at the EGL, 1 at the IGL), which leave the EGL and reach the IGL at right angles and give the radial direction, and the nuclei, outlined (Cellpose on DAPI) and coloured\n"
             "as in A. D, H: the boxed nuclei; white, long axis; grey dashed, the field line through the nucleus; the angle between them (bar 5 µm). Tips picked automatically (see methods).",
             ha="center", va="bottom", fontsize=5.5, color=S.INK2)
    probs = S.save(fig, "R5f_radial_method", dpi=300)
    for r in log:
        print(r)
    print("layout problems:", probs)


if __name__ == "__main__":
    main()
