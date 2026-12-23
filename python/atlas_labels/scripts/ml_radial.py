"""
The radial direction through a curved molecular layer (2026-12-12), for the orientation of ML nuclei on whole
sections. The straight crops define radial as the depth axis; on a whole section the ML bends round folium tips and
fissure bases, where "perpendicular to the IGL" (ml_nuclei.py: the gradient of the distance to the IGL) is no longer
perpendicular to the EGL. Here radial is the direction of the field lines of a Laplace field across the ML:

    u = 0 on the EGL, u = 1 on the IGL, Laplace's equation in the ML, no flux across its other borders
    (meninges, white matter, section edge); ML pieces that do not touch both EGL and IGL are left out.

Its field lines leave the EGL at right angles, bend smoothly and reach the IGL at right angles, and never cross, the
standard way to define radial lines between two curved surfaces (cortical thickness). The 4 um label grid
(outputs/pipeline/<id>.npz grid_labels) is resampled to 2 um with smoothed boundaries; the unit gradient is
smoothed over 3 um. The divergence of the unit field (smoothed over 10 um) gives the curvature of the layer: < 0 where the field lines
converge inward (folium tips), > 0 where they spread (fissure bases); 1 / |curvature| is the local radius.

20x sections only (nuclear shape is not measurable at 10x). Per NeuN+ nucleus: angle of its long axis to the
local radial line, depth in the ML (u), curvature. Outputs: outputs/pipeline/quant/ml_radial/<id>.csv.gz,
sections.csv, mice.csv, figures/response/R5d_radial_field.

    python3 scripts/ml_radial.py            # all 20x sections + figure
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy import sparse
from scipy import stats
from scipy.sparse.linalg import spsolve

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402

UP = 2                       # fine grid: 4 um / UP = 2 um
GRID = CP.GRID               # 4 um label grid
FINE = GRID / UP
EGL, ML, IGL = 2, 3, 4
SMOOTH_UM = 3.0
MIN_GRAD = 1e-3            # smoothed |grad u| per fine cell below which the field is undefined (u changes < 1 over 2 mm): ML
                           # pockets bounded by IGL only (u = 1) or EGL only (u = 0); typical ML 0.02-0.03 (2026-12-15)
CURV_UM = 10.0
ECC, RADIAL = 0.85, 30.0
STRAIGHT_R, CURVED_R = 400.0, 150.0     # um: straight where the radius > 400 um, curved where < 150 um
OUTR = CP.OUT / "quant" / "ml_radial"


def fine_labels(g):
    """labels on the 2 um grid: one-hot channels resampled (fine pixel (i, j) = grid (i / UP, j / UP)), lightly
    smoothed, arg-max (smoother boundaries than repeating cells)."""
    H, W = g.shape[0] * UP, g.shape[1] * UP
    ii, jj = np.mgrid[0:H, 0:W].astype(np.float32) / UP
    best = np.full((H, W), -1.0, np.float32)
    out = np.zeros((H, W), np.uint8)
    for k in np.unique(g):
        a = ndi.gaussian_filter(ndi.map_coordinates((g == k).astype(np.float32), [ii, jj], order=1, mode="nearest"), 0.7)
        sel = a > best
        out[sel], best[sel] = k, a[sel]
    return out


def laplace(L):
    """u on the fine grid: 0 on EGL, 1 on IGL, solved in the ML pieces that touch both; NaN elsewhere."""
    ml = L == ML
    lab, n = ndi.label(ml)
    ring = lambda m: ndi.binary_dilation(m) & ml
    te, ti = set(np.unique(lab[ring(L == EGL)])), set(np.unique(lab[ring(L == IGL)]))
    keep = np.isin(lab, sorted((te & ti) - {0}))
    ys, xs = np.nonzero(keep)
    N = len(ys)
    idx = np.full(L.shape, -1, np.int64)
    idx[ys, xs] = np.arange(N)
    H, W = L.shape
    diag = np.zeros(N)
    rhs = np.zeros(N)
    R, C = [], []
    for dy, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
        ny, nx = np.clip(ys + dy, 0, H - 1), np.clip(xs + dx, 0, W - 1)
        inb = (ys + dy >= 0) & (ys + dy < H) & (xs + dx >= 0) & (xs + dx < W)
        nl = np.where(inb, L[ny, nx], 0)
        isml = inb & keep[ny, nx]
        bnd = inb & ((nl == EGL) | (nl == IGL))
        diag += isml | bnd
        rhs += inb & (nl == IGL)
        R.append(np.flatnonzero(isml))
        C.append(idx[ny[isml], nx[isml]])
    R, C = np.concatenate(R), np.concatenate(C)
    A = sparse.csr_matrix((-np.ones(len(R)), (R, C)), shape=(N, N)) + sparse.diags(diag)
    u = spsolve(A.tocsc(), rhs)
    U = np.full(L.shape, np.nan, np.float64)
    U[L == EGL], U[L == IGL] = 0.0, 1.0
    U[ys, xs] = u
    return U, keep


def unit_field(U, keep):
    """smoothed unit gradient of u (EGL -> IGL) and its divergence (1/um) inside the solved ML."""
    def d(a, ax):
        p, m = np.roll(a, -1, ax), np.roll(a, 1, ax)
        c = (p - m) / 2
        return np.where(np.isfinite(c), c, np.where(np.isfinite(p - a), p - a, a - m))
    gy, gx = d(U, 0), d(U, 1)
    m = (keep & np.isfinite(gy) & np.isfinite(gx)).astype(np.float64)
    s = SMOOTH_UM / FINE
    sm = lambda a: ndi.gaussian_filter(np.where(m > 0, a, 0), s) / np.maximum(ndi.gaussian_filter(m, s), 1e-9)
    unit = lambda a, b: (a / np.maximum(np.hypot(a, b), 1e-12), b / np.maximum(np.hypot(a, b), 1e-12))
    sy_, sx_ = sm(gy), sm(gx)
    flat = np.hypot(sy_, sx_) < MIN_GRAD
    ny, nx = unit(sy_, sx_)
    s = CURV_UM / FINE                                    # the curvature from a field smoothed over 10 um
    cy, cx = unit(sm(gy), sm(gx))
    div = (np.gradient(cy, axis=0) + np.gradient(cx, axis=1)) / FINE
    out = ~keep | flat
    ny[out], nx[out], div[out] = np.nan, np.nan, np.nan
    return ny, nx, div


def fine_per_px(id_):
    """fine-grid cells per image pixel (rows, cols). The label grid is a corner-aligned zoom of the image
    (ml_nuclei.grid_per_px) and the fine grid is UP x the label grid (fine_labels)."""
    H, W = CP.image_shape(CP.meta(id_))
    gh, gw = np.load(CP.OUT / f"{id_}.npz")["grid_labels"].shape
    return UP * (gh - 1) / (H - 1), UP * (gw - 1) / (W - 1)


def section_field(id_):
    Z = np.load(CP.OUT / f"{id_}.npz")
    L = fine_labels(Z["grid_labels"])
    U, keep = laplace(L)
    ny, nx, div = unit_field(U, keep)
    return dict(L=L, U=U, keep=keep, ny=ny, nx=nx, div=div)


def nuclei_angles(id_, F, N=None):
    """N: a nucleus table (default: the pipeline's ml_nuclei_<id> table); adds the field angle and the layer shape."""
    s = CP.meta(id_)
    N = pd.read_csv(CP.OUT / "quant" / f"ml_nuclei_{id_}.csv.gz") if N is None else N.copy()
    kr, kc = fine_per_px(id_)
    fy, fx = N.r.to_numpy() * kr, N.c.to_numpy() * kc                            # native px -> fine grid
    samp = lambda a: ndi.map_coordinates(np.nan_to_num(a, nan=np.nan), [fy, fx], order=0, mode="nearest")
    ny, nx, dv, u, kp = samp(F["ny"]), samp(F["nx"]), samp(F["div"]), samp(F["U"]), samp(F["keep"].astype(float)) > 0
    kp = kp & np.isfinite(ny) & np.isfinite(nx)                                   # the field is defined there
    ur, uc = np.cos(N.orientation.to_numpy()), np.sin(N.orientation.to_numpy())
    N["angle_lap_deg"] = np.where(kp, np.degrees(np.arccos(np.clip(np.abs(ur * ny + uc * nx), 0, 1))), np.nan)
    # how far the field line is from the perpendicular to the IGL (ml_nuclei.py's radial) and to the EGL
    import ml_nuclei as MN
    _, _, n_igl, n_egl = MN.fields_from_labels(np.load(CP.OUT / f"{id_}.npz")["grid_labels"], MN.PRM, 1.0)
    gy, gx = fy / UP, fx / UP
    for nm, (a, b) in (("igl", n_igl), ("egl", n_egl)):
        va, vb = ndi.map_coordinates(a, [gy, gx], order=1, mode="nearest"), ndi.map_coordinates(b, [gy, gx], order=1, mode="nearest")
        N[f"field_vs_{nm}_deg"] = np.where(kp, np.degrees(np.arccos(np.clip(np.abs(va * ny + vb * nx) / np.maximum(np.hypot(va, vb), 1e-9), 0, 1))), np.nan)
    N["u_ml"] = np.where(kp, u, np.nan)
    N["curv_per_um"] = np.where(kp, dv, np.nan)
    r = 1 / np.maximum(np.abs(N.curv_per_um), 1e-9)
    N["shape_class"] = np.select([~kp, r > STRAIGHT_R, r < CURVED_R], ["outside", "straight", "curved"], "moderate")
    N["curve_kind"] = np.where(N.curv_per_um < 0, "tip", "fissure base")
    return N


def per_section(N):
    rows = []
    for (sec, a, g), d in N.groupby(["section", "animal", "genotype"]):
        for cls in ("all", "straight", "curved"):
            p = d[d.neun_positive & d.angle_lap_deg.notna()]
            if cls != "all":
                p = p[p.shape_class == cls]
            e = p[p.eccentricity >= ECC]
            rows.append(dict(section=sec, animal=a, genotype=g, region=cls, n_pos=len(p), ecc=p.eccentricity.mean(),
                             elong_frac=(p.eccentricity >= ECC).mean(), radial30=(p.angle_lap_deg < RADIAL).mean(),
                             radial30_old=(p.angle_igl_deg < RADIAL).mean(), angle_elong=e.angle_lap_deg.mean(),
                             radial_elong=(e.angle_lap_deg < RADIAL).mean()))
    return pd.DataFrame(rows)


def crawford_howell(case, ref):
    ref = np.asarray(ref, float)
    n = len(ref)
    t = (case - ref.mean()) / (ref.std(ddof=1) * np.sqrt((n + 1) / n))
    return float(t), float(2 * stats.t.sf(abs(t), n - 1))


def run():
    OUTR.mkdir(parents=True, exist_ok=True)
    sec = pd.read_csv(CP.OUT / "sections.csv")
    ids = sorted(sec[sec.imaging == "20x"].section)
    allN = []
    for id_ in ids:
        F = section_field(id_)
        N = nuclei_angles(id_, F)
        N.to_csv(OUTR / f"{id_}.csv.gz", index=False)
        k = N[N.neun_positive]
        print(id_, "ML solved %.1f%%" % (100 * F["keep"].sum() / max((F["L"] == ML).sum(), 1)),
              "NeuN+ in field %.1f%%" % (100 * k.angle_lap_deg.notna().mean()),
              k.shape_class.value_counts(normalize=True).round(3).to_dict(), flush=True)
        allN.append(N)
    N = pd.concat(allN, ignore_index=True)
    ps = per_section(N)
    ps.to_csv(OUTR / "sections.csv", index=False)
    mice = ps.groupby(["animal", "genotype", "region"], as_index=False).mean(numeric_only=True)
    mice.to_csv(OUTR / "mice.csv", index=False)
    rows = []
    for reg in ("all", "straight", "curved"):
        m = mice[mice.region == reg]
        for col in ("radial30", "radial30_old", "angle_elong", "radial_elong", "elong_frac", "ecc"):
            wt = m[m.genotype == "WT"][col].iloc[0]
            ko = m[m.genotype == "cKO"][col]
            t, p = crawford_howell(wt, ko)
            rows.append(dict(region=reg, measure=col, wt=wt, cko_min=ko.min(), cko_max=ko.max(), cko_mean=ko.mean(), t=t, p=p))
    st = pd.DataFrame(rows)
    st.to_csv(OUTR / "stats.csv", index=False)
    pd.set_option("display.width", 200)
    print(st.round(3).to_string(index=False))
    # how far the old direction (away from the IGL) is from the field line, by layer shape
    k = N[N.neun_positive & N.angle_lap_deg.notna()].copy()
    ur, uc = np.cos(k.orientation), np.sin(k.orientation)
    print("NeuN+ nuclei:", len(k), k.shape_class.value_counts(normalize=True).round(3).to_dict())
    return N, ps, st




# ------------------------------------------------------------------------------------------------- figure
def trace(F, seeds, step=0.5, nmax=600):
    """field lines from seed points (fine grid), up the unit field until u > 0.97 or the line leaves the ML."""
    lines = []
    for y, x in seeds:
        pts = [(y, x)]
        for _ in range(nmax):
            a = ndi.map_coordinates(F["ny"], [[y], [x]], order=1, cval=np.nan)[0]
            b = ndi.map_coordinates(F["nx"], [[y], [x]], order=1, cval=np.nan)[0]
            if not np.isfinite(a + b):
                break
            y, x = y + step * a, x + step * b
            pts.append((y, x))
            uu = ndi.map_coordinates(np.nan_to_num(F["U"], nan=-1), [[y], [x]], order=0)[0]
            if uu > 0.97 or uu < 0:
                break
        if len(pts) > 5:
            lines.append(np.array(pts))
    return lines


def seeds_on(F, u0=0.04, spacing_um=10.0, box=None):
    m = F["keep"] & (np.abs(F["U"] - u0) < 0.03)
    if box is not None:
        y0, y1, x0, x1 = box
        mm = np.zeros_like(m)
        mm[max(y0, 0):y1, max(x0, 0):x1] = True
        m &= mm
    ys, xs = np.nonzero(m)
    cell = max(1, int(spacing_um / FINE))
    _, first = np.unique((ys // cell) * 100000 + xs // cell, return_index=True)
    return list(zip(ys[first].astype(float), xs[first].astype(float)))


def fig_radial(id_="s1_3", half_um=115.0):
    import figstyle as S
    import response_neun as RN
    from matplotlib.patches import Ellipse, Rectangle
    plt = S.plt
    S.FIG = CP.ROOT / "figures/response"
    F = section_field(id_)
    s = CP.meta(id_)
    A, _ = CP.read(s)
    dapi = A[2]
    del A
    N = pd.read_csv(OUTR / f"{id_}.csv.gz")
    ps = pd.read_csv(OUTR / "sections.csv")
    Nall = pd.concat([pd.read_csv(f) for f in sorted(OUTR.glob("s*.csv.gz"))], ignore_index=True)
    k = Nall[Nall.neun_positive & Nall.angle_lap_deg.notna()]
    cf = k.groupby(["section", "animal", "genotype"]).shape_class.apply(lambda c: (c == "curved").mean()).rename("curved_frac").reset_index()
    # zoom sites: the strongest tip and fissure base in the middle of the ML (curvature smoothed over 20 um)
    dv = ndi.gaussian_filter(np.nan_to_num(F["div"]), 20 / FINE) / np.maximum(ndi.gaussian_filter(F["keep"].astype(float), 20 / FINE), 1e-6)
    mid = F["keep"] & (np.abs(F["U"] - 0.5) < 0.15) & (ndi.distance_transform_edt(F["L"] > 0) > 150 / FINE)
    kr_, kc_ = fine_per_px(id_)
    def site(sign):
        """the most curved mid-ML point whose zoom box has < 2 % saturated DAPI (the 20x DAPI clips at 4095)."""
        ys, xs = np.nonzero(mid)
        o = np.argsort(sign * dv[ys, xs])
        h = half_um / s["px"]
        for i in o[::25][:400]:
            r, c = ys[i] / kr_, xs[i] / kc_
            box = dapi[max(int(r - h), 0):int(r + h), max(int(c - h), 0):int(c + h)]
            if box.size and (box >= 4095).mean() < 0.02:
                return ys[i], xs[i]
        return ys[o[0]], xs[o[0]]
    sites = {"tip": site(1), "fissure base": site(-1)}
    kr, kc = fine_per_px(id_)                                                      # fine cells per image pixel
    fig = plt.figure(figsize=(7.1, 6.0))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.25, 1], hspace=0.3, left=0.07, right=0.985, top=0.95, bottom=0.12)
    gt = gs[0].subgridspec(1, 3, wspace=0.06, width_ratios=[1.1, 1, 1])
    ax = fig.add_subplot(gt[0, 0])
    U = np.where(F["keep"], F["U"], np.nan)
    base = np.zeros(F["L"].shape + (3,), np.float32) + 1.0
    for code, col in ((2, (0.86, 0.86, 0.86)), (4, (0.72, 0.72, 0.72)), (5, (0.93, 0.93, 0.93))):
        base[F["L"] == code] = col
    ax.imshow(base, interpolation="nearest")
    ax.imshow(U, cmap="Blues", vmin=-0.3, vmax=1.15, interpolation="nearest")
    for ln in trace(F, seeds_on(F, spacing_um=40.0)):
        ax.plot(ln[:, 1], ln[:, 0], color=S.INK, lw=0.3)
    for j, (nm, (cy, cx)) in enumerate(sites.items()):
        h = half_um / FINE
        ax.add_patch(Rectangle((cx - h, cy - h), 2 * h, 2 * h, fill=False, ec=S.CKO, lw=0.9))
        ax.text(cx + h + 8, cy - h, "BC"[j], fontsize=6, color=S.CKO, fontweight="bold", va="top")
    H, W = F["L"].shape
    ax.plot([W * 0.06, W * 0.06 + 500 / FINE], [H * 0.95] * 2, color=S.INK, lw=1.4, solid_capstyle="butt")
    ax.text(W * 0.06 + 250 / FINE, H * 0.93, "500 µm", fontsize=5.5, color=S.INK, ha="center", va="bottom")
    ax.set_axis_off()
    ax.set_title(f"A  Field lines through the ML ({s['genotype']}, {id_})", loc="left", fontweight="bold", fontsize=7)
    for j, (nm, (cy, cx)) in enumerate(sites.items()):
        ax = fig.add_subplot(gt[0, 1 + j])
        h = half_um / FINE
        box = (int(cy - h), int(cy + h), int(cx - h), int(cx + h))
        r0, r1 = int((cy - h) / kr), int((cy + h) / kr)
        c0, c1 = int((cx - h) / kc), int((cx + h) / kc)
        im = dapi[max(r0, 0):r1, max(c0, 0):c1]
        t = im > np.percentile(im, 20)
        ax.imshow(RN.disp(im, np.percentile(im[t], 0.5), np.percentile(im[t], 99.7)) * 0.7, cmap="gray", vmin=0, vmax=1, interpolation="lanczos")
        for ln in trace(F, seeds_on(F, spacing_um=8.0, box=box)):
            ax.plot(ln[:, 1] / kc - c0, ln[:, 0] / kr - r0, color="#d4d4d4", lw=0.45, alpha=0.75)   # grey: blue now marks non-radial nuclei
        for code in (EGL, IGL):                           # EGL/ML and ML/IGL borders
            b = (F["L"] == code)
            edge = ndi.binary_dilation(b) & F["keep"]
            yy, xx = np.nonzero(edge[box[0]:box[1], box[2]:box[3]])
            ax.scatter((xx + box[2]) / kc - c0, (yy + box[0]) / kr - r0, s=0.25, color="white", lw=0, alpha=0.8)
        n = N[N.neun_positive & N.angle_lap_deg.notna() & (N.r > r0) & (N.r < r1) & (N.c > c0) & (N.c < c1)]
        for _, q in n.iterrows():
            el = q.eccentricity >= ECC
            col = (RN.NEUN if q.angle_lap_deg < RADIAL else "#4f9dff") if el else "#bdbdbd"   # non-radial was yellow, too close to green
            ax.add_patch(Ellipse((q.c - c0, q.r - r0), q.major_um / s["px"], q.minor_um / s["px"], angle=np.degrees(np.arctan2(np.cos(q.orientation), np.sin(q.orientation))), fill=False, ec=col, lw=0.9 if el else 0.4))
        ax.set_xlim(0, im.shape[1])
        ax.set_ylim(im.shape[0], 0)
        ax.set_axis_off()
        ax.plot([im.shape[1] * 0.06, im.shape[1] * 0.06 + 50 / s["px"]], [im.shape[0] * 0.95] * 2, color="white", lw=1.4, solid_capstyle="butt")
        ax.text(im.shape[1] * 0.06 + 25 / s["px"], im.shape[0] * 0.93, "50 µm", fontsize=5.5, color="white", ha="center", va="bottom")
        rad = 1 / max(abs(dv[cy, cx]), 1e-9)
        ax.set_title(f"{'BC'[j]}  {'Folium tip' if nm == 'tip' else 'Fissure base'} (radius ≈ {rad:.0f} µm)", loc="left", fontweight="bold", fontsize=7)
    gb = gs[1].subgridspec(1, 5, wspace=0.75)
    panels = [(cf, "curved_frac", "share in curved ML", "D  Curved ML"),
              (ps[ps.region == "straight"], "elong_frac", "share elongated", "E  Elongated, straight"),
              (ps[ps.region == "curved"], "elong_frac", "share elongated", "F  Elongated, curved"),
              (ps[ps.region == "straight"], "angle_elong", "angle to field line (°)", "G  Angle, straight"),
              (ps[ps.region == "curved"], "angle_elong", "angle to field line (°)", "H  Angle, curved")]
    out = []
    for j, (d, col, yl, t) in enumerate(panels):
        ax = fig.add_subplot(gb[0, j])
        r = RN.mouse_dots(ax, d, col, yl, t, "sections")
        out.append(dict(panel=t, **r))
        if col.endswith("frac"):
            ax.yaxis.set_major_formatter(plt.FuncFormatter(lambda v, _: f"{v:.2f}"))
    fig.text(0.5, 0.004,
             "A: Laplace field across the ML (shade = depth from EGL, 0, to IGL, 1; grey: EGL, IGL, white matter); lines: its field lines, which leave the EGL and reach the IGL at right angles.\n"
             "B, C: DAPI with field lines (grey) and EGL/ML, ML/IGL borders (white dots); NeuN+ ML nuclei: elongated (eccentricity ≥ 0.85) within 30° of the field line, green; further off, blue;\n"
             "not elongated, grey. D-H: 2018 litter (20x), NeuN+ ML nuclei; curved: radius of the layer < 150 µm, straight: > 400 µm; G, H: elongated nuclei. Small triangles: sections;\n"
             "large: mouse means; numbers: slide position. p: Crawford & Howell test of the one WT mouse against the 4 cKO mice (3 df).",
             ha="center", va="bottom", fontsize=5.5, color=S.INK2)
    S.save(fig, "R5d_radial_field", dpi=300)
    for nm, (cy, cx) in sites.items():
        print(nm, "radius %.0f um" % (1 / max(abs(dv[cy, cx]), 1e-9)))
    pd.DataFrame(out).to_csv(S.FIG / "R5d_stats.csv", index=False)
    print(pd.DataFrame(out).round(3).to_string(index=False))
    print({k_: (int(v[0] * FINE), int(v[1] * FINE)) for k_, v in sites.items()}, "um")


if __name__ == "__main__":
    if "fig" not in sys.argv[1:]:
        run()
    fig_radial()
