"""
The outer surface, pia, cut surface and damage as the pipeline has them, with the outer / inner EGL.
v1 (2026-12-22; the user: "now we have spread of the innerEGL through the pia, can you label the outer surface and pia
that you have"); v2 the same day, after the user: "yes, build the mirror rule. i would created a new label for the cut
surface of the cerebellum of the deep nuclei. with all of these rules i think we will need to add a label for damage.
there are a couple areas where the egl is torn" (egl_split v5, surface_labels).

    python3 scripts/egl_surface_check.py   # -> figures/fig3/egl_surface_check.pdf (3 pages) + _p1.png ... _p3.png

  page 1 (p27): the windows of the first sheet (200 um, the most inner EGL touching the edge in v4), now with v5
  page 2 (DAPI): the section's largest damage (200 um window)
  page 3 (DAPI): the middle of the section's longest cut surface (400 um window)
Drawn on the stain:
  - fills: outer EGL (yellow), inner EGL (magenta), damage (red: torn EGL and 12 um around it; not measured, no rules),
    tissue the pipeline took out (blue: meninges, debris, tissue outside the cerebellum)
  - the edge of the labelled tissue, one 4 um cell wide: pia (cyan; with the fissure cuts between fused folia), cut surface
    (orange), torn EGL (red), pockets at the EGL / ML border (grey; network "ML" the trim took out, counted as ML)
  - white line: the surface the section is unrolled along
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import egl_split as E  # noqa: E402
import figstyle as S  # noqa: E402
import layer_segmentation_figure as LS  # noqa: E402
import surface_labels as SL  # noqa: E402

plt = S.plt
WIN_UM, CUT_WIN_UM = 200.0, 400.0
FILL = {2: "#ffc800", 6: "#ff4fd8", "rm": "#4da3ff", "dmg": "#ff3b30"}
EDGE = {SL.PIA: "#00e5ff", SL.CUT: "#ff8c00", SL.TORN: "#ff3b30", SL.POCKET: "#b0b0b0"}
K = np.ones((3, 3))
V4 = CP.OUT / "backup_egl_split_v4_2026-12-22/egl_split"


def fit(a, shape):
    out = np.zeros(shape, a.dtype)
    h, w = min(a.shape[0], shape[0]), min(a.shape[1], shape[1])
    out[:h, :w] = a[:h, :w]
    return out


def section(id_):
    Z = np.load(CP.OUT / f"{id_}.npz")
    g = Z["grid_labels"]
    V = np.load(E.OUT / f"{id_}.npz")
    _, _, rm = CP.trim(np.load(CP.NET / f"{id_}.npz")["L"])
    removed = fit(rm["outer_ml"] | rm["debris"] | rm["crumbs"] | rm.get("outside", np.zeros_like(rm["debris"])), g.shape)
    return Z, g, V, removed & (g == 0) & (V["edge"] != SL.POCKET)


def win_at(r, c, n, shape):
    return int(np.clip(r - n // 2, 0, max(shape[0] - n, 0))), int(np.clip(c - n // 2, 0, max(shape[1] - n, 0))), n


def win_v4(id_, g):
    """the first sheet's window: the most v4 inner-EGL cells touching the outside of the labelled tissue."""
    g4 = np.load(V4 / f"{id_}.npz")["grid7"]
    bad = (g4 == 6) & ndi.binary_dilation(g == 0, K)
    n = int(WIN_UM / CP.GRID)
    s = ndi.uniform_filter(bad.astype(np.float32), n, mode="constant")
    r, c = np.unravel_index(int(s.argmax()), s.shape)
    return max(r - n // 2, 0), max(c - n // 2, 0), n


def win_damage(V, g):
    lab, k = ndi.label(V["damage"], K)
    n = int(WIN_UM / CP.GRID)
    if not k:
        return None
    sz = np.bincount(lab.ravel())[1:]
    j = int(sz.argmax()) + 1
    r, c = np.argwhere(lab == j).mean(0).round().astype(int)
    return win_at(r, c, n, g.shape) + (k, int(sz[j - 1] * CP.GRID ** 2))


def win_cut(Z, V, g):
    cut = V["cut_col"]
    if not cut.any():
        return None
    runs = SL._runs(cut)
    a, b = max(runs, key=lambda x: x[1] - x[0])
    r, c = np.round(Z["Q"][(a + b) // 2]).astype(int)
    return win_at(r, c, int(CUT_WIN_UM / CP.GRID), g.shape) + (int(cut.sum() * CP.STEP), int((b - a) * CP.STEP))


def draw(ax, D, Z, g, V, removed, ch, rgc):
    r, c, n = rgc[:3]
    sy, sx = D["sy"], D["sx"]
    R0, R1, C0, C1 = int(r * sy), int((r + n) * sy), int(c * sx), int((c + n) * sx)
    a = D["A"][ch][R0:R1, C0:C1].astype(np.float32)
    ext = (C0, C0 + a.shape[1], R0 + a.shape[0], R0)
    ax.imshow(a, cmap="gray", vmin=np.percentile(a, 1), vmax=np.percentile(a, 99.5), extent=ext, interpolation="lanczos", rasterized=True)
    sl = (slice(r, r + n), slice(c, c + n))
    g7, dm, ed = V["grid7"][sl], V["damage"][sl], V["edge"][sl]
    mid = Z["mid"][sl] & (g[sl] > 0) & ~dm
    rgba = np.zeros(g7.shape + (4,), np.float32)
    for k, m, al in ((2, (g7 == 2) & ~dm, 0.38), (6, (g7 == 6) & ~dm, 0.38), ("rm", removed[sl], 0.38), ("dmg", dm, 0.45)):
        rgba[m, :3] = plt.matplotlib.colors.to_rgb(FILL[k])
        rgba[m, 3] = al
    for k, col in EDGE.items():                               # the edge, one cell wide, over the fills
        m = (ed == k) | (mid if k == SL.PIA else False)
        rgba[m, :3] = plt.matplotlib.colors.to_rgb(col)
        rgba[m, 3] = 0.95
    gext = ((c - 0.5) * sx, (c + g7.shape[1] - 0.5) * sx, (r + g7.shape[0] - 0.5) * sy, (r - 0.5) * sy)
    ax.imshow(rgba, extent=gext, interpolation="nearest", rasterized=True)
    Q = Z["Q"]
    rr, cc = Q[:, 0] * sy, Q[:, 1] * sx
    brk = np.r_[False, (np.hypot(np.diff(rr), np.diff(cc)) * D["s"]["px"] > 14) | (np.diff(Z["piece"]) != 0)]
    rr, cc = np.where(brk, np.nan, rr), np.where(brk, np.nan, cc)
    ax.plot(cc, rr, color="white", lw=0.6)
    bar = 50 if n * CP.GRID <= 250 else 100
    ax.plot([C0 + 0.05 * (C1 - C0), C0 + 0.05 * (C1 - C0) + bar / D["s"]["px"]], [R1 - 0.05 * (R1 - R0)] * 2, color="white", lw=1.2, solid_capstyle="butt")
    ax.set_xlim(C0, C1)
    ax.set_ylim(R1, R0)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)


def blank(ax, text):
    ax.set_facecolor("#222222")
    ax.text(0.5, 0.5, text, color="white", ha="center", va="center", fontsize=6, transform=ax.transAxes)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)


def main():
    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    from matplotlib.backends.backend_pdf import PdfPages
    ids = sorted((s["id"] for s in CP.SECTIONS), key=lambda i: (CP.meta(i)["imaging"], CP.meta(i)["genotype"] != "WT", CP.meta(i)["animal"], i))
    sec = pd.read_csv(E.OUT / "sections.csv").set_index("section")
    figs = [plt.subplots(5, 5, figsize=(8.0, 9.0)) for _ in range(3)]
    for k, id_ in enumerate(ids):
        D = LS.load(id_)
        Z, g, V, removed = section(id_)
        lab = f"{id_}  {D['s']['genotype']}  {D['s']['imaging']}"
        # page 1: the first sheet's window
        w1 = win_v4(id_, g)
        ax = figs[0][1].ravel()[k]
        draw(ax, D, Z, g, V, removed, 0, w1)
        ax.set_title(f"{lab}   {100 * sec.loc[id_, 'iEGL_pia_contact_v4']:.0f}% → {100 * sec.loc[id_, 'iEGL_pia_contact']:.1f}%",
                     fontsize=6.0, loc="left", pad=2)
        # page 2: the largest damage
        w2 = win_damage(V, g)
        ax = figs[1][1].ravel()[k]
        if w2 is None:
            blank(ax, "no damage found")
            ax.set_title(lab, fontsize=6.0, loc="left", pad=2)
        else:
            draw(ax, D, Z, g, V, removed, 2, w2)
            ax.set_title(f"{lab}   {w2[3]} area{'s' if w2[3] > 1 else ''}; {w2[4]} µm²", fontsize=6.0, loc="left", pad=2)
        # page 3: the cut surface
        w3 = win_cut(Z, V, g)
        ax = figs[2][1].ravel()[k]
        if w3 is None:
            blank(ax, "no cut surface on the line")
            ax.set_title(lab, fontsize=6.0, loc="left", pad=2)
        else:
            draw(ax, D, Z, g, V, removed, 2, w3)
            ax.set_title(f"{lab}   cut {w3[3]} µm", fontsize=6.0, loc="left", pad=2)
        print(id_, "windows", w1[:2], None if w2 is None else w2[:2], None if w3 is None else w3[:2], flush=True)
    out = CP.ROOT / "figures/fig3"
    heads = [("p27", "Windows of the first sheet (200 µm). Titles: EGL cells at the pia that are inner EGL, v4 → v5."),
             ("DAPI", "200 µm window on each section's largest damage. Titles: damage areas in the section; area of the one shown."),
             ("DAPI", "400 µm window on each section's longest cut surface. Titles: cut surface along the unrolled line.")]
    probs = []
    with PdfPages(out / "egl_surface_check.pdf") as pdf:
        for i, ((fig, _), (name, what)) in enumerate(zip(figs, heads)):
            fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.01, wspace=0.04, hspace=0.12)
            fig.text(0.01, 0.995, f"Edge labels and outer / inner EGL (v5), on {name}. {what}", fontsize=6.5, va="top")
            fig.text(0.01, 0.977, "Fills: outer EGL yellow, inner EGL magenta, damage red (not measured, no rules), tissue taken out (meninges, debris) blue. "
                     "Edge: pia cyan (with fissure cuts),", fontsize=6.5, va="top")
            fig.text(0.01, 0.961, "cut surface orange, torn EGL red, pockets at the EGL / ML border grey (counted as ML). White line: the surface the "
                     f"section is unrolled along. Bar {'50' if i < 2 else '100'} µm.", fontsize=6.5, va="top")
            fig.set_dpi(int(S.MAX_PX / 9))
            probs += S.qa(fig)
            pdf.savefig(fig, dpi=300)
            fig.savefig(out / f"egl_surface_check_p{i + 1}.png", dpi=int(S.MAX_PX / 9))
    print("layout problems:", len(probs), probs[:5])


if __name__ == "__main__":
    main()
