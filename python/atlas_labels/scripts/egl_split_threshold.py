"""
What the stricter p27 cut does on the images (2026-12-22). The outer / inner EGL boundary at the main cut (scaled p27 0.5,
magenta) and at the stricter cut (0.6, cyan), on the p27 stain; the tissue between them (cyan fill) is inner EGL at 0.5
and outer EGL at 0.6.

    python3 scripts/egl_split_threshold.py    # -> figures/fig3/egl_split_threshold.pdf (2 pages) + _p1.png, _p2.png
    python3 scripts/egl_split_threshold.py v4 # -> figures/fig3/egl_split_v4.pdf|png: v3 (cyan) against v4 (magenta), where
                                              #    they differ most (v4: the outer EGL never touches the ML; 2026-12-22)

Page 1: the check sheet's windows (300 um, fixed rule in egl_split_check.window): what the cut does in typical tissue.
Page 2: per section, the 150 um window where the cut moves the boundary most (largest summed shift over 120 um of
measured columns): where the two cuts disagree.
Panel titles: mean shift over the measured columns, and the share of columns moved >= 6 um.
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import egl_split as E  # noqa: E402
import egl_split_check as K  # noqa: E402
import figstyle as S  # noqa: E402
import layer_segmentation_figure as LS  # noqa: E402

plt = S.plt
MAIN, STRICT = 0.5, 0.6
C50, C60, CEGL = "#ff4fd8", "#00e5ff", "#ffc800"
ZOOM_UM, STRETCH_UM = 150.0, 120.0


def boundaries(id_):
    Z = np.load(CP.OUT / f"{id_}.npz")
    C, has, cnt = E.geometry(Z)
    q = E.scaled(Z["S_p27"].astype(np.float32), C, cnt)
    b5 = np.load(E.OUT / f"{id_}.npz")["b"]
    b6 = E.boundary(q, C, has, Z["piece"], mid=STRICT)
    return C, has, cnt, b5, b6


def xy(D, idx, has):
    i = np.arange(len(idx))
    j = np.clip(idx, 0, D["X"].shape[1] - 1)
    rr, cc = D["X"][i, j, 0] * D["sy"], D["X"][i, j, 1] * D["sx"]
    bad = ~has | (np.r_[0, np.hypot(np.diff(rr), np.diff(cc))] * D["s"]["px"] > 14)
    return np.where(bad, np.nan, rr), np.where(bad, np.nan, cc)


def runs(ok):
    e = np.flatnonzero(np.diff(np.r_[0, ok.astype(int), 0]))
    return zip(e[::2], e[1::2])


def draw(ax, D, C, has, b5, b6, z):
    r0, r1, c0, c1 = (int(v) for v in z)
    a = D["A"][0][max(r0, 0):r1, max(c0, 0):c1].astype(np.float32)
    ax.imshow(a, cmap="gray", vmin=np.percentile(a, 1), vmax=np.percentile(a, 99.5), extent=(max(c0, 0), max(c0, 0) + a.shape[1], max(r0, 0) + a.shape[0], max(r0, 0)),
              interpolation="lanczos", rasterized=True)
    R5, X5 = xy(D, b5, has)
    R6, X6 = xy(D, b6, has)
    ok = np.isfinite(R5) & np.isfinite(R6) & (b6 != b5)
    for s_, e_ in runs(ok):                                     # the tissue that changes side, one polygon per run
        s_, e_ = max(s_ - 1, 0), min(e_ + 1, len(ok))
        px = np.r_[X5[s_:e_], X6[s_:e_][::-1]]
        py = np.r_[R5[s_:e_], R6[s_:e_][::-1]]
        f = np.isfinite(px) & np.isfinite(py)
        if f.sum() > 2:
            ax.fill(px[f], py[f], color=C60, alpha=0.45, lw=0)
    for idx, col, lw, ls in ((C["lead"], CEGL, 0.45, "-"), (C["eb"], CEGL, 0.45, "-"), (b6, C60, 0.7, (0, (2.5, 1.2))), (b5, C50, 0.8, "-")):
        rr, cc = xy(D, idx, has)
        ax.plot(cc, rr, color=col, lw=lw, ls=ls)
    s = D["s"]
    ax.plot([c0 + 0.05 * (c1 - c0), c0 + 0.05 * (c1 - c0) + 50 / s["px"]], [r1 - 0.05 * (r1 - r0)] * 2, color="white", lw=1.2, solid_capstyle="butt")
    ax.set_xlim(c0, c1)
    ax.set_ylim(r1, r0)
    ax.set_xticks([])
    ax.set_yticks([])
    ax.grid(False)


def zoom(D, C, cnt, b5, b6):
    """centre of the 120 um stretch of measured columns with the largest summed shift (absolute)."""
    d = np.where(cnt, (b6 - b5) * CP.STEP, 0.0)
    w = int(STRETCH_UM / CP.STEP)
    tot = np.convolve(np.abs(d), np.ones(w), "same")
    i = int(tot.argmax())
    k = np.arange(max(i - w // 2, 0), min(i + w // 2, len(d)))
    k = k[cnt[k]]
    j = ((b5[k] + b6[k]) // 2).clip(0, D["X"].shape[1] - 1)
    r, c = np.median(D["X"][k, j, 0]) * D["sy"], np.median(D["X"][k, j, 1]) * D["sx"]
    h = ZOOM_UM / 2 / D["s"]["px"]
    return (r - h, r + h, c - h, c + h), float(np.abs(d[k]).mean())


def main():
    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    from matplotlib.backends.backend_pdf import PdfPages
    ids = sorted((s["id"] for s in CP.SECTIONS), key=lambda i: (CP.meta(i)["imaging"], CP.meta(i)["genotype"] != "WT", CP.meta(i)["animal"], i))
    figs = [plt.subplots(5, 5, figsize=(8.0, 9.0)) for _ in range(2)]
    rows = []
    for n, id_ in enumerate(ids):
        D = LS.load(id_)
        C, has, cnt, b5, b6 = boundaries(id_)
        d = (b6 - b5)[cnt] * CP.STEP
        s = D["s"]
        rows.append((id_, s["genotype"], s["imaging"], d.mean(), (d == 0).mean(), (d >= 6).mean()))
        head = f"{id_}  {s['genotype']}  {s['imaging']}"
        ax = figs[0][1].ravel()[n]
        draw(ax, D, C, has, b5, b6, K.window(D))
        ax.set_title(f"{head}   {d.mean():.1f} µm, {100 * (d >= 6).mean():.0f}%", fontsize=6.2, loc="left", pad=2)
        z, m = zoom(D, C, cnt, b5, b6)
        ax = figs[1][1].ravel()[n]
        draw(ax, D, C, has, b5, b6, z)
        ax.set_title(f"{head}   here {m:.1f} µm", fontsize=6.2, loc="left", pad=2)
        print(id_, s["genotype"], s["imaging"], f"mean {d.mean():.2f} um, unmoved {(d == 0).mean():.2f}, >=6 um {(d >= 6).mean():.3f}, zoom stretch {m:.1f} um", flush=True)
    keys = ("Magenta: boundary at the main cut (scaled p27 0.5). Cyan dashed: stricter cut (0.6); cyan fill: inner EGL at 0.5, outer EGL at 0.6. "
            "Yellow: EGL outer face and EGL/ML border. Bar 50 µm.")
    heads = ("A. The check sheet's 300 µm windows (fixed rule). Titles: mean boundary shift over the measured columns, share of columns moved ≥ 6 µm.",
             "B. Per section, the 150 µm window where the stricter cut moves the boundary most (largest shift over 120 µm). Titles: mean shift in that stretch.")
    out = CP.ROOT / "figures/fig3"
    probs = []
    with PdfPages(out / "egl_split_threshold.pdf") as pdf:
        for k, ((fig, _), h) in enumerate(zip(figs, heads)):
            fig.subplots_adjust(left=0.01, right=0.99, top=0.945, bottom=0.01, wspace=0.04, hspace=0.12)
            fig.text(0.01, 0.995, h, fontsize=6.5, va="top")
            fig.text(0.01, 0.977, keys, fontsize=6.5, va="top")
            fig.set_dpi(int(S.MAX_PX / 9))
            probs += S.qa(fig)
            pdf.savefig(fig, dpi=300)
            fig.savefig(out / f"egl_split_threshold_p{k + 1}.png", dpi=int(S.MAX_PX / 9))
    print("layout problems:", len(probs), probs[:5])
    import pandas as pd
    r = pd.DataFrame(rows, columns=["id", "g", "im", "mean", "unmoved", "ge6"])
    print(r.groupby(["im", "g"])[["mean", "unmoved", "ge6"]].mean().round(3))


def v4():
    """v3 (cyan) against v4 (magenta): per section the 150 um window where they differ most."""
    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    ids = sorted((s["id"] for s in CP.SECTIONS), key=lambda i: (CP.meta(i)["imaging"], CP.meta(i)["genotype"] != "WT", CP.meta(i)["animal"], i))
    fig, axs = plt.subplots(5, 5, figsize=(8.0, 9.0))
    for ax, id_ in zip(axs.ravel(), ids):
        D = LS.load(id_)
        Z = np.load(CP.OUT / f"{id_}.npz")
        C, has, cnt = E.geometry(Z)
        q = E.scaled(Z["S_p27"].astype(np.float32), C, cnt)
        b3 = E.boundary(q, C, has, Z["piece"], fill_gaps=False)
        b4 = D["b"]
        n3 = float((b3 >= C["eb"])[cnt].mean())
        z, m = zoom(D, C, cnt, b4, b3)
        draw(ax, D, C, has, b4, b3, z)
        s = D["s"]
        ax.set_title(f"{id_}  {s['genotype']}  {s['imaging']}   v3 no inner {100 * n3:.1f}%", fontsize=6.2, loc="left", pad=2)
        print(id_, f"v3 columns without inner EGL {n3:.4f}; window stretch mean |shift| {m:.1f} um", flush=True)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.93, bottom=0.01, wspace=0.04, hspace=0.12)
    fig.text(0.01, 0.995, "Outer / inner EGL boundary, v3 against v4 (the outer EGL never touches the ML; columns without a p27+ band take the inner EGL "
             "of their neighbours).", fontsize=6.5, va="top")
    fig.text(0.01, 0.977, "Per section, the 150 µm window where they differ most. Magenta: v4. Cyan dashed: v3; cyan fill: tissue that changed side. "
             "Yellow: EGL outer face and EGL/ML border.", fontsize=6.5, va="top")
    fig.text(0.01, 0.961, "Titles: v3's share of measured columns without inner EGL. Bar 50 µm.", fontsize=6.5, va="top")
    fig.set_dpi(int(S.MAX_PX / 9))
    probs = S.qa(fig)
    out = CP.ROOT / "figures/fig3"
    fig.savefig(out / "egl_split_v4.pdf", dpi=300)
    fig.savefig(out / "egl_split_v4.png", dpi=int(S.MAX_PX / 9))
    print("layout problems:", len(probs), probs[:5])


if __name__ == "__main__":
    v4() if sys.argv[1:] == ["v4"] else main()
