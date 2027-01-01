"""
Check sheet for the outer / inner EGL split (2026-12-21): one 300 um window per section (all 25), the p27 stain in grey
with the outer-inner boundary (magenta), the EGL's outer face and its border with the ML (yellow, thin).

    python3 scripts/egl_split_check.py     # -> figures/fig3/egl_split_check.pdf|png

Window: the one with the most measured columns among windows holding at least 8 % EGL (fixed rule, no picking).
"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import figstyle as S  # noqa: E402
import layer_segmentation_figure as LS  # noqa: E402

plt = S.plt
WIN = 300.0


def window(D):
    g = D["g"]
    n, st = int(WIN / CP.GRID), int(40 / CP.GRID)
    m = np.where(D["valid"], 1, np.nan)
    r_, c_ = np.nanmean(D["X"][:, :25, 0] * m[:, :25], 1), np.nanmean(D["X"][:, :25, 1] * m[:, :25], 1)
    best = (-1, 0, 0)
    for r in range(0, g.shape[0] - n, st):
        for c in range(0, g.shape[1] - n, st):
            w = g[r:r + n, c:c + n]
            if (w > 0).mean() < 0.8 or (w == 2).mean() < 0.08 or (w == 4).mean() < 0.1:
                continue
            k = int((D["counted"] & (r_ >= r) & (r_ < r + n) & (c_ >= c) & (c_ < c + n)).sum())
            best = max(best, (k, r, c))
    return best[1] * D["sy"], (best[1] + n) * D["sy"], best[2] * D["sx"], (best[2] + n) * D["sx"]


def main():
    import warnings
    warnings.filterwarnings("ignore", category=RuntimeWarning)
    import egl_split as E
    ids = sorted((s["id"] for s in CP.SECTIONS), key=lambda i: (CP.meta(i)["imaging"], CP.meta(i)["genotype"] != "WT", CP.meta(i)["animal"], i))
    fig, axs = plt.subplots(5, 5, figsize=(8.0, 9.0))
    for ax, id_ in zip(axs.ravel(), ids):
        D = LS.load(id_)
        s = D["s"]
        z = window(D)
        r0, r1, c0, c1 = (int(v) for v in z)
        a = D["A"][0][r0:r1, c0:c1].astype(np.float32)
        ax.imshow(a, cmap="gray", vmin=np.percentile(a, 1), vmax=np.percentile(a, 99.5), extent=(c0, c1, r1, r0), interpolation="lanczos", rasterized=True)
        Z = np.load(CP.OUT / f"{id_}.npz")
        C, has, _ = E.geometry(Z)
        for idx, col, lw in ((C["lead"], "#ffc800", 0.5), (C["eb"], "#ffc800", 0.5), (D["b"], "#ff4fd8", 0.9)):
            i = np.arange(len(idx))
            j = np.clip(idx, 0, D["X"].shape[1] - 1)
            rr, cc = D["X"][i, j, 0] * D["sy"], D["X"][i, j, 1] * D["sx"]
            bad = ~has | (np.r_[0, np.hypot(np.diff(rr), np.diff(cc))] * s["px"] > 14)
            rr, cc = np.where(bad, np.nan, rr), np.where(bad, np.nan, cc)
            ax.plot(cc, rr, color=col, lw=lw)
        ax.plot([c0 + 0.05 * (c1 - c0), c0 + 0.05 * (c1 - c0) + 50 / s["px"]], [r1 - 0.05 * (r1 - r0)] * 2, color="white", lw=1.2, solid_capstyle="butt")
        ax.set_xlim(c0, c1)
        ax.set_ylim(r1, r0)
        ax.set_xticks([])
        ax.set_yticks([])
        ax.grid(False)
        ax.set_title(f"{id_}  {s['genotype']}  {s['imaging']}", fontsize=6.5, loc="left", pad=2)
    fig.subplots_adjust(left=0.01, right=0.99, top=0.955, bottom=0.01, wspace=0.04, hspace=0.12)
    fig.text(0.01, 0.992, "Outer / inner EGL boundary on the p27 stain, all 25 sections. Magenta: boundary. Yellow: outer face of the EGL and its border with the ML. Bar 50 µm.",
             fontsize=6.5, va="top")
    fig.set_dpi(int(S.MAX_PX / 9))
    probs = S.qa(fig)
    out = CP.ROOT / "figures/fig3"
    fig.savefig(out / "egl_split_check.pdf", dpi=300)
    fig.savefig(out / "egl_split_check.png", dpi=int(S.MAX_PX / 9))
    print("check sheet; layout problems:", len(probs), probs[:5])


if __name__ == "__main__":
    main()
