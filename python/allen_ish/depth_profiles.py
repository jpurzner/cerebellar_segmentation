"""
Depth profiles of ISH signal from the linearized strips (linearize.py): where along the depth of the
cortex each gene is expressed, pooled over every column of every strip of every section.

    python depth_profiles.py [--data DIR]

Depth coordinate, per column (the EGL's thickness varies along the cortex, so it is normalised):
  - inside the EGL: fraction of the way from the surface (0) to the EGL's bottom (1), egl_bins bins;
  - below the EGL: um below its bottom, below_um in bins of bin_um.
The EGL bottom is where the counterstain EGL candidate first ends, for columns whose EGL starts within
10 um of the top and is 16-120 um thick; other columns are skipped.

Signal: the unmixed ISH channel minus a per-section baseline (its 10th percentile over the strips),
clipped at 0. The unmixing leaves a small artifact that rises where the counterstain is sparse (just
below the EGL), so the negative control's profile (--control, Chat) is subtracted from every gene, and
genes whose peak is under --min-fold times the control's peak are shown as "not above control"
rather than as a profile (row-scaling would blow the artifact up into a band). Rows are then scaled to
their own maximum, so the plot shows where a gene is expressed, not how much: colorimetric ISH is
semi-quantitative and levels are not comparable between genes.

Writes <data>/depth_profiles.tsv (gene, coordinate, mean signal, columns) and depth_profiles.jpg.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from download_p4 import DEFAULT_OUT  # noqa: E402
from markers import MARKERS  # noqa: E402

EGL_BINS, BELOW_UM, BIN_UM = 10, 200.0, 4.0


def egl_bottom(egl_col: np.ndarray, valid_col: np.ndarray, step: float) -> int | None:
    e = egl_col & valid_col
    top = int(np.argmax(e)) if e.any() else -1
    if top < 0 or top * step > 10:
        return None
    b = top + int(np.argmin(e[top:])) if not e[top:].all() else len(e)
    return b if 16 <= b * step <= 120 else None


def profile(npz: Path):
    z = np.load(npz, allow_pickle=False)
    step = float(z["step_um"])
    nb_below = int(BELOW_UM / BIN_UM)
    nb = EGL_BINS + nb_below
    sums, cnts, cs_sums = np.zeros(nb), np.zeros(nb), np.zeros(nb)
    ish_all = np.concatenate([z[f"s{k}_ish"][z[f"s{k}_valid"]] for k in range(int(z["n_strips"]))]) \
        if int(z["n_strips"]) else np.array([])
    if ish_all.size == 0:
        return None
    base = np.percentile(ish_all, 10)
    thick, ncol = [], 0
    for k in range(int(z["n_strips"])):
        ish, cs = z[f"s{k}_ish"], z[f"s{k}_counterstain"]
        egl, valid = z[f"s{k}_egl"], z[f"s{k}_valid"]
        for i in range(ish.shape[1]):
            b = egl_bottom(egl[:, i], valid[:, i], step)
            if b is None:
                continue
            v = valid[:, i]
            depth_px = np.nonzero(v)[0]
            if len(depth_px) == 0:
                continue
            ncol += 1
            thick.append(b * step)
            kk = depth_px
            bins = np.where(kk < b, np.floor((kk + 0.5) / b * EGL_BINS),
                            EGL_BINS + np.floor((kk - b) * step / BIN_UM)).astype(int)
            ok = bins < nb
            s = np.clip(ish[kk, i] - base, 0, None)
            np.add.at(sums, bins[ok], s[ok])
            np.add.at(cs_sums, bins[ok], np.nan_to_num(cs[kk, i])[ok])
            np.add.at(cnts, bins[ok], 1)
    return sums, cs_sums, cnts, ncol, thick


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--control", default="Chat", help="negative-control gene whose profile is subtracted")
    ap.add_argument("--min-fold", type=float, default=2.0, help="peak over control peak needed to show a profile")
    args = ap.parse_args()
    lin = args.data / "linear"
    per_gene: dict[str, dict] = {}
    for f in sorted(lin.glob("*.npz")):
        meta = json.loads(str(np.load(f)["meta"]))
        if meta["treatment"] != "ISH":
            continue
        p = profile(f)
        if p is None:
            continue
        sums, cs_sums, cnts, ncol, thick = p
        g = per_gene.setdefault(meta["gene"], dict(sums=0, cs=0, cnts=0, ncol=0, nsec=0, thick=[], expected=meta["expected"]))
        g["sums"] = g["sums"] + sums
        g["cs"] = g["cs"] + cs_sums
        g["cnts"] = g["cnts"] + cnts
        g["ncol"] += ncol
        g["nsec"] += 1
        g["thick"] += thick
    if not per_gene:
        sys.exit("no linearized ISH crops found; run linearize.py first")

    nb = EGL_BINS + int(BELOW_UM / BIN_UM)
    coord = [f"egl_{(j + 0.5) / EGL_BINS:.2f}" for j in range(EGL_BINS)] + \
            [f"below_{(j + 0.5) * BIN_UM:.0f}um" for j in range(nb - EGL_BINS)]
    lines = ["gene\tcoordinate\tmean_signal\tminus_control\tn\tsections\tcolumns"]
    prof, cs_tot, cs_n = {}, np.zeros(nb), np.zeros(nb)
    for gname, g in per_gene.items():
        prof[gname] = g["sums"] / np.maximum(g["cnts"], 1)
        cs_tot += g["cs"]
        cs_n += g["cnts"]
    ctrl = prof.get(args.control, np.zeros(nb))
    if args.control not in prof:
        print(f"control {args.control} not linearized: nothing subtracted")
    fold = {gname: m.max() / max(ctrl.max(), 1e-9) for gname, m in prof.items()}
    excess = {gname: np.clip(m - ctrl, 0, None) for gname, m in prof.items()}
    for gname, g in per_gene.items():
        m, x = prof[gname], excess[gname]
        for j in range(nb):
            lines.append(f"{gname}\t{coord[j]}\t{m[j]:.5f}\t{x[j]:.5f}\t{int(g['cnts'][j])}\t{g['nsec']}\t{g['ncol']}")
    (args.data / "depth_profiles.tsv").write_text("\n".join(lines) + "\n")
    thick_all = np.concatenate([np.asarray(g["thick"]) for g in per_gene.values()])
    print(f"{len(per_gene)} genes, {sum(g['nsec'] for g in per_gene.values())} sections, "
          f"{sum(g['ncol'] for g in per_gene.values())} columns; EGL thickness median {np.median(thick_all):.0f} um "
          f"(IQR {np.percentile(thick_all, 25):.0f}-{np.percentile(thick_all, 75):.0f})")

    # ---- figure: rows scaled to their max, ordered by where the profile peaks
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    shown = [g for g in prof if g != args.control and fold[g] >= args.min_fold]
    weak = sorted((g for g in prof if g != args.control and fold[g] < args.min_fold), key=lambda g: -fold[g])
    order = sorted(shown, key=lambda g: int(np.argmax(ndi_smooth(excess[g])))) + weak
    M = np.array([excess[g] / max(excess[g].max(), 1e-9) if g in shown else np.full(nb, np.nan) for g in order])
    cs = cs_tot / np.maximum(cs_n, 1)
    cs = (cs - cs.min()) / max(cs.max() - cs.min(), 1e-9)
    fig, (a0, a1) = plt.subplots(2, 1, figsize=(12, 0.34 * len(order) + 3.2),
                                 gridspec_kw=dict(height_ratios=[1, 0.34 * len(order) + 0.6]), sharex=True)
    a0.plot(np.arange(nb) + 0.5, cs, color="0.3")
    a0.set_ylabel("counterstain\n(scaled)", fontsize=8)
    a0.axvline(EGL_BINS, color="k", lw=0.8)
    a0.set_title(f"P4 depth profiles from the linearized strips: ISH minus the {args.control} control, each row "
                 f"scaled to its maximum\n(n sections) and peak fold over control in the labels", fontsize=10)
    cmap = matplotlib.colormaps["magma"].copy()
    cmap.set_bad("0.85")
    a1.imshow(np.ma.masked_invalid(M), aspect="auto", cmap=cmap, extent=[0, nb, len(order), 0], vmin=0, vmax=1)
    for i, g in enumerate(order):
        if g in weak:
            a1.text(nb / 2, i + 0.5, f"not above control ({fold[g]:.1f}x {args.control})", ha="center",
                    va="center", fontsize=7, color="0.3")
    a1.axvline(EGL_BINS, color="w", lw=1)
    a1.set_yticks(np.arange(len(order)) + 0.5)
    a1.set_yticklabels([f"{g} ({per_gene[g]['nsec']}) {fold[g]:.0f}x" for g in order], fontsize=8)
    for i, g in enumerate(order):
        a1.text(nb + 0.5, i + 0.5, MARKERS.get(g, per_gene[g]["expected"]), fontsize=7, va="center")
    ticks = [0, EGL_BINS / 2, EGL_BINS] + [EGL_BINS + d / BIN_UM for d in (50, 100, 150, 200)]
    a1.set_xticks(ticks)
    a1.set_xticklabels(["pia", "EGL\nmiddle", "EGL\nbottom", "+50 um", "+100 um", "+150 um", "+200 um"], fontsize=8)
    a1.set_xlabel("depth: fraction of the EGL (left of the line), um below the EGL (right)")
    fig.tight_layout()
    fig.savefig(args.data / "depth_profiles.jpg", dpi=130, bbox_inches="tight")


def ndi_smooth(v):
    from scipy.ndimage import gaussian_filter1d
    return gaussian_filter1d(v, 1.5)


if __name__ == "__main__":
    main()
