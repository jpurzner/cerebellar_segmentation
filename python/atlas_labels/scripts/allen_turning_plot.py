"""
How fast the column (the perpendicular line) turns as it sweeps along the walked line, for the sections the user
flagged on version 7 (2026-11-26, the user: "can you plot the change in perpendicular line angle as you sweep through. i
suspect this will help you auto-detect these errors"). Per section: version 7 with the user's flags, and version 8.

The angle is that of the column direction n at each line point (2 um apart, positions smoothed 8 um), unwrapped along
each piece of the line; the plotted value is its change over the next 100 um, signed so that the whole loop turns +360:
positive = outward (round a convex tip), negative = inward (round the bottom of a cut). A fissure is +90 at each mouth
and -180 at its base. Shaded: runs of short columns (allen_flatten.short_runs: the line going round a strip of EGL);
grey: the cut surface.

    python scripts/allen_turning_plot.py      # -> outputs/allen_flatten/turning/turning_v7_v8.png, turning.csv
"""
import json
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import ndimage as ndi  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
import allen_flatten as AF  # noqa: E402

ROOT = AF.A.ROOT
V7, V8 = ROOT / "outputs/allen_flatten_v7", AF.OUT
OUT = AF.OUT / "turning"
FLAGS = ROOT / "outputs/allen_layers/grades/allen_check_v7"
SECS = (174, 178, 182, 186)
INK, INK2, GRID = "#1f2329", "#5b6472", "#e3e7ec"
LOOP, CUT, FLAG = "#e8590c", "#adb5bd", "#1864ab"


def turning(n, piece, win_um=100.0):
    """per-step change of the column angle (deg) and its sum over win_um, signed so each loop totals +360."""
    d = np.zeros(len(n))
    for p in np.unique(piece):
        idx = np.flatnonzero(piece == p)
        th = np.unwrap(np.arctan2(n[idx, 0], n[idx, 1]))
        dd = np.diff(th, append=th[0] + 2 * np.pi * np.round((th[-1] - th[0]) / (2 * np.pi)))
        tot = dd.sum()
        d[idx] = np.degrees(dd) * (np.sign(tot) if abs(tot) > 1 else 1.0)
    k = int(win_um / AF.STEP)
    w = np.zeros_like(d)
    for p in np.unique(piece):
        idx = np.flatnonzero(piece == p)
        c = np.cumsum(np.r_[d[idx], d[idx][:k]])                 # forward window, wrapping round the loop
        w[idx] = c[k - 1:k - 1 + len(idx)] - np.r_[0, c[:len(idx) - 1]]
    return d, w


def turn_events(z, w, out_deg=150.0, dip_lo=45.0, dip_hi=150.0, deep_egl=2.5, cut_px=6):
    """two error signs in the turning (2026-11-26, from the user's flags on version 7):
    outward: a turn of out_deg or more outward within 100 um, off the cut surface. Folium tips are broad, so this is the
      line going round a thin tip; in version 8 these had ~40 um columns with no IGL (EGL slivers: loops, some too short
      for short_runs' 150 um).
    dip: an inward turn of dip_lo to dip_hi within 100 um on the open surface (no cut within cut_px) over EGL deeper than
      deep_egl x the section's median EGL: the mouth of a fused fissure the line passes over with no cut (178 at 2.2 mm
      in version 7, the user's flag; it was the only one in the four flagged sections).
    Returns boolean masks (outward, dip) along the line."""
    L, valid, cs, mid, Q = z["L"], z["valid"], z["cs"], z["mid"].astype(bool), z["Q"]
    H, W = mid.shape
    qi = np.clip(np.round(Q).astype(int), 0, [H - 1, W - 1])
    dmid = ndi.distance_transform_edt(~mid)[qi[:, 0], qi[:, 1]]
    e = (L == 2) & valid
    egl = np.where(e.any(1), np.argmin(e, axis=1), 0) * AF.STEP
    egl = np.where(e.all(1), valid.sum(1) * AF.STEP, egl)
    ok = ~cs & (egl > 0)
    med = float(np.median(egl[ok])) if ok.any() else 30.0
    deep = ndi.maximum_filter1d(egl, 51) > deep_egl * med
    outward = (w >= out_deg) & ~cs
    dip = (w <= -dip_lo) & (w > -dip_hi) & ~cs & (dmid > cut_px)
    lb, k = ndi.label(dip)
    keep = np.zeros_like(dip)
    for j in range(1, k + 1):
        m = lb == j
        if deep[m].any():
            keep |= m
    return outward, keep


def spans(m):
    lb, k = ndi.label(m)
    return [(np.flatnonzero(lb == j)[0], np.flatnonzero(lb == j)[-1] + 1) for j in range(1, k + 1)]


def panel(ax, z, title, flags=()):
    d, w = turning(z["n"], z["piece"])
    x = np.arange(len(w)) * AF.STEP / 1000
    for a, b in spans(z["cs"]):
        ax.axvspan(x[a], x[min(b, len(x) - 1)], color=CUT, alpha=0.35, lw=0)
    for a, b in AF.short_runs(z["L"], z["valid"], z["cs"]):
        ax.axvspan(x[a], x[b], color=LOOP, alpha=0.22, lw=0)
    for y in (-180, 180):
        ax.axhline(y, color=INK2, lw=0.8, ls=(0, (4, 3)), zorder=1)
    ax.axhline(0, color=GRID, lw=1.0, zorder=1)
    ax.plot(x, w, color=INK, lw=1.0, zorder=3)
    for f in flags:
        xi = f["i"] * AF.STEP / 1000
        ax.plot([xi], [228], marker="v", ms=8, color=FLAG, mec="white", mew=1.0, zorder=4, clip_on=False)
    for b in np.flatnonzero(np.diff(z["piece"])) + 1:
        ax.axvline(x[b], color=INK, lw=1.2)
    ax.set_ylim(-240, 240)
    ax.set_yticks([-180, -90, 0, 90, 180])
    ax.set_xlim(0, x[-1])
    ax.set_title(title, loc="left", fontsize=10, color=INK, pad=12)
    ax.tick_params(colors=INK2, labelsize=8.5)
    for s_ in ("top", "right"):
        ax.spines[s_].set_visible(False)
    for s_ in ("left", "bottom"):
        ax.spines[s_].set_color(GRID)
    ax.grid(axis="x", color=GRID, lw=0.6)
    return d, w


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    flags = {int(f.stem[3:]): json.loads(f.read_text()).get("spots", []) for f in FLAGS.glob("sec*.json")}
    fig, axes = plt.subplots(2 * len(SECS), 1, figsize=(15, 2.1 * 2 * len(SECS) + 0.8), constrained_layout=True)
    rows = []
    for j, s in enumerate(SECS):
        for k, (ver, src) in enumerate((("version 7", V7), ("version 8", AF.OUT))):
            z = np.load(src / f"sec{s}.npz")
            ax = axes[2 * j + k]
            nf = len(flags.get(s, [])) if k == 0 else 0
            ttl = f"Section {s}, {ver}" + (f" — your {nf} flags (blue)" if nf else "")
            d, w = panel(ax, z, ttl, flags.get(s, []) if k == 0 else ())
            runs = AF.short_runs(z["L"], z["valid"], z["cs"])
            rows.append(dict(sec=s, version=ver, line_mm=round(len(w) * AF.STEP / 1000, 2), loops=len(runs),
                             inward_uturns=int(ndi.label(w <= -150)[1]), outward_uturns=int(ndi.label(w >= 150)[1])))
            ax.set_ylabel("deg / 100 µm", fontsize=8.5, color=INK2)
    axes[-1].set_xlabel("mm along the line (from the start, clockwise)", fontsize=9, color=INK2)
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D
    handles = [Line2D([], [], color=INK, lw=1.0, label="column angle change over the next 100 µm (+ outward, − into a cut)"),
               Line2D([], [], color=INK2, lw=0.8, ls=(0, (4, 3)), label="±180° (a U-turn)"),
               Patch(color=LOOP, alpha=0.35, label="line going round a strip of EGL (short columns)"),
               Patch(color=CUT, alpha=0.5, label="cut surface"),
               Line2D([], [], color=FLAG, marker="v", ls="", ms=8, label="your flag")]
    fig.legend(handles=handles, loc="outside upper center", ncol=5, frameon=False, fontsize=9)
    f = OUT / "turning_v7_v8.png"
    fig.savefig(f, dpi=110)
    pd.DataFrame(rows).to_csv(OUT / "turning.csv", index=False)
    print(pd.DataFrame(rows).to_string())
    print("saved", f)


if __name__ == "__main__":
    main()
