"""
End-to-end smoke test of the quantification chain before any model exists: for each marker gene,
how much of its ISH signal falls in the rough EGL mask (the prelabel's class 3) against the rest of
the tissue, in sections near the midline.

    python marker_check.py [--data DIR] [--midline-um 400]

Signal: the ISH channel of the colour unmixing in stain.py. The EGL mask comes from the unmixed
counterstain only (make_label_set.prelabel), so the gene's own signal cannot shape the mask.

This is a sanity check of download -> mask -> signal -> per-compartment number, not a result: the
EGL mask is a density threshold and "rest" includes brainstem and every other cerebellar layer.
EGL-enriched genes (Atoh1, Mycn, Pax6, Zic1, Barhl1, Cntn2, Nhlh1, Neurod1) should score > 1;
Purkinje, white-matter and nuclear genes < 1; Chat near 0 signal everywhere.

Writes <data>/marker_check.tsv and <data>/marker_check.jpg.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np
from PIL import Image

sys.path.insert(0, str(Path(__file__).resolve().parent))
from download_p4 import DEFAULT_OUT  # noqa: E402
from make_label_set import prelabel  # noqa: E402
from stain import unmix  # noqa: E402


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", type=Path, default=DEFAULT_OUT)
    ap.add_argument("--midline-um", type=float, default=400.0)
    args = ap.parse_args()

    rows = [r for r in json.loads((args.data / "manifest.json").read_text())
            if r["treatment"] == "ISH" and r["from_midline_um"] <= args.midline_um]
    res = {}
    for r in sorted(rows, key=lambda r: (r["gene"], r["section_number"])):
        rgb = np.asarray(Image.open(args.data / r["file"]).convert("RGB"))
        pl = prelabel(rgb, r["resolution_um"], r["treatment"])
        sig = unmix(rgb)[1]
        egl, rest = pl == 3, pl == 1
        if egl.sum() < 1000 or rest.sum() < 1000:
            continue
        res.setdefault(r["gene"], []).append(dict(
            section=r["section_number"], egl=float(sig[egl].mean()), rest=float(sig[rest].mean()),
            expected=r["expected"]))
    lines = ["gene\tn_sections\tmean_signal_EGL\tmean_signal_rest\tEGL_over_rest\texpected"]
    summary = []
    for g, rs in res.items():
        e, o = np.mean([x["egl"] for x in rs]), np.mean([x["rest"] for x in rs])
        summary.append((g, len(rs), e, o, e / max(o, 1e-6), rs[0]["expected"]))
    summary.sort(key=lambda s: -s[4])
    for s in summary:
        lines.append(f"{s[0]}\t{s[1]}\t{s[2]:.4f}\t{s[3]:.4f}\t{s[4]:.2f}\t{s[5]}")
    (args.data / "marker_check.tsv").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(8, 0.32 * len(summary) + 1.2))
    names = [s[0] for s in summary][::-1]
    vals = [s[4] for s in summary][::-1]
    ax.barh(names, vals, color=["#3a7bd5" if v >= 1 else "#c0504d" for v in vals])
    ax.axvline(1, color="k", lw=0.8)
    ax.set_xscale("log")
    ticks = [0.1, 0.2, 0.5, 1, 2, 5, 10, 20]
    lo, hi = min(vals) / 1.3, max(vals) * 1.3
    ax.set_xlim(lo, hi)
    ax.set_xticks([t for t in ticks if lo <= t <= hi])
    ax.set_xticklabels([f"{t:g}" for t in ticks if lo <= t <= hi])
    ax.minorticks_off()
    ax.set_xlabel("ISH signal in rough EGL mask / rest of tissue (log scale)")
    ax.set_title(f"P4 marker check, sections within {args.midline_um:.0f} um of midline")
    for i, s in enumerate(summary[::-1]):
        ax.text(1.02, i, s[5], transform=ax.get_yaxis_transform(), fontsize=7, va="center")
    fig.tight_layout()
    fig.savefig(args.data / "marker_check.jpg", dpi=130, bbox_inches="tight")


if __name__ == "__main__":
    main()
