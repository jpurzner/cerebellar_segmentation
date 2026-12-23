"""Panel I of the NeuN figure in two black-and-white versions, at figure size (2026-12-20):
black outlines on white (in the figure) and white outlines on black (matches the gallery's black tiles).

    python3 scripts/neun_I_bw.py   # -> figures/neun/I_bw_options.pdf, .png
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).parent))
import neun_figure as NF  # noqa: E402

S, plt = NF.S, NF.plt
W, H = 6.4, 2.25


def main():
    outl = NF.load_outlines()
    fig = plt.figure(figsize=(W, H))
    for k, (col, bg, nm) in enumerate([("black", "white", "a  black on white (in the figure)"), ("white", "black", "b  white on black")]):
        x0 = 0.3 + k * 3.1
        fig.text(x0 / W, 1 - 0.1 / H, nm, ha="left", va="top", fontsize=8.5, fontweight="bold")
        for i, g in enumerate(("WT", "cKO")):
            ax = fig.add_axes([(x0 + i * 1.45) / W, 1 - (0.55 + 1.3) / H, 1.3 / W, 1.3 / H])
            NF.all_nuclei(ax, outl[g], color=col, bg=bg, ink=45.0 if col == "black" else 60.0)
            ax.set_title(f"{NF.GENO[g]}, all nuclei", **{**NF.TITLE, "fontsize": 7.5})
    fig.canvas.draw()
    probs = S.qa(fig)
    NF.OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(NF.OUT / "I_bw_options.pdf", dpi=400)
    fig.savefig(NF.OUT / "I_bw_options.png", dpi=250)
    plt.close(fig)
    print("I_bw_options: layout problems:", len(probs), probs)


if __name__ == "__main__":
    main()
