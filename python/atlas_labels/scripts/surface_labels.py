"""
What the edge of the labelled tissue is (2026-12-22; the user: "i would created a new label for the cut surface of the
cerebellum of the deep nuclei. with all of these rules i think we will need to add a label for damage. there are a couple
areas where the egl is torn").

The rules that split the EGL (egl_split.on_grid: outer EGL at the pia, inner EGL at the ML) need to know which edge is
pia. Every background cell bordering the tissue (4 um grid, outputs/pipeline/<id>.npz grid_labels) gets one label:

  PIA     the outer surface the section is unrolled along, the meninges in fissures, and the fissure cuts (mid: the line
          between two fused folia)
  CUT     the cut surface: where the cerebellum was cut free at the deep nuclei (and the edge beside the deep region): the
          unrolled line's cut-surface runs (cs, allen_flatten.cut_surface: no EGL within 40 um, white matter within 60 um
          or no ML within 30 um, runs of 200 um or more), with the stretches without EGL that join them or the line's two
          ends (the walk starts at the cut surface)
  TORN    damage: the edge of a torn EGL (below)
  POCKET  enclosed holes at the EGL / ML border: network "ML" taken out by the meninges trim (no straight ray to the IGL
          within 100 um) or by the outside-the-cerebellum step (cut off from the IGL by the EGL, grown 8 um). Their rim is
          inner EGL and ML (median 60-90 % and 10-40 %), so they are not pia; for the split they count as ML.
          A hole counts as pia instead if it lies on a fissure cut or its rim has (almost) no ML, IGL or WM: meninges in a
          fused fissure.

DAMAGE (torn EGL), as a tissue mask (the torn EGL and 12 um around it) and per column of the unrolled line:
  away    the EGL torn off: 10 um or more of the line (off the cut surface) whose columns start with ML, IGL or WM
  flap    EGL that no column of the unrolled line reaches (further than 8 um from every column's EGL samples), 2000 um2 or
          more in one piece and touching the outside (not a piece enclosed by fissure cuts): a flap the unrolling passes by
Damaged columns (their surface point within 12 um of the damage) are not measured in the outer / inner split, and the
split's rules do not apply in the damage.

    python3 scripts/surface_labels.py            # per section: edge lengths by label, damage spots -> outputs/pipeline/surface/
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.spatial import cKDTree

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import quant_layers as QL  # noqa: E402

OUT = CP.OUT / "surface"
PIA, CUT, TORN, POCKET = 1, 2, 3, 4
NAMES = {PIA: "pia", CUT: "cut surface", TORN: "torn EGL", POCKET: "pocket"}
AWAY_UM, FLAP_UM2, FAR_UM, PAD_UM, JOIN_UM = 10.0, 2000.0, 8.0, 12.0, 20.0
K = np.ones((3, 3), bool)


def _runs(m):
    """(start, stop) of the True runs of a 1-D mask."""
    d = np.diff(np.r_[0, m.astype(np.int8), 0])
    return list(zip(np.flatnonzero(d == 1), np.flatnonzero(d == -1)))


def _close_gaps(m, gap, piece):
    """bridge False gaps of up to gap samples between True runs of the same piece."""
    m = m.copy()
    for a, b in _runs(~m):
        if 0 < a and b < len(m) and b - a <= gap and piece[a - 1] == piece[min(b, len(m) - 1)]:
            m[a:b] = True
    return m


def line_classes(Z, C=None):
    """per column of the unrolled line: cut (cut surface) and away (EGL torn off), and the first tissue label."""
    L, valid, cs, piece = Z["L"], Z["valid"], Z["cs"].astype(bool), Z["piece"]
    N = len(L)
    C = C if C is not None else QL.column_layers(L, valid, CP.STEP)
    nv = valid.sum(1)
    first = np.zeros(N, np.uint8)
    for i in range(N):
        t = L[i, :nv[i]]
        t = t[~np.isin(t, (0, 1, 6))]
        first[i] = t[0] if len(t) else 0
    noegl = (C["lead"] < 0) & (nv >= 10) & np.isin(first, (3, 4, 5))
    gap = int(JOIN_UM / CP.STEP)
    # the cut surface: cs runs, grown over the stretches without EGL that join them (gaps up to JOIN_UM bridged), and
    # the stretches without EGL at the line's two ends
    cut = cs.copy()
    ne = _close_gaps(noegl | cs, gap, piece)
    for a, b in _runs(ne):
        if cs[a:b].any() or a == 0 or b == N:
            cut[a:b] = True
    away = noegl & ~cut
    away = _close_gaps(away, gap, piece)
    keep = np.zeros(N, bool)
    for a, b in _runs(away):
        if (b - a) * CP.STEP >= AWAY_UM:
            keep[a:b] = True
    return dict(cut=cut, away=keep & ~cut, first=first)


def labels(id_, Z=None, g=None):
    """-> dict: edge (uint8 grid, the background cells bordering the tissue: PIA / CUT / TORN / POCKET), pia (bool grid:
    PIA cells plus the fissure cuts), pocket (bool grid: POCKET holes, whole), damage (bool grid, tissue), damaged
    (per column), cut_col, away_col (per column), spots (list of dicts: kind, row, col, size)."""
    Z = Z if Z is not None else np.load(CP.OUT / f"{id_}.npz")
    g = g if g is not None else Z["grid_labels"]
    H, W = g.shape
    Q, X, valid, mid = Z["Q"], Z["X"], Z["valid"], Z["mid"].astype(bool)
    C = QL.column_layers(Z["L"], valid, CP.STEP)
    lc = line_classes(Z, C)
    tis = g > 0
    bg = ~tis
    lab, n = ndi.label(bg)
    border = np.unique(np.r_[lab[0], lab[-1], lab[:, 0], lab[:, -1]])
    ext = np.isin(lab, border[border > 0])
    # enclosed holes: pia (meninges in a fused fissure) or a pocket at the EGL / ML border
    pocket = np.zeros(g.shape, bool)
    near_mid = ndi.binary_dilation(mid, K, iterations=2)
    for j in np.setdiff1d(np.unique(lab[bg & ~ext]), [0]):
        h = lab == j
        rim = ndi.binary_dilation(h, K) & ~h
        deep = np.isin(g[rim], (3, 4, 5)).mean()
        if not (near_mid & h).any() and not (near_mid & rim).any() and deep >= 0.05:
            pocket |= h
    ring = bg & ndi.binary_dilation(tis, K)                   # background cells bordering the tissue
    edge = np.zeros(g.shape, np.uint8)
    edge[ring] = PIA
    edge[ring & pocket] = POCKET
    # the cut surface: background ring cells whose nearest line point is on the cut surface (the outside only)
    rc = np.argwhere(ring & ext)
    tq = cKDTree(Q)
    _, qi = tq.query(rc.astype(float))
    oncut = lc["cut"][qi]
    edge[rc[oncut, 0], rc[oncut, 1]] = CUT
    # damage 1, away: tissue at the line points whose EGL is torn off
    spots = []
    damage = np.zeros(g.shape, bool)
    pad = max(int(round(PAD_UM / CP.GRID)), 1)
    awaypts = np.flatnonzero(lc["away"])
    if len(awaypts):
        seed = np.zeros(g.shape, bool)
        qq = np.clip(np.round(Q[awaypts]).astype(int), 0, [H - 1, W - 1])
        seed[qq[:, 0], qq[:, 1]] = True
        d_ = ndi.binary_dilation(seed, K, iterations=pad) & tis
        damage |= d_
        for a, b in _runs(lc["away"]):
            m = np.round(Q[(a + b) // 2]).astype(int)
            spots.append(dict(kind="away", row=int(m[0]), col=int(m[1]), size_um=int((b - a) * CP.STEP), first=int(np.bincount(lc["first"][a:b]).argmax())))
    # damage 2, flap: EGL no column reaches, a large piece touching the outside
    k = np.arange(X.shape[1])[None, :]
    m = (k >= C["lead"][:, None]) & (k < C["eb"][:, None]) & (C["lead"] >= 0)[:, None] & valid
    egl = g == 2
    if m.any() and egl.any():
        d, _ = cKDTree(X[m]).query(np.argwhere(egl).astype(float))
        unc = np.zeros(g.shape, bool)
        unc[tuple(np.argwhere(egl)[d * CP.GRID > FAR_UM].T)] = True
        cl, kc = ndi.label(unc, K)
        sz = np.bincount(cl.ravel(), minlength=kc + 1) * CP.GRID ** 2
        for j in np.flatnonzero(sz >= FLAP_UM2):
            if j == 0:
                continue
            p = cl == j
            rim = ndi.binary_dilation(p, K) & ~p
            if ext[rim].mean() < 0.15:                        # enclosed by fissure cuts: not on the outside
                continue
            damage |= ndi.binary_dilation(p, K, iterations=pad) & tis
            c = np.argwhere(p).mean(0).round().astype(int)
            spots.append(dict(kind="flap", row=int(c[0]), col=int(c[1]), size_um=int(sz[j])))
    torn = ring & ndi.binary_dilation(damage, K) & (edge != CUT)
    edge[torn] = TORN
    # damaged columns: their surface point within PAD_UM of the damage
    if damage.any():
        dd = ndi.distance_transform_edt(~damage) * CP.GRID
        qq = np.clip(np.round(Q).astype(int), 0, [H - 1, W - 1])
        damaged = dd[qq[:, 0], qq[:, 1]] <= PAD_UM
    else:
        damaged = np.zeros(len(Q), bool)
    pia = (edge == PIA) | (mid & tis & ~damage)
    return dict(edge=edge, pia=pia, pocket=pocket, damage=damage, damaged=damaged, cut_col=lc["cut"], away_col=lc["away"], spots=spots)


def main():
    rows, spots = [], []
    OUT.mkdir(parents=True, exist_ok=True)
    for s in CP.SECTIONS:
        id_ = s["id"]
        Z = np.load(CP.OUT / f"{id_}.npz")
        S = labels(id_, Z)
        e = S["edge"]
        C = QL.column_layers(Z["L"], Z["valid"], CP.STEP)
        ok = Z["ok"].astype(bool) & (C["lead"] >= 0) & (C["it"] > C["eb"])
        r = dict(section=id_, genotype=s["genotype"], imaging=s["imaging"],
                 **{f"edge_{NAMES[c].replace(' ', '_')}_um": int((e == c).sum() * CP.GRID) for c in (PIA, CUT, TORN, POCKET)},
                 cut_line_um=int(S["cut_col"].sum() * CP.STEP), cs_line_um=int(Z["cs"].sum() * CP.STEP),
                 damage_mm2=round(float(S["damage"].sum() * CP.GRID ** 2 / 1e6), 4), damaged_line_um=int(S["damaged"].sum() * CP.STEP),
                 damaged_of_measured=round(float((S["damaged"] & ok).sum() / max(ok.sum(), 1)), 4),
                 n_away=sum(p["kind"] == "away" for p in S["spots"]), n_flap=sum(p["kind"] == "flap" for p in S["spots"]))
        rows.append(r)
        spots += [dict(section=id_, **p) for p in S["spots"]]
        np.savez_compressed(OUT / f"{id_}.npz", edge=e, pocket=S["pocket"], damage=S["damage"], damaged=S["damaged"], cut_col=S["cut_col"], away_col=S["away_col"])
        print(r, flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(OUT / "sections.csv", index=False)
    pd.DataFrame(spots).to_csv(OUT / "damage_spots.csv", index=False)
    pd.set_option("display.width", 250)
    print(d.to_string(index=False))
    print(pd.DataFrame(spots).to_string(index=False))


if __name__ == "__main__":
    main()
