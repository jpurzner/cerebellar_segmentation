"""
Flattened H3K27me3 slides (2026-11-29; the user: "flatten the h3k27me3 sections").

The five H3K27me3 sections (h3k27_layers.py: positions 1-5, one per animal; 3 WT, the others Ezh2 cKO) flattened as the
EdU slides (edu_flatten.flatten_core: trim of the pia rim, fissure cuts from the fused EGL, the clockwise walk, columns,
find-repair-repeat), on either layer set (H3_LAYERS):
  neun (default)  the network on DAPI + NeuN (the 488 page), sparse "EGL" turned to ML (h3k27_layers L_neun)
  dapi            the network on DAPI alone (h3k27_layers L)
Outputs in outputs/h3k27_flatten/<source>/. Neither set flattens best on every section (2026-11-29: DAPI + NeuN less error
left on positions 2, 3, 5, DAPI alone on 1 and 4), so best() keeps, per section, the one with less error left (ties: DAPI +
NeuN) in outputs/h3k27_flatten/best/, the set the page shows. The choice uses only the line's error signs, not H3K27me3.

Strips (2 um x 2 um, 300 um deep) of the raw H3K27me3 (page 0), NeuN (page 1) and DAPI (page 2), and every DAPI nucleus
placed on its column (the nearest column sample within 4 um) with its H3K27me3 per DAPI: h3k27_layers.h3_by_layer's
measure (DAPI maxima, 2.5 um disk, minus a floor = the page's 5th percentile in tissue, log(H3K27me3 / DAPI)), on all
the nuclei instead of a sample of 20000, minus the median of the section's white-matter nuclei (the layers' WM, whole
section). Then the profile by depth (profile()): 0-1 EGL, 1-2 ML, 2-3 IGL, 3-4 the first 100 um below the IGL, each
column's own boundaries, as the EdU profile.

    python3 scripts/h3k27_flatten.py                   # DAPI + NeuN layers, all five
    H3_LAYERS=dapi python3 scripts/h3k27_flatten.py    # DAPI-only layers
    python3 scripts/h3k27_flatten.py h3_pos4           # some
    python3 scripts/h3k27_flatten.py best              # per section the set with less error left -> best/
    python3 scripts/h3k27_flatten.py renuclei          # re-measure the nuclei (clipped flags, H3K27me3 alone), no
                                                       # new flattening; then "best" again

Nuclei: the DAPI maxima find about 20-27 thousand per section, fewer than the nuclei in the dense EGL and IGL (a two to
three times denser detection, 1 um smoothing and 2 um apart, moves the layer medians by 0.07 or less on positions 1, 3, 5).
"""
import json
import os
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import edu_flatten as EF  # noqa: E402
import h3k27_layers as HL  # noqa: E402
import allen_flatten as AF  # noqa: E402
import flatten as F  # noqa: E402

SOURCE = os.environ.get("H3_LAYERS", "neun")
KEY = dict(neun=("L_neun", "P_neun", "lab_neun"), dapi=("L", "P", "lab")).get(SOURCE)   # "best": the page's set, see best()
ROOT = EF.ROOT
H3 = HL.OUT
OUT = ROOT / "outputs/h3k27_flatten" / SOURCE
GRID = EF.GRID
STEP = EF.STEP
LOW = np.log(0.25)                          # "low": under a quarter of the white-matter level


def _layers(id_):
    return np.load(H3 / f"{id_}.npz")[KEY[0]]


def _prob(id_):
    return np.load(H3 / f"{id_}.npz")[KEY[1]].astype(np.float32)


# edu_flatten reads its inputs through these (set at import, so the pool's workers get them too)
EF.EDU = H3                                 # grids(): X[0] (DAPI) and nothing else
EF.OUT = OUT
EF.layers = _layers
EF.prob = _prob


def sections():
    return [s for s in HL.sections() if s["pos"] is not None]


def meta(id_):
    return {s["id"]: s for s in sections()}[id_]


def nuclei(raw, tg, lab):
    """every DAPI maximum, measured as h3k27_layers.h3_by_layer (no subsample): position on the network grid, the layer
    it falls in (lab), DAPI bright enough to measure (over a quarter of the median), log(H3K27me3 / DAPI) and
    log(NeuN / DAPI)."""
    from skimage.feature import peak_local_max
    PX = HL.PX
    pg = [ndi.gaussian_filter(raw[k].astype(np.float32), 0.5 / PX) for k in range(3)]
    T = ndi.zoom(tg.astype(np.float32), (raw.shape[1] / tg.shape[0], raw.shape[2] / tg.shape[1]), order=0)[:raw.shape[1], :raw.shape[2]] > 0.5
    floor = [float(np.percentile(p[::4, ::4][T[::4, ::4]], 5)) for p in pg]
    dp = peak_local_max(ndi.gaussian_filter(raw[2].astype(np.float32), 1.5 / PX), min_distance=int(3 / PX), threshold_rel=0.05)
    R = int(np.ceil(2.5 / PX))
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
    disk = np.argwhere(np.hypot(yy, xx) * PX <= 2.5) - R
    dp = dp[(dp[:, 0] >= R) & (dp[:, 0] < raw.shape[1] - R) & (dp[:, 1] >= R) & (dp[:, 1] < raw.shape[2] - R)]
    m = []
    for p, f in zip(pg, floor):
        v = np.empty(len(dp), np.float32)
        for a in range(0, len(dp), 50000):
            d_ = dp[a:a + 50000]
            v[a:a + 50000] = np.mean(p[d_[:, 0, None] + disk[None, :, 0], d_[:, 1, None] + disk[None, :, 1]], 1) - f
        m.append(v)
    del pg
    sat = {}                                   # any raw pixel in the disk at the camera's maximum (12 bit: 4095)
    for k, pg_ in (("dapi", 2), ("h3", 0)):
        top = int(raw[pg_].max())
        v = np.zeros(len(dp), bool)
        for a in range(0, len(dp), 50000):
            d_ = dp[a:a + 50000]
            v[a:a + 50000] = (raw[pg_][d_[:, 0, None] + disk[None, :, 0], d_[:, 1, None] + disk[None, :, 1]] >= min(top, 4095)).any(1)
        sat[k] = v
    gy, gx = (lab.shape[0] - 1) / (raw.shape[1] - 1), (lab.shape[1] - 1) / (raw.shape[2] - 1)
    g = np.c_[dp[:, 0] * gy, dp[:, 1] * gx]
    li = lab[np.clip(np.round(g[:, 0]).astype(int), 0, lab.shape[0] - 1), np.clip(np.round(g[:, 1]).astype(int), 0, lab.shape[1] - 1)]
    good = m[2] > 0.25 * np.median(m[2])
    h3 = np.log(np.maximum(m[0], 1.0) / np.maximum(m[2], 1.0))
    nn = np.log(np.maximum(m[1], 1.0) / np.maximum(m[2], 1.0))
    h3a = np.log(np.maximum(m[0], 1.0))         # H3K27me3 alone (no DAPI), for the clipped-DAPI check
    return dict(g=g, li=li, good=good, h3=h3.astype(np.float32), neun=nn.astype(np.float32), h3a=h3a.astype(np.float32),
                sat_dapi=sat["dapi"], sat_h3=sat["h3"])


def raw_strips(raw, X, valid, gshape):
    """the raw pages sampled on the columns, 2 um apart (smoothed 1 um); the network grid is corner-aligned with the raw."""
    H, W = raw.shape[1:]
    sy, sx = (H - 1) / (gshape[0] - 1), (W - 1) / (gshape[1] - 1)
    N, Dn = valid.shape
    pts = np.stack([X[..., 0].ravel() * sy, X[..., 1].ravel() * sx])
    out = {}
    for k, p in (("h3", 0), ("neun", 1), ("dapi", 2)):
        a = ndi.gaussian_filter(raw[p].astype(np.float32), 1.0 / HL.PX)
        out[k] = np.where(valid, ndi.map_coordinates(a, pts, order=1, mode="nearest").reshape(N, Dn), 0).astype(np.float32)
        del a
    return out, (sy, sx)


def on_strip(nuc, X, valid):
    """the nuclei on the strip: index into nuc and (i, k) of the nearest column sample within 4 um."""
    from scipy.spatial import cKDTree
    ii, kk = np.nonzero(valid)
    tree = cKDTree(X[ii, kk])
    d, j = tree.query(nuc["g"], distance_upper_bound=4.0 / GRID)
    ok = np.isfinite(d)
    return np.flatnonzero(ok).astype(np.int32), np.c_[ii[j[ok]], kk[j[ok]]].astype(np.int32)


def flatten_one(id_):
    t0 = time.time()
    res, P = EF.flatten_core(id_)
    Q, n, piece, X, valid, L, cs, req = P["Q"], P["n"], P["piece"], P["X"], P["valid"], P["L"], P["cs"], P["req"]
    s = meta(id_)
    raw = HL.load(s)
    Zl = np.load(H3 / f"{id_}.npz")
    tg = Zl["X"][4].astype(np.float32) > 0.5
    S, scale = raw_strips(raw, X, valid, P["g"].shape)
    nuc = nuclei(raw, tg, Zl[KEY[2]])
    del raw
    idx, pk = on_strip(nuc, X, valid)
    wm = nuc["good"] & (nuc["li"] == 4)
    ref = float(np.median(nuc["h3"][wm]))
    ref_n = float(np.median(nuc["neun"][wm]))
    res.update(pos=s["pos"], genotype=s["genotype"], layers=SOURCE, nuclei=int(len(nuc["h3"])), nuclei_on_strip=int(len(idx)),
               wm_nuclei=int(wm.sum()), h3_wm_ref=round(ref, 3))
    OUT.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(OUT / f"{id_}.npz", Q=Q.astype(np.float32), n=n.astype(np.float32), piece=piece, X=X.astype(np.float32),
                        valid=valid, ok=req, cs=cs, L=L, g=P["g"], mid=P["mid"], cut=P["cut"], holes=P["holes"], bands=P["bands"],
                        **{f"err_{k}": v for k, v in P["err"].items()}, ed=P["ed"].astype(np.float32),
                        **{f"S_{k}": v.astype(np.float16) for k, v in S.items()}, scale=np.array(scale),
                        pk=pk, pk_h3=(nuc["h3"][idx] - ref).astype(np.float32), pk_neun=(nuc["neun"][idx] - ref_n).astype(np.float32),
                        pk_good=nuc["good"][idx], pk_li=nuc["li"][idx], **nuc_extra(nuc, idx))
    res["seconds"] = round(time.time() - t0, 1)
    print(json.dumps({k: v for k, v in res.items() if k != "repair_log"}), flush=True)
    return res


def nuc_extra(nuc, idx):
    """the clipped-pixel flags and H3K27me3 alone (vs the median of the unclipped white-matter nuclei) of the nuclei on
    the strip."""
    wm = nuc["good"] & (nuc["li"] == 4) & ~nuc["sat_h3"]
    return dict(pk_satd=nuc["sat_dapi"][idx], pk_sath=nuc["sat_h3"][idx], pk_h3a=(nuc["h3a"][idx] - float(np.median(nuc["h3a"][wm]))).astype(np.float32))


def renuclei(src):
    """re-measure the nuclei of a flattened set (outputs/h3k27_flatten/<src>) without flattening again: adds the clipped
    flags (pk_satd, pk_sath), H3K27me3 alone (pk_h3a) and, for H3K27me3/DAPI on unclipped nuclei only, the white-matter
    reference of the unclipped white-matter nuclei (pk_h3u). 2026-11-29: DAPI is at the camera's maximum on 3-33 % of
    the EGL's pixels (positions 4, 5 most; the WT 11 %), which makes H3K27me3/DAPI read high."""
    d = ROOT / "outputs/h3k27_flatten" / src
    fs = pd.read_csv(d / "summary.csv")
    key = {"neun": "lab_neun", "dapi": "lab"}
    for r in fs.itertuples():
        f = d / f"{r.id}.npz"
        Z = dict(np.load(f))
        Zl = np.load(H3 / f"{r.id}.npz")
        raw = HL.load(meta(r.id))
        nuc = nuclei(raw, Zl["X"][4].astype(np.float32) > 0.5, Zl[key[r.layers]])
        del raw
        idx, pk = on_strip(nuc, Z["X"], Z["valid"])
        assert np.array_equal(pk, Z["pk"]), r.id
        ok = nuc["good"] & ~nuc["sat_dapi"] & ~nuc["sat_h3"]
        ref_u = float(np.median(nuc["h3"][ok & (nuc["li"] == 4)]))
        Z.update(nuc_extra(nuc, idx), pk_h3u=(nuc["h3"][idx] - ref_u).astype(np.float32))
        np.savez_compressed(f, **Z)
        sd = nuc["sat_dapi"] & nuc["good"]
        print(src, r.id, "DAPI clipped:", {n: round(float(sd[nuc["li"] == c].mean()), 3) for c, n in ((1, "EGL"), (2, "ML"), (3, "IGL"), (4, "WM"))}, flush=True)
    prof = {r.id: dict(profile(np.load(d / f"{r.id}.npz")), pos=int(r.pos), genotype=r.genotype,
                       unclipped=profile(np.load(d / f"{r.id}.npz"), "unclipped"), h3_alone=profile(np.load(d / f"{r.id}.npz"), "h3_alone"))
            for r in fs.itertuples()}
    (d / "profile.json").write_text(json.dumps(prof, indent=1))
    for id_, p in prof.items():
        print(src, id_, p["genotype"], *(f"{m}: " + " ".join(f"{k} {v['med']:+.2f}" for k, v in q["layers"].items() if v["med"] is not None)
                                        for m, q in (("all", p), ("unclipped", p["unclipped"]), ("H3 alone", p["h3_alone"]))), sep="\n   ", flush=True)


# ------------------------------------------------------------------------------------------------------ profile
def depth(Z):
    """each strip column's own EGL bottom and fitted IGL top / bottom (F.igl_line), and the columns to use (off the cut
    surface, EGL at the top, the IGL line fitted under them), as edu_flatten_page.edu_profile."""
    L, valid, ok = Z["L"], Z["valid"], Z["ok"]
    sc = (F.coverage(L, valid, EF.FPRM) & ~Z["cs"]) | ok
    il = F.igl_line(L, valid, sc, EF.FPRM)
    eb, ftop, fbot = il["eb"], il["ftop"], il["fbot"]
    lead = AF.egl_lead(L, valid)
    good = ok & np.isfinite(eb) & np.isfinite(ftop) & np.isfinite(fbot) & (lead == 0) & (ftop > eb) & (fbot > ftop)
    return eb, ftop, fbot, good


def rel_depth(k, eb, ftop, fbot):
    d = (k + 0.5) * STEP
    u = np.where(d < eb, d / eb, np.where(d < ftop, 1 + (d - eb) / (ftop - eb), np.where(d < fbot, 2 + (d - ftop) / (fbot - ftop), 3 + (d - fbot) / 100.0)))
    return d, u


def profile(Z, mode="all"):
    """H3K27me3 per DAPI (vs the section's white matter) of the nuclei on the strip, by depth: medians and the share
    under a quarter of the white-matter level, per 0.1 of relative depth and per 10 um; per layer band.
    mode "all": every nucleus (as first published); "unclipped": nuclei with no DAPI or H3K27me3 pixel at the camera's
    maximum, against the unclipped white-matter nuclei; "h3_alone": H3K27me3 without DAPI, nuclei with no clipped
    H3K27me3 pixel, against the white-matter nuclei's H3K27me3."""
    eb, ftop, fbot, good = depth(Z)
    pk = Z["pk"]
    use = good[pk[:, 0]] & Z["pk_good"]
    v = Z["pk_h3"]
    if mode == "unclipped":
        use = use & ~Z["pk_satd"] & ~Z["pk_sath"]
        v = Z["pk_h3u"]
    elif mode == "h3_alone":
        use = use & ~Z["pk_sath"]
        v = Z["pk_h3a"]
    i, k = pk[use, 0], pk[use, 1]
    v = v[use]
    d, u = rel_depth(k, eb[i], ftop[i], fbot[i])
    keep = u < 4
    d, u, v, i = d[keep], u[keep], v[keep], i[keep]

    def binned(x, edges):
        b = np.digitize(x, edges) - 1
        med, low, cnt = [], [], []
        for j in range(len(edges) - 1):
            w = v[b == j]
            cnt.append(int(len(w)))
            med.append(round(float(np.median(w)), 3) if len(w) >= 30 else None)
            low.append(round(float(np.mean(w < LOW)), 3) if len(w) >= 30 else None)
        return med, low, cnt
    mu, lu, nu = binned(u, np.arange(0, 4.001, 0.1))
    md, ld, nd = binned(d, np.arange(0, 300.1, 10))
    bands = dict(egl_outer=u < 0.5, egl_inner=(u >= 0.5) & (u < 1), ml=(u >= 1) & (u < 2), igl=(u >= 2) & (u < 3), below=u >= 3)
    lay = {k_: dict(n=int(m_.sum()), med=round(float(np.median(v[m_])), 3) if m_.sum() >= 30 else None,
                    low=round(float(np.mean(v[m_] < LOW)), 3) if m_.sum() >= 30 else None) for k_, m_ in bands.items()}
    mm_line = good.sum() * STEP / 1000
    return dict(mm_line=round(float(mm_line), 2), n=int(len(v)), med_u=mu, low_u=lu, n_u=nu, med_d=md, low_d=ld, n_d=nd, layers=lay,
                egl_um=round(float(np.median(eb[good])), 1), ml_um=round(float(np.median((ftop - eb)[good])), 1),
                igl_um=round(float(np.median((fbot - ftop)[good])), 1))


def run(which=None, procs=5):
    from multiprocessing import Pool
    todo = which or [s["id"] for s in sections()]
    with Pool(min(procs, len(todo))) as pool:
        rows = pool.map(flatten_one, todo, chunksize=1)
    if not which:
        pd.DataFrame([{k: (json.dumps(v) if isinstance(v, (list, dict)) else v) for k, v in r.items()} for r in rows]).to_csv(OUT / "summary.csv", index=False)
        prof = {r["id"]: dict(profile(np.load(OUT / f"{r['id']}.npz")), pos=r["pos"], genotype=r["genotype"]) for r in rows}
        (OUT / "profile.json").write_text(json.dumps(prof, indent=1))
        for id_, p in prof.items():
            print(id_, p["genotype"], {k: v["med"] for k, v in p["layers"].items()}, flush=True)
    return rows


def best():
    """per section the layer set whose flattening has less error left (ties: DAPI + NeuN) -> outputs/h3k27_flatten/best/
    (npz, summary.csv with the set in "layers" and the other set's error in "err_um_other", profile.json)."""
    import shutil
    base = ROOT / "outputs/h3k27_flatten"
    a = pd.read_csv(base / "neun/summary.csv").set_index("id")
    b = pd.read_csv(base / "dapi/summary.csv").set_index("id")
    pa = json.loads((base / "neun/profile.json").read_text())
    pb = json.loads((base / "dapi/profile.json").read_text())
    dst = base / "best"
    dst.mkdir(parents=True, exist_ok=True)
    rows, prof = [], {}
    for id_ in a.index:
        use_n = a.loc[id_, "err_um_final"] <= b.loc[id_, "err_um_final"]
        src, r, o = ("neun", a, b) if use_n else ("dapi", b, a)
        shutil.copy2(base / src / f"{id_}.npz", dst / f"{id_}.npz")
        row = r.loc[id_].to_dict()
        rows.append(dict(id=id_, **row, err_um_other=int(o.loc[id_, "err_um_final"])))
        prof[id_] = (pa if use_n else pb)[id_]
        print(id_, src, int(r.loc[id_, "err_um_final"]), "vs", int(o.loc[id_, "err_um_final"]), flush=True)
    pd.DataFrame(rows).to_csv(dst / "summary.csv", index=False)
    (dst / "profile.json").write_text(json.dumps(prof, indent=1))


if __name__ == "__main__":
    if sys.argv[1:] == ["best"]:
        best()
    elif sys.argv[1:2] == ["renuclei"]:
        for src in sys.argv[2:] or ["neun", "dapi"]:
            renuclei(src)
    else:
        run(sys.argv[1:] or None)
