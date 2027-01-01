"""
What is on the EdU slides' second page, and which positions are Ezh2 cKO (2026-11-28; the user: "can you pull the ezh2
cko status on these sections, and is there also neun in the stains?").

    python3 scripts/edu_channel_check.py second   # page 1 of the EdU slides: NeuN, or EdU leaking in?
    python3 scripts/edu_channel_check.py h3k27    # H3K27me3 slides (positions 1-3): granule layers vs the rest

Answers (2026-11-28): the user checked the images, and page 1 of the EdU slides is p27, not NeuN. Fitted on DAPI and EdU
together, EdU adds little to page 1 (0.01-0.10 vs 0.14-0.57 for DAPI): EdU+ nuclei are brighter mostly from DNA content.
H3K27me3 (page 0 of its slides) per DAPI, granule layers vs white matter, positions 1/2/3: EGL -1.13/-0.96/-0.62,
IGL -0.31/-0.30/-0.09 (log); EGL nuclei under 1/4 of the white-matter level 33%/14%/1%. That fits the notebook map
(1, 2 cKO; 3 WT). Positions 4 and 5 have empty H3K27me3 files.

second: every EdU+ nucleus (seg_edu peaks above T) and a sample of EdU- DAPI nuclei are measured on the raw pages as
the mean in a 2.5 um disk over the median of a 6-12 um ring (log). If page 1 is EdU leaking in, its excess rises with
the EdU excess in every layer, white matter and the trimmed meninges rim included (no neurons there). If it is NeuN,
EdU+ cells in the white matter and rim are no brighter than their neighbours, and the excess is confined to granule
cells that have left the cycle (inner EGL, IGL).
"""
import json
import sys
from pathlib import Path

import numpy as np
import tifffile
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))

ROOT = Path(__file__).resolve().parents[1]
EDU = ROOT / "outputs/seg/edu"
OUT = ROOT / "outputs/edu_channels"
H3 = Path.home() / "Dropbox/images/edu_repeat/2018_05_22_h3k27me3_ezh2ko"
PX = 0.5119
NAMES = {0: "outside", 1: "EGL", 2: "ML", 3: "IGL", 4: "WM", 5: "rim"}


def ring_ratio(img, rr, cc, r_in=2.5, a0=6.0, a1=12.0):
    """log(mean in a disk of r_in um / median of the a0-a1 um ring) at raw pixel centres rr, cc."""
    R = int(np.ceil(a1 / PX))
    yy, xx = np.mgrid[-R:R + 1, -R:R + 1] * PX
    d = np.hypot(yy, xx)
    disk = np.argwhere(d <= r_in) - R
    ring = np.argwhere((d >= a0) & (d <= a1)) - R
    H, W = img.shape
    ok = (rr >= R) & (rr < H - R) & (cc >= R) & (cc < W - R)
    out = np.full(len(rr), np.nan, np.float32)
    for i in np.flatnonzero(ok):
        c = img[rr[i] + disk[:, 0], cc[i] + disk[:, 1]].mean()
        b = np.median(img[rr[i] + ring[:, 0], cc[i] + ring[:, 1]])
        out[i] = np.log(max(c, 1.0) / max(b, 1.0))
    return out


def second(ids=None, n_neg=4000, seed=0):
    import edu_flatten as EF
    from skimage.feature import peak_local_max
    meta = {m["id"]: m for m in json.loads((EDU / "meta.json").read_text())}
    ids = ids or list(meta)
    rng = np.random.default_rng(seed)
    OUT.mkdir(parents=True, exist_ok=True)
    res = {}
    for id_ in ids:
        Z = np.load(EDU / f"{id_}.npz")
        raw = tifffile.imread(meta[id_]["path"]).astype(np.float32)
        pg = [ndi.gaussian_filter(raw[k], 0.5 / PX) for k in range(3)]       # EdU, second page, DAPI
        L = Z["L_dapi"]
        _, tis, rm = EF.trim(L)
        lab = L.copy()
        lab[rm["outer_ml"]] = 5
        gy, gx = (L.shape[0] - 1) / (raw.shape[1] - 1), (L.shape[1] - 1) / (raw.shape[2] - 1)
        # EdU+ nuclei: the seg_edu peaks (1 um grid) above T
        pos = Z["pk_h"] > float(Z["T"])
        r_p = np.round(Z["pk_um"][pos, 0] / PX).astype(int)
        c_p = np.round(Z["pk_um"][pos, 1] / PX).astype(int)
        # EdU- nuclei: DAPI maxima (3 um apart) with no EdU excess, sampled
        dp = peak_local_max(ndi.gaussian_filter(raw[2], 1.5 / PX), min_distance=int(3 / PX), threshold_rel=0.05)
        dp = dp[rng.permutation(len(dp))[: n_neg * 6]]
        e_dp = ring_ratio(pg[0], dp[:, 0], dp[:, 1])
        dp = dp[np.isfinite(e_dp) & (e_dp < 0.1)][: n_neg * 3]
        rows = {}
        for tag, rr, cc in (("pos", r_p, c_p), ("neg", dp[:, 0], dp[:, 1])):
            li = lab[np.clip(np.round(rr * gy).astype(int), 0, L.shape[0] - 1), np.clip(np.round(cc * gx).astype(int), 0, L.shape[1] - 1)]
            rows[tag] = dict(layer=li, edu=ring_ratio(pg[0], rr, cc), second=ring_ratio(pg[1], rr, cc), dapi=ring_ratio(pg[2], rr, cc))
        np.savez_compressed(OUT / f"{id_}_second.npz", **{f"{t}_{k}": v for t, d in rows.items() for k, v in d.items()})
        res[id_] = summarize(id_, rows)
    (OUT / "second_summary.json").write_text(json.dumps(res, indent=1))
    return res


def summarize(id_, rows):
    out = {}
    P, N = rows["pos"], rows["neg"]
    for k in (1, 3, 4, 5, 2):
        mp = (P["layer"] == k) & np.isfinite(P["second"])
        mn = (N["layer"] == k) & np.isfinite(N["second"])
        if mp.sum() < 15 or mn.sum() < 15:
            continue
        e, s, d = P["edu"][mp], P["second"][mp], P["dapi"][mp]
        A = np.c_[d, e, np.ones_like(e)]
        both = np.linalg.lstsq(A, s, rcond=None)[0]   # second ~ DAPI + EdU: is there EdU beyond DNA content?
        b = np.polyfit(e, s, 1)[0]                     # second-page excess per unit EdU excess
        bd = np.polyfit(e, d, 1)[0]                    # DAPI excess per unit EdU excess (S-phase DNA content)
        q = np.quantile(e, [1 / 3, 2 / 3])
        terc = [float(np.median(s[(e >= lo) & (e < hi)])) for lo, hi in ((-9, q[0]), (q[0], q[1]), (q[1], 9))]
        out[NAMES[k]] = dict(n_pos=int(mp.sum()), n_neg=int(mn.sum()), second_pos=round(float(np.median(s)), 3),
                             second_neg=round(float(np.median(N["second"][mn])), 3), dapi_pos=round(float(np.median(d)), 3),
                             dapi_neg=round(float(np.median(N["dapi"][mn])), 3), slope_second_on_edu=round(float(b), 3),
                             slope_dapi_on_edu=round(float(bd), 3), second_by_edu_tercile=[round(t, 3) for t in terc],
                             joint_dapi=round(float(both[0]), 3), joint_edu=round(float(both[1]), 3),
                             neg_second_per_dapi=round(float(np.polyfit(N["dapi"][mn], N["second"][mn], 1)[0]), 3))
    print(id_, json.dumps(out), flush=True)
    return out


def p27(ids=("s1_3", "s2_3", "s2_2", "s3_4"), n_neg=12000, seed=0):
    """the same measurement on the p27 slides (pages p27, NeuN, DAPI; layers = the network's prediction), all nuclei."""
    from skimage.feature import peak_local_max
    raw_dir = Path.home() / "Dropbox/images/edu_repeat/p27"
    rng = np.random.default_rng(seed)
    res = {}
    for id_ in ids:
        f = sorted(raw_dir.glob(f"2018_05_22_{id_}_p27*/*_fused_crop.tif"))[0]
        raw = tifffile.imread(f).astype(np.float32)
        pg = [ndi.gaussian_filter(raw[k], 0.5 / PX) for k in range(3)]
        q = ROOT / f"outputs/seg/new/{id_}_pred_clean.npz"
        lab = np.load(q)["pred"] if q.exists() else np.load(ROOT / f"outputs/seg/data/{id_}.npz")["Y"]
        gy, gx = (lab.shape[0] - 1) / (raw.shape[1] - 1), (lab.shape[1] - 1) / (raw.shape[2] - 1)
        dp = peak_local_max(ndi.gaussian_filter(raw[2], 1.5 / PX), min_distance=int(3 / PX), threshold_rel=0.05)
        dp = dp[rng.permutation(len(dp))[:n_neg]]
        li = lab[np.clip(np.round(dp[:, 0] * gy).astype(int), 0, lab.shape[0] - 1), np.clip(np.round(dp[:, 1] * gx).astype(int), 0, lab.shape[1] - 1)]
        neun, dapi = ring_ratio(pg[1], dp[:, 0], dp[:, 1]), ring_ratio(pg[2], dp[:, 0], dp[:, 1])
        out = {}
        for k in (1, 2, 3, 4):
            m = (li == k) & np.isfinite(neun)
            out[NAMES[k]] = dict(n=int(m.sum()), neun=round(float(np.median(neun[m])), 3), dapi=round(float(np.median(dapi[m])), 3),
                                 neun_per_dapi=round(float(np.polyfit(dapi[m], neun[m], 1)[0]), 3))
        res[id_] = out
        print("p27", id_, json.dumps(out), flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "p27_neun_summary.json").write_text(json.dumps(res, indent=1))
    return res


def h3k27(n_nuc=15000, seed=0):
    """H3K27me3 slides (one per slide position; 4 and 5 are empty files): DAPI = page 2 (the network is surest on it),
    page 0 = H3K27me3 (on position 3 the network reads it as DAPI with a normal IGL; on 1 and 2 the IGL vanishes), page 1
    = the 488 stain. Per nucleus (DAPI maxima, 2.5 um disk, minus the page's off-tissue background): log(page / DAPI),
    median per layer, minus the white-matter median (glia, never granule cells)."""
    import seg_edu as SE
    import edu_flatten as EF
    from skimage.feature import peak_local_max
    rng = np.random.default_rng(seed)
    res = {}
    for f in sorted(H3.glob("*/*_fused_crop.tif")):
        try:
            raw = tifffile.imread(f).astype(np.float32)
        except Exception:
            continue
        pos = int(f.name.split("h3k27me3_")[1][0])
        X, tg = SE.inputs(raw, dapi=2, neun=1, use_neun=False)
        L = np.argmax(SE.ensemble(X), 0).astype(np.uint8)
        L[~tg] = 0
        _, tis, rm = EF.trim(L)
        lab = L.copy()
        lab[rm["outer_ml"]] = 5
        pg = [ndi.gaussian_filter(raw[k], 0.5 / PX) for k in range(3)]
        gy, gx = (L.shape[0] - 1) / (raw.shape[1] - 1), (L.shape[1] - 1) / (raw.shape[2] - 1)
        off = ndi.zoom((~tg).astype(np.float32), (raw.shape[1] / L.shape[0], raw.shape[2] / L.shape[1]), order=0)[:raw.shape[1], :raw.shape[2]] > 0.5
        bg = [float(np.percentile(pg[k][::4, ::4][~off[::4, ::4]], 5)) for k in range(3)]   # crops are zero outside: floor = 5th pct in tissue
        dp = peak_local_max(ndi.gaussian_filter(raw[2], 1.5 / PX), min_distance=int(3 / PX), threshold_rel=0.05)
        dp = dp[rng.permutation(len(dp))[:n_nuc]]
        R = int(np.ceil(2.5 / PX))
        yy, xx = np.mgrid[-R:R + 1, -R:R + 1]
        disk = np.argwhere(np.hypot(yy, xx) * PX <= 2.5) - R
        ok = (dp[:, 0] >= R) & (dp[:, 0] < raw.shape[1] - R) & (dp[:, 1] >= R) & (dp[:, 1] < raw.shape[2] - R)
        dp = dp[ok]
        m = [np.mean(pg[k][dp[:, 0, None] + disk[None, :, 0], dp[:, 1, None] + disk[None, :, 1]], 1) - bg[k] for k in range(3)]
        li = lab[np.clip(np.round(dp[:, 0] * gy).astype(int), 0, L.shape[0] - 1), np.clip(np.round(dp[:, 1] * gx).astype(int), 0, L.shape[1] - 1)]
        good = m[2] > 0.25 * np.median(m[2])
        out = dict(position=pos, background=[round(b, 1) for b in bg])
        for page, tag in ((0, "h3k27me3"), (1, "page1_488")):
            r = np.log(np.maximum(m[page], 1.0) / np.maximum(m[2], 1.0))
            ref = float(np.median(r[good & (li == 4)]))
            out[tag] = {NAMES[k]: round(float(np.median(r[good & (li == k)])) - ref, 2) for k in (1, 2, 3, 4, 5) if (good & (li == k)).sum() >= 30}
            out[tag + "_low_frac"] = {NAMES[k]: round(float(np.mean(r[good & (li == k)] - ref < np.log(0.25))), 2) for k in (1, 2, 3, 4, 5) if (good & (li == k)).sum() >= 30}
        out["n"] = {NAMES[k]: int((good & (li == k)).sum()) for k in (1, 2, 3, 4, 5)}
        res[f"position {pos}"] = out
        print(f.name, json.dumps(out), flush=True)
    OUT.mkdir(parents=True, exist_ok=True)
    (OUT / "h3k27me3_summary.json").write_text(json.dumps(res, indent=1))
    return res


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "second"
    if cmd == "second":
        second(sys.argv[2:] or None)
    elif cmd == "h3k27":
        h3k27()
    elif cmd == "p27":
        p27(*([tuple(sys.argv[2:])] if sys.argv[2:] else []))
