"""
Purkinje cell detector for the 20x p27 / NeuN / DAPI sections, learnt from hand marks (2026-12-13).

What the marked cells look like (scripts/purkinje_marks.py, 33 marks on the three WT sections): a large, pale DAPI
nucleus (centre ~0.3 of the granule-cell level), NeuN-negative, inside a DAPI-free soma whose cytoplasm is p27+, with
granule nuclei packed around it; 3-29 um on the ML side of the pipeline's ML/IGL border.

Detector: every point is described by the mean of four signals in 1-um rings out to 12 um (DAPI / local IGL DAPI,
the share of granule-bright DAPI pixels, NeuN / local IGL NeuN, p27 / local tissue p27). A logistic regression on those
52 ring means separates the marks from other points of the Purkinje-cell band. Because ring means are linear filters,
the fitted model is one rotation-symmetric kernel per signal, so the score map of a whole section is four FFT
convolutions. Purkinje cells = local maxima of the score at least SEP_UM apart, inside the band BAND_UM from the IGL.

    python3 scripts/purkinje_detect.py cv        # leave-one-section-out check on the marks
    python3 scripts/purkinje_detect.py run       # fit on all marks, detect on all 20x sections -> outputs/purkinje_label/
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import ndimage as ndi
from scipy.signal import fftconvolve
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402

OUTD = CP.ROOT / "outputs/purkinje_label"
DS = 2                       # native px per working px (20x: 1.02 um)
RMAX = 12                    # rings 0..RMAX working px
BAND_UM = (-6.0, 40.0)       # signed distance from the IGL (+ = ML side) where somata are looked for
SEP_UM = 12.0                # two Purkinje centres are at least this far apart
HIT_UM = 5.0                 # a detection this close to a mark finds it
NEG_MIN_UM = 8.0             # negatives at least this far from any mark
NORM_UM = 40.0
CH = ("dapi", "bright", "neun", "p27")
WT = ("s1_3", "s2_3", "s3_3")


def rings():
    yy, xx = np.mgrid[-RMAX:RMAX + 1, -RMAX:RMAX + 1]
    rad = np.hypot(yy, xx)
    K = []
    for r in range(RMAX + 1):
        # ring r: r - 0.5 <= distance < r + 0.5; centre: the 5-px cross, steadier than one pixel
        k = ((rad >= r - 0.5) & (rad < r + 0.5)) if r else (rad <= 1.0)
        k = k.astype(np.float32)
        K.append(k / k.sum())
    return np.stack(K)


KER = rings()


def section_maps(id_):
    """working-grid signals, labels and signed IGL distance (um) of one section."""
    s = CP.meta(id_)
    A, _ = CP.read(s)
    H, W = (A.shape[1] // DS) * DS, (A.shape[2] // DS) * DS
    B = A[:, :H, :W].reshape(3, H // DS, DS, W // DS, DS).mean((2, 4))
    del A
    pw = s["px"] * DS
    g = np.load(CP.OUT / f"{id_}.npz")["grid_labels"]
    rr, cc = np.mgrid[0:B.shape[1], 0:B.shape[2]]
    sc = pw / CP.GRID
    L = g[np.clip((rr * sc).astype(int), 0, g.shape[0] - 1), np.clip((cc * sc).astype(int), 0, g.shape[1] - 1)]
    igl, ml = L == 4, L == 3
    sd = np.where(igl, -ndi.distance_transform_edt(igl), ndi.distance_transform_edt(~igl)).astype(np.float32) * pw
    sig = NORM_UM / pw
    p, n, d = B
    dn = d / np.maximum(CP._norm_blur(d, igl, sig), 1)
    X = dict(dapi=dn, bright=(dn > 1.0).astype(np.float32),
             neun=n / np.maximum(CP._norm_blur(n, igl, sig), 1),
             p27=p / np.maximum(CP._norm_blur(p, igl | ml, sig), 1))
    return dict(id=id_, s=s, pw=pw, X=X, L=L, sd=sd, ml=ml, igl=igl)


def point_features(S, pts):
    """ring means of the four signals at working-grid points (n, 4 * (RMAX + 1))."""
    out = np.full((len(pts), len(CH) * (RMAX + 1)), np.nan, np.float32)
    Hh, Ww = S["sd"].shape
    for i, (y, x) in enumerate(np.round(pts).astype(int)):
        if y < RMAX or x < RMAX or y >= Hh - RMAX or x >= Ww - RMAX:
            continue
        out[i] = np.concatenate([(KER * S["X"][c][y - RMAX:y + RMAX + 1, x - RMAX:x + RMAX + 1]).sum((1, 2)) for c in CH])
    return out


def marks():
    M = json.loads((OUTD / "marks_v1.json").read_text())["tiles"]
    rows = []
    for tid, t in M.items():
        for x, y in t["points"]:
            rows.append(dict(tile=tid, section=tid.rsplit("_t", 1)[0], r=t["r0"] + y, c=t["c0"] + x, r0=t["r0"], c0=t["c0"]))
    return pd.DataFrame(rows), M


def training_set(S, Mk, tiles, rng):
    """positives: each mark and its 8 one-pixel neighbours; negatives: band points of the marked tiles >= NEG_MIN_UM
    from any mark."""
    pos = Mk[Mk.section == S["id"]]
    P = np.array([(r / DS + dy, c / DS + dx) for r, c in zip(pos.r, pos.c) for dy in (-1, 0, 1) for dx in (-1, 0, 1)])
    mk = np.c_[pos.r / DS, pos.c / DS]
    neg = []
    for tid, t in tiles.items():
        if not tid.startswith(S["id"] + "_t"):
            continue
        r0, c0, sz = t["r0"] // DS, t["c0"] // DS, 274 // DS
        yy, xx = np.mgrid[r0:r0 + sz:2, c0:c0 + sz:2]
        yy, xx = yy.ravel(), xx.ravel()
        sd = S["sd"][yy, xx]
        far = np.min(np.hypot(yy[:, None] - mk[:, 0], xx[:, None] - mk[:, 1]), 1) * S["pw"] >= NEG_MIN_UM
        ok = (sd >= BAND_UM[0]) & (sd <= BAND_UM[1]) & far
        neg.append(np.c_[yy[ok], xx[ok]])
    Nn = np.concatenate(neg)
    return point_features(S, P), point_features(S, Nn)


def fit(Xp, Xn):
    X = np.r_[Xp, Xn]
    y = np.r_[np.ones(len(Xp)), np.zeros(len(Xn))]
    ok = np.isfinite(X).all(1)
    sc = StandardScaler().fit(X[ok])
    lr = LogisticRegression(C=0.05, class_weight="balanced", max_iter=5000).fit(sc.transform(X[ok]), y[ok])
    # fold the scaler into per-signal kernels: score = b + sum_c conv(X_c, K_c)
    w = lr.coef_[0] / sc.scale_
    b = lr.intercept_[0] - (lr.coef_[0] * sc.mean_ / sc.scale_).sum()
    kern = {c: np.tensordot(w[i * (RMAX + 1):(i + 1) * (RMAX + 1)], KER, 1) for i, c in enumerate(CH)}
    return dict(w=w, b=b, kern=kern, lr=lr, sc=sc)


def score_map(S, model):
    z = model["b"] + sum(fftconvolve(S["X"][c], model["kern"][c][::-1, ::-1], mode="same") for c in CH)
    return z.astype(np.float32)


def detect(S, z, thr=-np.inf):
    """local maxima of the score, SEP_UM apart, inside the band, above thr -> DataFrame (working + native px)."""
    sep = int(round(SEP_UM / S["pw"]))
    band = (S["sd"] >= BAND_UM[0]) & (S["sd"] <= BAND_UM[1])
    zz = np.where(band, z, -np.inf)
    mx = ndi.maximum_filter(zz, footprint=(np.hypot(*np.mgrid[-sep:sep + 1, -sep:sep + 1]) <= sep))
    ys, xs = np.nonzero((zz == mx) & np.isfinite(zz) & (zz > thr))
    return pd.DataFrame(dict(section=S["id"], y=ys, x=xs, r=ys * DS + DS / 2, c=xs * DS + DS / 2, score=zz[ys, xs],
                             sd_igl_um=S["sd"][ys, xs]))


def border_mm(S):
    """length of the ML/IGL border (mm), from boundary pixels of the IGL facing the ML."""
    e = S["igl"] & ndi.binary_dilation(S["ml"])
    return e.sum() * S["pw"] / 1000 / 1.1          # ~1.1 boundary px per px of length on a 4-connected outline


def match(det, Mk, pw):
    """recall of marks (a detection within HIT_UM) for each detection's score as threshold."""
    if not len(Mk):
        return np.array([]), np.array([])
    d = np.hypot(det.r.to_numpy()[:, None] - Mk.r.to_numpy(), det.c.to_numpy()[:, None] - Mk.c.to_numpy()) * pw / DS
    best = np.where(d <= HIT_UM, det.score.to_numpy()[:, None], -np.inf).max(0)   # best detection score per mark
    return best, d


def cv():
    Mk, tiles = marks()
    rng = np.random.default_rng(1)
    S = {i: section_maps(i) for i in WT}
    T = {i: training_set(S[i], Mk, tiles, rng) for i in WT}
    rows = []
    for test in WT:
        tr = [i for i in WT if i != test]
        model = fit(np.concatenate([T[i][0] for i in tr]), np.concatenate([T[i][1] for i in tr]))
        z = score_map(S[test], model)
        det = detect(S[test], z)
        mt = Mk[Mk.section == test]
        best, _ = match(det, mt, S[test]["pw"])
        # detections inside the marked tiles, as a function of threshold
        intile = np.zeros(len(det), bool)
        for tid, t in tiles.items():
            if tid.startswith(test + "_t") and tid in set(mt.tile):
                intile |= (det.r >= t["r0"]) & (det.r < t["r0"] + 274) & (det.c >= t["c0"]) & (det.c < t["c0"] + 274)
        bmm = border_mm(S[test])
        for q in (0.5, 0.6, 0.7, 0.8, 0.9, 0.95):
            thr = np.quantile(best[np.isfinite(best)], 1 - q) if np.isfinite(best).any() else np.inf
            keep = det.score >= thr
            rows.append(dict(test=test, target_recall=q, thr=round(float(thr), 2), recall=round(float((best >= thr).mean()), 2),
                             marks=len(mt), found_any=int(np.isfinite(best).sum()), det_in_tiles=int((keep & intile).sum()),
                             det_per_mm_border=round(keep.sum() / bmm, 1)))
        print(test, "marks", len(mt), "with a detection within 5 um at any score:", int(np.isfinite(best).sum()),
              "| border mm", round(bmm, 2), flush=True)
    R = pd.DataFrame(rows)
    print(R.to_string(index=False))
    R.to_csv(OUTD / "detect_cv.csv", index=False)
    model = fit(np.concatenate([T[i][0] for i in WT]), np.concatenate([T[i][1] for i in WT]))
    W = pd.DataFrame(model["lr"].coef_[0].reshape(len(CH), RMAX + 1), index=CH, columns=[f"r{r}" for r in range(RMAX + 1)])
    print("\nstandardised weights by signal and ring (1 ring ~ 1 um), all marks:\n", W.round(2).to_string())


# ------------------------------------------------------------------------------------------------------ random forest
SIGMAS_UM = (1.0, 2.0, 3.5, 6.0)
POS_UM = 2.5                 # pixels this close to a mark are positives


def filter_stack(S):
    """ilastik-style features per signal and scale: Gaussian, LoG, gradient magnitude, the two Hessian eigenvalues and
    the local standard deviation -> (H, W, F) float32 and names."""
    F, names = [], []
    for c in ("dapi", "neun", "p27"):
        a = S["X"][c].astype(np.float32)
        for su in SIGMAS_UM:
            s = su / S["pw"]
            gm = ndi.gaussian_filter(a, s)
            hrr = ndi.gaussian_filter(a, s, order=(2, 0)); hcc = ndi.gaussian_filter(a, s, order=(0, 2))
            hrc = ndi.gaussian_filter(a, s, order=(1, 1))
            tr, det = hrr + hcc, np.sqrt(((hrr - hcc) / 2) ** 2 + hrc ** 2)
            gr = np.hypot(ndi.gaussian_filter(a, s, order=(1, 0)), ndi.gaussian_filter(a, s, order=(0, 1)))
            sd = np.sqrt(np.maximum(ndi.gaussian_filter(a * a, s) - gm * gm, 0))
            for nm, v in (("g", gm), ("log", tr * s * s), ("grad", gr * s), ("h1", (tr / 2 + det) * s * s),
                          ("h2", (tr / 2 - det) * s * s), ("sd", sd)):
                F.append(v.astype(np.float32)); names.append(f"{c}_{nm}{su:g}")
    return np.stack(F, -1), names


def rf_training(S, Fs, Mk, tiles, rng, n_neg=6000):
    pos = Mk[Mk.section == S["id"]]
    mk = np.c_[pos.r / DS, pos.c / DS]
    yy, xx = np.mgrid[0:S["sd"].shape[0], 0:S["sd"].shape[1]]
    P, N = [], []
    for tid, t in tiles.items():
        if not tid.startswith(S["id"] + "_t"):
            continue
        r0, c0, sz = t["r0"] // DS, t["c0"] // DS, 274 // DS
        ty, tx = yy[r0:r0 + sz, c0:c0 + sz].ravel(), xx[r0:r0 + sz, c0:c0 + sz].ravel()
        dm = np.min(np.hypot(ty[:, None] - mk[:, 0], tx[:, None] - mk[:, 1]), 1) * S["pw"] if len(mk) else np.full(len(ty), np.inf)
        sd = S["sd"][ty, tx]
        P.append(np.c_[ty, tx][dm <= POS_UM])
        ok = np.flatnonzero((dm >= NEG_MIN_UM) & (sd >= BAND_UM[0]) & (sd <= BAND_UM[1]))
        N.append(np.c_[ty, tx][rng.choice(ok, min(n_neg // 4, len(ok)), replace=False)])
    P, N = np.concatenate(P), np.concatenate(N)
    return Fs[P[:, 0], P[:, 1]], Fs[N[:, 0], N[:, 1]]


def rf_fit(Xp, Xn, seed=0):
    from sklearn.ensemble import RandomForestClassifier
    X, y = np.r_[Xp, Xn], np.r_[np.ones(len(Xp)), np.zeros(len(Xn))]
    return RandomForestClassifier(n_estimators=300, min_samples_leaf=5, max_features="sqrt", class_weight="balanced_subsample",
                                  n_jobs=-1, random_state=seed).fit(X, y)


def rf_map(S, Fs, rf):
    band = (S["sd"] >= BAND_UM[0] - SEP_UM) & (S["sd"] <= BAND_UM[1] + SEP_UM)
    z = np.zeros(S["sd"].shape, np.float32)
    idx = np.flatnonzero(band.ravel())
    Ff = Fs.reshape(-1, Fs.shape[-1])
    for k in range(0, len(idx), 400000):
        j = idx[k:k + 400000]
        z.ravel()[j] = rf.predict_proba(Ff[j])[:, 1]
    return ndi.gaussian_filter(z, 1.5 / S["pw"])


def cv_rf():
    Mk, tiles = marks()
    rng = np.random.default_rng(1)
    S, Fs, T = {}, {}, {}
    for i in WT:
        S[i] = section_maps(i)
        Fs[i], names = filter_stack(S[i])
        T[i] = rf_training(S[i], Fs[i], Mk, tiles, rng)
        print(i, "features", Fs[i].shape, "pos", len(T[i][0]), "neg", len(T[i][1]), flush=True)
    rows = []
    for test in WT:
        tr = [i for i in WT if i != test]
        rf = rf_fit(np.concatenate([T[i][0] for i in tr]), np.concatenate([T[i][1] for i in tr]))
        z = rf_map(S[test], Fs[test], rf)
        np.save(OUTD / f"rf_cv_{test}.npy", z)
        det = detect(S[test], z, thr=0.05)
        mt = Mk[Mk.section == test]
        best, _ = match(det, mt, S[test]["pw"])
        intile = np.zeros(len(det), bool)
        for tid, t in tiles.items():
            if tid.startswith(test + "_t") and tid in set(mt.tile):
                intile |= ((det.r >= t["r0"]) & (det.r < t["r0"] + 274) & (det.c >= t["c0"]) & (det.c < t["c0"] + 274)).to_numpy()
        bmm = border_mm(S[test])
        for thr in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6):
            keep = (det.score >= thr).to_numpy()
            rows.append(dict(test=test, thr=thr, recall=round(float((best >= thr).mean()), 2), marks=len(mt),
                             det_in_marked_tiles=int((keep & intile).sum()), per_mm_border=round(keep.sum() / bmm, 1)))
    R = pd.DataFrame(rows)
    print(R.to_string(index=False))
    R.to_csv(OUTD / "detect_cv_rf.csv", index=False)
    rf = rf_fit(np.concatenate([T[i][0] for i in WT]), np.concatenate([T[i][1] for i in WT]))
    imp = pd.Series(rf.feature_importances_, index=names).sort_values(ascending=False)
    print("\ntop features:\n", imp.head(15).round(3).to_string())


def run():
    """fit the forest on all marks, detect on every 20x section -> purkinje_detections.csv, purkinje_sections.csv."""
    import joblib
    Mk, tiles = marks()
    rng = np.random.default_rng(1)
    T = []
    for i in WT:
        S = section_maps(i)
        Fs, names = filter_stack(S)
        T.append(rf_training(S, Fs, Mk, tiles, rng))
        del Fs
    rf = rf_fit(np.concatenate([t[0] for t in T]), np.concatenate([t[1] for t in T]))
    joblib.dump(rf, OUTD / "purkinje_rf_v1.joblib", compress=3)
    dets, secs = [], []
    for s in CP.SECTIONS:
        if s["imaging"] != "20x":
            continue
        S = section_maps(s["id"])
        Fs, _ = filter_stack(S)
        z = rf_map(S, Fs, rf)
        del Fs
        det = detect(S, z, thr=0.05).assign(genotype=s["genotype"], animal=s["animal"])
        bmm = border_mm(S)
        dets.append(det)
        row = dict(section=s["id"], animal=s["animal"], genotype=s["genotype"], border_mm=round(bmm, 2))
        for thr in (0.1, 0.15, 0.2, 0.3):
            k = det[det.score >= thr]
            row[f"per_mm_{thr:g}"] = round(len(k) / bmm, 1)
            row[f"sd_med_{thr:g}"] = round(float(k.sd_igl_um.median()), 1)
        secs.append(row)
        print(json.dumps(row), flush=True)
    pd.concat(dets).to_csv(OUTD / "purkinje_detections.csv", index=False)
    pd.DataFrame(secs).to_csv(OUTD / "purkinje_sections.csv", index=False)


if __name__ == "__main__":
    {"cv": cv, "cv_rf": cv_rf, "run": run}[sys.argv[1]]()
