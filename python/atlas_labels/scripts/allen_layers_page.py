"""
Review images for the Allen P7 layer labels (allen_layers.py): per section, the Nissl crop twice (previous version
version 4 from outputs/allen_layers/ | version 5, flattened and refined, from outputs/allen_flatten/), with
the flattened strip of version 5 under it (allen_flatten.py) as a JPEG, plus two transparent PNG layers of the same size that the page
stacks on top: see-through layer fills (strength set by a slider) and thin layer edges (on/off). Also summary plots
along the medio-lateral axis.

    python scripts/allen_layers_page.py            # -> outputs/allen_layers/page/img/*.png, page_data.json
Colours: EGL yellow, ML blue, IGL teal, white matter orange.
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from PIL import Image
from scipy import ndimage as ndi
from skimage.segmentation import find_boundaries

sys.path.insert(0, str(Path(__file__).parent))
import allen_layers as A  # noqa: E402

PAGE = A.OUT / "page"
# see-through fills: yellow EGL, blue ML, teal IGL, orange white matter (adjacent pairs stay apart under colour-blindness)
FILL = {A.CODE["EGL"]: (255, 214, 10), A.CODE["ML"]: (40, 110, 255), A.CODE["IGL"]: (0, 200, 170), A.CODE["WM"]: (240, 100, 20),
        A.CODE["DEEP"]: (225, 50, 205)}   # deep nuclei + deep white matter (v4)
PREV = A.ROOT / "outputs/allen_flatten_v6"   # version 6 (the walk, EGL continuous)
import allen_flatten as AF  # noqa: E402
CUR = AF.OUT                             # version 7: the deep region inside the line                      # the version on the left of each pair
GRADES = A.OUT / "grades" / "grades_v6.csv"   # your grades of the previous version, shown on each card
GAP = 12


def fit(a, size, nearest=False):
    return np.asarray(Image.fromarray(a).resize(size, Image.NEAREST if nearest else Image.LANCZOS))


def colour(lab):
    """RGBA fill (opaque where labelled; the page sets the strength) and RGBA layer edges, from a display-size label map."""
    fill = np.zeros(lab.shape + (4,), np.uint8)
    edge = np.zeros(lab.shape + (4,), np.uint8)
    for code, c in FILL.items():
        m = lab == code
        fill[m, :3] = c
        fill[m, 3] = 255
        b = find_boundaries(m, mode="inner") & m
        edge[b, :3] = c
        edge[b, 3] = 255
    return fill, edge


def panel(sec, width=640):
    """Nissl base (previous | current version, same image twice) plus fill and edge layers at the same size."""
    rgb = tifffile.imread(A.ALLEN / "sections" / f"sec{sec}_crop.tif")
    h0, w0 = rgb.shape[:2]
    size = (width, int(round(h0 * width / w0)))
    base = fit(rgb, size)
    gap3 = np.full((size[1], GAP, 3), 255, np.uint8)
    gap4 = np.zeros((size[1], GAP, 4), np.uint8)
    layers = [colour(fit(tifffile.imread(f).astype(np.uint8), size, nearest=True))
              for f in (PREV / f"sec{sec}_labels.tif", CUR / f"sec{sec}_labels.tif")]
    base = Image.fromarray(np.concatenate([base, gap3, base], 1))
    fill = Image.fromarray(np.concatenate([layers[0][0], gap4, layers[1][0]], 1), "RGBA")
    edge = Image.fromarray(np.concatenate([layers[0][1], gap4, layers[1][1]], 1), "RGBA")
    return base, fill, edge


VIOLET = np.array((70, 45, 140), np.float32)
FILL_IF = {2: FILL[A.CODE["EGL"]], 3: FILL[A.CODE["ML"]], 4: FILL[A.CODE["IGL"]], 5: FILL[A.CODE["WM"]], 6: FILL[A.CODE["DEEP"]]}


ROW_MM, TICK, GAP2, BAR, SEP = 5.0, 10, 2, 6, 8


def strip_layout(Dn):
    band = Dn // 2
    return dict(row_px=int(ROW_MM * 1000 / 4), k=2, row_h=TICK + band + GAP2 + band + BAR + SEP, band=band, tick=TICK)


def columns_json(sec, every=10, sub=8):
    """the column paths for the page's hover: every `every`-th column (20 um apart), its line point then a sample every
    `sub` steps (16 um), in crop pixels x 2 (integers); the line every 4th point; the strip layout."""
    Z = np.load(CUR / f"sec{sec}.npz")
    Q, X, valid = Z["Q"], Z["X"], Z["valid"]
    N, Dn = valid.shape
    cols = []
    for i in range(0, N, every):
        n = int(valid[i].sum())
        pts = np.vstack([Q[i:i + 1], X[i, :n:sub], X[i, n - 1:n]]) if n else Q[i:i + 1]
        cols.append([int(round(v * 2)) for v in pts.ravel()])
    H, W = tifffile.imread(A.ALLEN / "sections" / f"sec{sec}_crop.tif").shape[:2]
    return dict(N=int(N), every=every, cols=cols, line=[int(round(v * 2)) for v in Q[::4].ravel()], W=int(W), H=int(H),
                piece=[int(v) for v in Z["piece"][::every]], **strip_layout(Dn))


def strip(sec, row_mm=ROW_MM, alpha=0.38):
    """the flattened section (allen_flatten.py): position along the line to the right, depth (300 um) down, 4 um per
    pixel; rows of row_mm. Each row: the previous version's labels over the Nissl (top band), the current one (bottom band), and a bar
    marking the stretches the refinement changed (red) and the columns that end before the IGL (grey)."""
    Z = np.load(CUR / f"sec{sec}.npz")
    S, valid, L5 = Z["S"].astype(np.float32), Z["valid"], Z["L_new"]
    prev = tifffile.imread(PREV / f"sec{sec}_labels.tif")             # the previous version on this line
    pg = np.zeros(prev.shape, np.uint8)
    for a_, b_ in AF.TO_IF.items():
        pg[prev == a_] = b_
    L4 = ndi.map_coordinates(pg, Z["X"].reshape(-1, 2).T, order=0, mode="constant").reshape(valid.shape).astype(np.uint8)
    L4[~valid] = 0
    reg, geo, piece = Z["reg"], Z["geo"], Z["piece"]
    N, Dn = valid.shape
    lo, hi = np.percentile(S[valid], [2, 98])
    d = np.clip((S - lo) / max(hi - lo, 1e-6), 0, 1)
    base = 255 - d[..., None] * (255 - VIOLET)
    base[~valid] = 255
    ok = Z["ok"]
    base[~ok] = 0.55 * base[~ok] + 0.45 * 215                     # no EGL at the top (deep-region edge, cut edge):
    base[~ok[:, None] & ~valid] = 228                              # not modelled, shown pale grey

    def band(L):
        im = base.copy()
        for c, col in FILL_IF.items():
            m = (L == c) & valid
            im[m] = (1 - alpha) * im[m] + alpha * np.array(col, np.float32)
        im = im.transpose(1, 0, 2)                                   # depth down, line to the right
        k = 2                                                        # 2 um samples -> 4 um pixels
        n2 = (im.shape[1] // k) * k
        im = im[: (im.shape[0] // k) * k, :n2].reshape(im.shape[0] // k, k, n2 // k, k, 3).mean((1, 3))
        return im.astype(np.uint8)

    b4, b5 = band(L4), band(L5)
    W = b4.shape[1]
    bar = np.full((BAR, W, 3), 255, np.uint8)
    rk = np.repeat(np.arange(W), 1) * 2
    bar[:, geo[rk]] = (150, 150, 150)
    bar[:, reg[rk]] = (220, 40, 40)
    edge = np.r_[False, np.diff(piece[rk]) != 0]
    row_px = int(row_mm * 1000 / 4)
    rows = []
    for a in range(0, W, row_px):
        b = min(a + row_px, W)
        seg = [b4[:, a:b], np.full((GAP2, b - a, 3), 255, np.uint8), b5[:, a:b], bar[:, a:b]]
        r = np.concatenate(seg, 0)
        r[:, edge[a:b]] = (0, 0, 0)
        tick = np.full((TICK, b - a, 3), 255, np.uint8)
        for t in range(0, b - a, 250):                              # 1 mm
            tick[:5 if (a + t) % 1250 else 9, t] = (90, 90, 90)
        if a == 0:                                                  # the start of the walk
            tick[:, :6] = (20, 160, 70)
        r = np.concatenate([tick, r], 0)
        if b - a < row_px:
            r = np.concatenate([r, np.full((r.shape[0], row_px - (b - a), 3), 255, np.uint8)], 1)
        rows.append(r)
        rows.append(np.full((SEP, row_px, 3), 255, np.uint8))
    return Image.fromarray(np.concatenate(rows, 0))


def main(step=4, max_off=900.0):
    (PAGE / "img").mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(A.OUT / "allen_summary.csv")
    sel = df[(df.offset_um.abs() <= max_off)]
    sel = sel[((sel.sec - 218) % step) == 0]
    out = []
    g = pd.read_csv(GRADES).set_index("sec") if GRADES.exists() else pd.DataFrame(columns=["grade", "note"])
    fsum = pd.read_csv(CUR / "summary.csv").set_index("sec")
    for r in sel.itertuples():
        base, fill, edge = panel(r.sec)
        p = PAGE / "img" / f"sec{r.sec}.jpg"
        base.save(p, quality=88, optimize=True)
        fill.save(PAGE / "img" / f"sec{r.sec}_fill.png", optimize=True)
        edge.save(PAGE / "img" / f"sec{r.sec}_edge.png", optimize=True)
        im = base
        prev = tifffile.imread(PREV / f"sec{r.sec}_labels.tif")
        cur = tifffile.imread(CUR / f"sec{r.sec}_labels.tif")
        sp = strip(r.sec)
        sp.save(PAGE / "img" / f"sec{r.sec}_strip.jpg", quality=86, optimize=True)
        (PAGE / "data").mkdir(exist_ok=True)
        (PAGE / "data" / f"sec{r.sec}.json").write_text(json.dumps(columns_json(r.sec), separators=(",", ":")))
        fr = fsum.loc[r.sec]
        t1 = A.topology(prev)
        tis = (prev > 0) | (cur > 0)
        gr = g.loc[r.sec] if r.sec in g.index else None
        out.append(dict(sec=int(r.sec), offset_um=float(r.offset_um), img=f"img/sec{r.sec}.jpg", fill=f"img/sec{r.sec}_fill.png",
                        edge=f"img/sec{r.sec}_edge.png", w=im.size[0], h=im.size[1],
                        agree_old=float(r.agree_old), noncortex=float(r.noncortex_frac), igl_largest=float(r.igl_largest_frac),
                        wm_pieces=int(r.wm_pieces), wm_pieces_prev=int(t1["wm_pieces"]),
                        changed=round(float((prev != cur)[tis].mean()), 3), fissure_mm=round(float(r.fissure_cut_um) / 1000, 2),
                        grow_mm2=round(float(r.grow_um2) / 1e6, 4), deep_mm2=round(float(r.deep_mm2), 3),
                        strip=f"img/sec{r.sec}_strip.jpg", sw=sp.size[0], sh=sp.size[1], line_mm=float(fr.length_mm),
                        cols=f"data/sec{r.sec}.json", panel_w=640, panel_gap=GAP,
                        igl_before=float(fr.igl_present_before), igl_after=float(fr.igl_present_after), refined_um2=int(fr.changed_um2),
                        egl_before=float(fr.egl_continuous_before), egl_after=float(fr.egl_continuous_after), cs_mm=float(fr.cut_surface_mm),
                        start_kind=str(fr.start_kind),
                        prev_grade=("" if gr is None or pd.isna(gr.grade) else str(gr.grade)),
                        prev_note=("" if gr is None or pd.isna(gr.note) else str(gr.note)),
                        EGL=float(r.EGL_thick_med_um), ML=float(r.ML_thick_med_um), IGL=float(r.IGL_thick_med_um)))
        print(p.name, im.size, flush=True)
    (PAGE / "page_data.json").write_text(json.dumps(out))
    return out


LCOL = {"EGL": "#c99a00", "ML": "#2a5fd6", "IGL": "#0f9e88", "WM": "#d4620f"}  # darker versions of FILL for lines on white


def series_fig():
    """layer areas, median column thickness and IGL continuity against distance from the midline."""
    import figstyle as S
    plt = S.plt
    df = pd.read_csv(A.OUT / "allen_summary.csv").sort_values("offset_um")
    old = []
    for sec in df.sec:
        o = tifffile.imread(A.ALLEN / "sections" / f"sec{sec}_labels.tif")
        old.append({s_: (o == A.CODE[s_]).sum() * A.PX ** 2 / 1e6 for s_ in A.STATES})
    old = pd.DataFrame(old, index=df.index)
    x = df.offset_um / 1000
    fig, axs = plt.subplots(1, 3, figsize=(7.1, 2.6))
    ax = axs[0]
    for s_ in A.STATES:
        ax.plot(x, df[f"{s_}_mm2"], color=LCOL[s_], lw=1.2, label=s_ if s_ != "WM" else "white matter")
        ax.plot(x, old[s_], color=LCOL[s_], lw=0.7, ls=(0, (2, 1.5)), alpha=0.8)
    ax.set_ylabel("area (mm²)")
    ax.set_title("A  Layer areas", loc="left", fontweight="bold")
    ax = axs[1]
    for s_ in ("EGL", "ML", "IGL"):
        ax.plot(x, df[f"{s_}_thick_med_um"], color=LCOL[s_], lw=1.2)
    ax.set_ylabel("median column thickness (µm)")
    ax.set_title("B  Thickness", loc="left", fontweight="bold")
    ax = axs[2]
    ax.plot(x, df.igl_largest_frac, color=LCOL["IGL"], lw=1.2, label="IGL in its largest piece")
    ax.plot(x, df.agree_old, color=S.INK2, lw=1.0, label="pixels as the old labels")
    ax.set_ylim(0, 1.02)
    ax.set_ylabel("share")
    ax.set_title("C  Continuity, change", loc="left", fontweight="bold")
    for ax in axs:
        ax.set_xlabel("distance from the midline (mm)")
        ax.axvline(0, color=S.AXIS, lw=0.6, zorder=0)
    from matplotlib.lines import Line2D
    h = [Line2D([], [], color=LCOL[s_], lw=1.4, label=("white matter" if s_ == "WM" else s_)) for s_ in A.STATES]
    h += [Line2D([], [], color=S.MUTED, lw=0.8, ls=(0, (2, 1.5)), label="old labels (A)"),
          Line2D([], [], color=S.INK2, lw=1.0, label="pixels as old (C)")]
    fig.legend(handles=h, loc="upper center", ncol=6, bbox_to_anchor=(0.5, 1.0), handlelength=1.6, columnspacing=1.0)
    fig.subplots_adjust(left=0.07, right=0.99, top=0.8, bottom=0.18, wspace=0.42)
    probs = S.qa(fig)
    w, hh = fig.get_size_inches()
    dpi = min(250, int(S.MAX_PX / max(w, hh)))
    fig.savefig(PAGE / "img" / "series.png", dpi=dpi)
    S.plt.close(fig)
    print("series.png layout problems:", probs)
    return df, old


def build():
    items = main()
    df, old = series_fig()
    good = ["s1_2", "s4_F", "s5_A", "s5_C", "s5_F", "s5_G", "s6_C", "s6_G"]
    ev = pd.read_csv(A.OUT / "if_eval_carving.csv")
    ev = ev[ev.section.isin(good) & (ev.method == "old_otsu") & ev.carving.isin(["oracle", "old"])].copy()
    ev["variant"] = "old_otsu"
    for k in ("wm_pieces", "wm_largest", "igl_largest"):
        ev[k] = np.nan
    v2 = pd.read_csv(A.OUT / "if_eval_v2.csv")
    v2 = v2[v2.section.isin(good)]
    t = pd.concat([v2, ev]).groupby(["carving", "variant"])[["acc", "EGL", "ML", "IGL", "WM", "wm_pieces", "wm_largest", "igl_largest"]].mean()
    cname = {"oracle": "Correct (from your labels)", "old": "Automatic (as the Allen outline)"}
    mname = {"v2": "Columns, version 2", "v1": "Columns, first version", "old_otsu": "Old: grey levels"}
    rows = []
    for c in ("oracle", "old"):
        sub = t.loc[c]
        best = sub[["acc", "EGL", "ML", "IGL", "WM"]].idxmax()
        for m in ("v2", "v1", "old_otsu"):
            r = sub.loc[m]
            tds = "".join(f'<td class="{"best" if best[k] == m else ""}">{r[k]:.2f}</td>' for k in ("acc", "EGL", "ML", "IGL", "WM"))
            tds += "".join(f"<td>{r[k]:{f}}</td>" if np.isfinite(r[k]) else "<td>–</td>" for k, f in (("wm_pieces", ".1f"), ("wm_largest", ".0%"), ("igl_largest", ".0%")))
            rows.append(f"<tr><td>{cname[c]}</td><td>{mname[m]}</td>{tds}</tr>")
    tr = pd.DataFrame([A.topology(A.if_input(s_, "oracle")["truth"]) for s_ in good])
    truth_shape = (f"white matter {tr.wm_largest.median():.0%} and IGL {tr.igl_largest.median():.0%} in the largest piece "
                   f"(medians); their many tiny white-matter pieces are specks")
    fs = pd.read_csv(CUR / "summary.csv")
    fn = fs[fs.offset_um.abs() <= 900]
    topo = []
    for sec_ in fn.sec:
        l4, l5 = (tifffile.imread(src / f"sec{sec_}_labels.tif") for src in (PREV, CUR))
        t4, t5 = A.topology(l4), A.topology(l5)
        topo.append(dict(igl4=t4["igl_largest"], igl5=t5["igl_largest"], wm4=t4["wm_pieces"], wm5=t5["wm_pieces"]))
    topo = pd.DataFrame(topo)
    med = lambda c: fn[c].median()
    fp = pd.read_csv(PREV / "summary.csv").set_index("sec")
    fq = fp.loc[fn.sec]
    fr = pd.read_csv(PREV / "rescore_off_cut_surface.csv").set_index("sec").loc[fn.sec]   # v6 scored off its cut surface, as v7
    dl = []                                     # line along the deep region (within 2 px of it), previous vs current
    for sec_ in fs.sec:
        lab_ = tifffile.imread(A.OUT / f"sec{sec_}_labels.tif")
        dp = lab_ == A.CODE["DEEP"]
        if not dp.any():
            continue
        dd = ndi.binary_dilation(dp, iterations=2)
        r_ = dict(sec=sec_)
        for k_, src in (("prev", PREV), ("cur", CUR)):
            z_ = np.load(src / f"sec{sec_}.npz")
            q_ = np.clip(np.round(z_["Q"]).astype(int), 0, np.array(lab_.shape) - 1)
            r_[k_] = dd[q_[:, 0], q_[:, 1]].sum() * 2 / 1000
            r_[k_ + "_len"] = len(q_) * 2 / 1000
            r_[k_ + "_cs"] = z_["cs"].sum() * 2 / 1000
        dl.append(r_)
    dl = pd.DataFrame(dl)
    mv = fs.start_moved_um.fillna(0).to_numpy() > 0
    right = np.array([json.loads(v)[1] for v in fs.start_at])
    v7 = dict(
        why=("Your grades of 174 and 178: the line traced round the deep nuclei first. Version 6 left the deep region out of the "
             "tissue the walk goes round, so the line ran along the deep region's edge, between it and the white matter, right after "
             "its start in the lower left. Now the deep region counts as tissue, as the DCN did in the IF line: the line passes outside "
             "it, along the cut surface below. Columns from there run through the deep region (magenta in the strips) and are not "
             "modelled. Dark Nissl in the deep region (its large neurons) can no longer be turned into EGL by the cap or fused-EGL "
             "steps. The walk still runs counter-clockwise from the lower left, but where that start falls on the cut surface, or "
             f"the cut begins within 0.5 mm after it ({int(mv.sum())} of {len(fs)} sections), it moves on along the bottom to where "
             f"the cortex begins (a median {fs.start_moved_um[mv].median() / 1000:.1f} mm; the start then lies a median "
             f"{np.median(right[mv]):.0%} of the way across the tissue, at most {np.max(right[mv]):.0%}), so every strip begins with "
             "cortex and the cut is crossed last. The order of the cortex along the strip is as in version 6"),
        line=(f"In the {len(dl)} sections with a deep region the line runs a median {dl.prev.median():.1f} mm along it in version 6 "
              f"and {dl.cur.median():.1f} mm in version 7 (now only its outer, cut edge; most {dl.cur.max():.1f} mm). The line is a median "
              f"{(dl.prev_len - dl.cur_len).median():.1f} mm shorter and the cut surface {dl.prev_cs.median():.2f} → {dl.cur_cs.median():.2f} mm. "
              f"Within 0.9 mm of the midline ({len(fn)} sections) the walk is one loop in {int((fn.pieces == 1).sum())} sections "
              f"(at most {int(fn.pieces.max())} pieces), steps at most {fn.max_step_um.max():.1f} µm, {int(fn.hops.sum())} hops over a "
              f"cut and {int(fn.closed_slits.sum())} closed slits"),
        anom=(f"Within 0.9 mm of the midline, medians per section, version 6 → version 7: EGL at the top of the line off the cut "
              f"surface {fr.egl_continuous.median():.1%} → {med('egl_continuous_after'):.1%} (lowest {fn.egl_continuous_after.min():.1%}); "
              f"sharp open turns {fq.turns_open_after.median():.0f} → {med('turns_open_after'):.0f}; sharp EGL peaks "
              f"{fr.egl_peaks.median():.0f} → {med('egl_peaks_after'):.0f}; IGL right under the EGL with no ML "
              f"{fr.no_ml_um.median():.0f} → {med('no_ml_um_after'):.0f} µm; columns that end before the IGL "
              f"{fr.geometry_um.median() / 1000:.2f} → {med('geometry_um_after') / 1000:.2f} mm; IGL present along the line "
              f"{fr.igl_present.median():.1%} → {med('igl_present_after'):.1%}; IGL in its largest piece: mean "
              f"{topo.igl4.mean():.1%} → {topo.igl5.mean():.1%}; white-matter pieces median {topo.wm4.median():.0f} → {topo.wm5.median():.0f}"))
    near = df[df.offset_um.abs() <= 600]
    cap = (f"Solid lines: new labels; dashed (A): old labels. Within 0.6 mm of the midline the new labels give median column "
           f"thicknesses of EGL {near.EGL_thick_med_um.median():.0f}, ML {near.ML_thick_med_um.median():.0f} and IGL "
           f"{near.IGL_thick_med_um.median():.0f} µm, and {near.igl_largest_frac.median():.0%} of a section's IGL lies in its "
           f"largest piece. They agree with the old labels on {near.agree_old.median():.0%} of the pixels.")
    tpl = (Path(__file__).parent / "allen_layers_template.html").read_text()
    data = dict(n_secs=str(len(df)), t_eval="\n".join(rows), series_caption=cap, data_json=json.dumps(items),
                truth_shape=truth_shape, v7_why=v7["why"] + ".", v7_line=v7["line"], v7_anom=v7["anom"])
    for k, v in data.items():
        tpl = tpl.replace("{{" + k + "}}", v)
    import re
    assert not re.findall(r"\{\{[a-z0-9_]+\}\}", tpl)
    (PAGE / "index.html").write_text(tpl)
    print("page", PAGE / "index.html", len(tpl))


if __name__ == "__main__":
    build()
