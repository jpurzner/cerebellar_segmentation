"""
Review page for the flattened Allen P7 Nissl sections in the IF page's layout (flatten_template.html; the user,
2026-11-26: "make the user interface the same as what we had for the immunofluorescence imaging, i would like to be
able to label the problem images locations"). A table of sections, then one section at a time: the section with the
walked line beside the unrolled strips, label sets previous / current version (allen_flatten.py; the previous labels resampled on the
current columns), the IGL line fitted through the labels with its flags, the refinement's error regions, and Flag
mode: click a wrong spot on a strip or on the section (it snaps to the nearest column point); a verdict and notes per
section. Answers go to the page database, collection allen_check_v7.

    python scripts/allen_check_page.py       # -> outputs/allen_check/page/ (index.html, chk/)
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import tifffile
from PIL import Image
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import allen_layers as A  # noqa: E402
import allen_flatten as AF  # noqa: E402
import flatten as F  # noqa: E402
import allen_turning_plot as TP  # noqa: E402

PAGE = A.ROOT / "outputs/allen_check/page"
SUB = "chk"                                              # published folder for the images and data
PREV = A.ROOT / "outputs/allen_flatten_v9"
CUR = AF.OUT
TEMPLATE = Path(__file__).parent / "flatten_template.html"
COLLECTION = "allen_check_v10"
LABSETS = [["prev", "Version 9"], ["current", "Version 10"]]
MAIN = "current"
UP = 1                                                   # overview scale (2 gave 0.5 MB per JPEG, 61 MB in all)
FILL = {2: (255, 214, 10), 3: (40, 110, 255), 4: (0, 200, 170), 5: (240, 100, 20), 6: (225, 50, 205)}   # IF codes
LAB_COLORS = {2: [255, 200, 0, 115], 3: [40, 110, 255, 60], 4: [0, 190, 160, 105], 5: [240, 100, 20, 85], 6: [225, 50, 205, 80]}
VIOLET = np.array((70, 45, 140), np.float32)
MID_RGB = (255, 60, 200)


def runs(m):
    return [[int(a), int(b)] for a, b in F._runs(np.asarray(m, bool))]


def ints(v):
    return [int(round(x)) if np.isfinite(x) else -1 for x in v]


def if_grid(lab):
    g = np.zeros(lab.shape, np.uint8)
    for a, b in AF.TO_IF.items():
        g[lab == a] = b
    return g


def nissl_strip(S, valid, ok):
    m = valid & ok[:, None]
    lo, hi = np.percentile(S[m], [2, 98]) if m.any() else (S.min(), S.max())
    d = np.clip((S - lo) / max(hi - lo, 1e-6), 0, 1)
    rgb = 255 - d[..., None] * (255 - VIOLET)
    rgb[~valid] = 0
    return rgb.transpose(1, 0, 2).astype(np.uint8)


def overview(crop, lab_if, mid, alpha=0.38):
    H, W = mid.shape
    base = crop[:H, :W].astype(np.float32)
    if lab_if is not None:
        for c, col in FILL.items():
            m = lab_if == c
            base[m] = (1 - alpha) * base[m] + alpha * np.array(col, np.float32)
    base[mid] = MID_RGB
    big = np.repeat(np.repeat(base.astype(np.uint8), UP, 0), UP, 1)
    return Image.fromarray(big)


def build(sec, row, notes):
    short = f"sec{sec}"
    Z = np.load(CUR / f"{short}.npz")
    N, Dn = Z["valid"].shape
    valid, req, cs, Q, X = Z["valid"], Z["ok"], Z["cs"], Z["Q"], Z["X"]
    lab7 = tifffile.imread(CUR / f"{short}_labels.tif")
    lab6 = tifffile.imread(PREV / f"{short}_labels.tif")
    flat = X.reshape(-1, 2).T
    Ls = {}
    for k, lab in (("prev", lab6), ("current", lab7)):
        L = ndi.map_coordinates(if_grid(lab), flat, order=0, mode="constant").reshape(N, Dn).astype(np.uint8)
        L[~valid] = 0
        Ls[k] = L
    sc = (F.coverage(Ls["current"], valid, AF.FPRM) & ~cs) | req
    files, fits, flags, stats = {}, {}, {}, {}
    img = PAGE / SUB
    Image.fromarray(nissl_strip(Z["S"].astype(np.float32), valid, req)).save(img / f"{short}_nissl.jpg", quality=80, optimize=True)
    files["nissl"] = f"{SUB}/{short}_nissl.jpg"
    for k, _ in LABSETS:
        Image.fromarray(Ls[k].T * 40).save(img / f"{short}_lab_{k}.png", optimize=True)
        files[f"lab_{k}"] = f"{SUB}/{short}_lab_{k}.png"
        il = F.igl_line(Ls[k], valid, sc, AF.FPRM)
        fits[k] = dict(top=ints(il["ftop"][::2]), bot=ints(il["fbot"][::2]), bridged=runs(il["bridged"]))
        flags[k] = {f: runs(il["flags"][f]) for f in ("missing", "off", "no_ml")}
        stats[k] = il["stats"]
    crop = tifffile.imread(A.ALLEN / "sections" / f"{short}_crop.tif")
    mid = Z["mid"].astype(bool)
    overview(crop, None, mid).save(img / f"{short}_over.jpg", quality=84, optimize=True)
    files["over"] = f"{SUB}/{short}_over.jpg"
    for k, lab in (("prev", lab6), ("current", lab7)):
        overview(crop, if_grid(lab), mid).save(img / f"{short}_over_{k}.jpg", quality=84, optimize=True)
        files[f"over_{k}"] = f"{SUB}/{short}_over_{k}.jpg"
    G = A.PX
    every, sub = 8, 5
    cols = []
    for i in range(0, N, every):
        n_ = int(valid[i].sum())
        pts = np.vstack([Q[i:i + 1], X[i, :n_:sub]]) * G if n_ else Q[i:i + 1] * G
        cols.append([int(round(v)) for v in pts.ravel()])
    regs = json.loads((CUR / f"{short}_regions.json").read_text())
    regions = [[int(r["a"]), int(r["b"]), 0, f"{r['type']} ({r['um']} µm, {round(r['changed_um2'] / 1000, 1)}k µm² changed)"] for r in regs]
    regions += [[a, b, 1, "columns end before the IGL (not fixed)"] for a, b in runs(Z["geo"])]
    _, wt = TP.turning(Z["n"], Z["piece"])                   # the column's turning over the next 100 um, per sample
    ev_out, ev_dip = TP.turn_events(Z, wt)
    turn_events = ([[a, b, "out", "sharp outward U-turn: the line goes round a thin tip (likely a loop in the EGL)"] for a, b in runs(ev_out)]
                   + [[a, b, "dip", "dip over deep EGL with no cut (likely a fissure without a cut)"] for a, b in runs(ev_dip)])
    ERRT = dict(loop="error: the line loops round a strip of EGL", egl="error: EGL far deeper than along the line around it",
                ml="error: ML far thicker than around it, or none between EGL and IGL", noigl="error: columns end without reaching the IGL")
    for k_, t_ in ERRT.items():                                   # the repair loop's error signs left on the corrected labels
        if f"err_{k_}" in Z.files:
            turn_events += [[a, b, k_, t_] for a, b in runs(Z[f"err_{k_}"])]
    piece = Z["piece"]
    cut_at = np.flatnonzero(np.diff(piece)) + 1
    st = dict(row, current=stats["current"], prev=stats["prev"], midline_um2=int(mid.sum() * G * G))
    data = dict(short=short, group=row["group"], N=int(N), Dn=int(Dn), step=AF.STEP, grid=[int(v) * UP for v in lab7.shape], grid_um=G / UP,
                ok=runs(req), pieces=[[int(a), int(b)] for a, b in zip(np.r_[0, cut_at], np.r_[cut_at, N])],
                Q=[int(round(v)) for v in (Q[::4] * G).ravel()], col_every=every, col_sub_um=sub * AF.STEP, cols=cols,
                fits=fits, flags=flags, files=files, stats=st, regions=regions,
                turn=[int(round(v)) for v in wt[::2]], turn_events=turn_events)
    (img / f"{short}.json").write_text(json.dumps(data, separators=(",", ":")))
    nt = notes.get(sec)
    return dict(short=short, group=row["group"], N=int(N), data=f"{SUB}/{short}.json", stats=st, prev_note=nt or "")


def km(x):
    return f"{x / 1000:.1f}"


def findings(fs, fr, mv, right, down):
    fn = fs[fs.offset_um.abs() <= 900]
    fq = fr.loc[fn.sec]
    med = lambda c: fn[c].median()
    ep, ec = PREV / "errors_v10_rule.csv", CUR / "errors_v10_rule.csv"
    if ep.exists() and ec.exists():
        e9, e10 = pd.read_csv(ep).set_index("sec"), pd.read_csv(ec).set_index("sec")
        kinds = [("loop", "loops"), ("hole", "line round closed patches"), ("band", "fused bands with no cut"), ("mouth", "cuts opening at the wrong end"), ("pieces", "extra pieces of line (inner loops, a split section)"), ("egl", "EGL too deep"),
                 ("ml", "ML too thick or missing"), ("noigl", "columns that end before the IGL")]
        err = (f"<b>Error left</b> (all {len(e10)} sections, the same rule for both versions): median {e9.total.median() / 1000:.2f} → "
               f"{e10.total.median() / 1000:.2f} mm per section, {e9.total.sum() / 1000:.0f} → {e10.total.sum() / 1000:.0f} mm in all; "
               + "; ".join(f"{t} {e9[k].sum() / 1000:.0f} → {e10[k].sum() / 1000:.0f} mm" for k, t in kinds)
               + f". Where version 9 still had less error ({int((fs.kept_from == 'v9').sum())} sections) its result is kept, and the two look the same. "
               "The errors still left show as coloured bars at the bottom of the band above each strip.")
    else:
        err = "<b>Error left</b>: not computed yet."
    return [
        "<b>How to use it.</b> Pick a section in the table, or in the list above the viewer. On the left is the section with the walked "
        "line: cyan where it has EGL under it, grey on the cut surface; numbers are millimetres along it from the start. On the right the line is unrolled into "
        "strips, surface at the top. <b>Labels</b> switches between version 9, version 10 and the Nissl alone, on both. <b>To mark a problem</b>, choose "
        "<b>Flag a spot</b> and click it, either on a strip or on the section; click it again to remove it. Give each section a verdict and a note.",
        "<b>Version 10, from your grades of version 9.</b> Three more repairs join the find-repair-repeat loop, each with its own error sign: "
        "<b>(1) Closed patches</b> (190: \"this inner loop at the end needs to be removed\"): a patch of EGL closed in by a loop of cut, which the walk "
        "dropped and then ran all the way round (197 of them in 127 sections, all under 0.02 mm², mostly EGL). The patch and its loop become one cut "
        "down the middle. <b>(2) Fused fissures with no cut</b> (250 and 242: \"ordering incorrect\", \"jumps back into the middle of the "
        "cerebellum\"): a band of EGL two EGLs wide, with a paler midline in the Nissl (the pia), gets a cut along that midline, joined to the outside "
        "through the EGL. If the new cut would split the section in two (in 242 the fissure's old cut ran out at the base), the old cut's other way out "
        "is closed. <b>(3) Cuts on the pia</b> (246: \"the egl is doubled up, missing the pial separation\"): every cut moves onto the pale line between "
        "the two fused EGLs, as the IF repair does with p27 and NeuN.",
        err,
        f"<b>Medians per section, version 9 → 10</b> (within 0.9 mm of the midline): IGL present along the line "
        f"{fq.igl_present_after.median():.1%} → {med('igl_present_after'):.1%}; columns that end before the IGL "
        f"{fq.geometry_um_after.median() / 1000:.2f} → {med('geometry_um_after') / 1000:.2f} mm; IGL right under the EGL with no ML "
        f"{fq.no_ml_um_after.median():.0f} → {med('no_ml_um_after'):.0f} µm; sharp EGL peaks {fq.egl_peaks_after.median():.0f} → {med('egl_peaks_after'):.0f}. "
        f"The walk is one loop in {int((fn.pieces == 1).sum())} of {len(fn)} sections (at most {int(fn.pieces.max())} pieces), steps of at most "
        f"{fn.max_step_um.max():.1f} µm, {int(fn.hops.sum())} hops over a cut, {int(fn.closed_slits.sum())} closed slits.",
        "<b>Not fixed yet.</b> 242: the central fissure is still walked from the base. Version 10 opened its top but kept the cut at the base, "
        "so the section split into two loops of line, and version 9 is kept there. 250: version 10 cuts the fused fissure you flagged, but that also "
        "left a small inner loop of line, so version 9 is kept there for now (extra pieces of line count as errors from this version on). 218 is a "
        "damaged slide. The EGL along the ventral surface facing the brainstem (198) is still labelled EGL.",
        "<b>The band above each strip</b>: how fast the column turns as it sweeps along (up = outward, down = into a cut). Orange shading: a sharp "
        "outward U-turn; blue: a dip over deep EGL with no cut. The bars along its bottom are the errors left.",
    ]


PREVSUM = pd.read_csv(PREV / "summary.csv").set_index("sec")


def main(step=4, max_off=900.0):
    (PAGE / SUB).mkdir(parents=True, exist_ok=True)
    fs = pd.read_csv(CUR / "summary.csv")
    fr = PREVSUM                                              # version 7 was already scored off its cut surface
    sel = fs[(fs.offset_um.abs() <= max_off) & (((fs.sec - 218) % step) == 0)].sort_values("offset_um")
    VN = {"right": "Looks right", "places": "Right, with problems in places", "wrong": "Wrong"}
    notes = {}
    for f in sorted((A.OUT / "grades" / "allen_check_v9").glob("sec*.json")):     # your answers on version 9 (page db allen_check_v9)
        d_ = json.loads(f.read_text())
        d_ = d_.get("data", d_)
        txt = VN.get(d_.get("verdict"), "")
        if d_.get("note"):
            txt += (" — " if txt else "") + d_["note"]
        if d_.get("spots"):
            txt += f" ({len(d_['spots'])} spots flagged)"
        notes[int(f.stem[3:])] = "Version 9: " + txt
    secs = []
    for r in sel.itertuples():
        row = dict(group=f"{r.offset_um:+.0f} µm".replace("-", "−"), length_um=int(r.length_mm * 1000),
                   covered_frac=round(float(np.load(CUR / f"sec{r.sec}.npz")["ok"].mean()), 3), midline_um2=0,
                   extra=dict(cs=f"{r.cut_surface_mm:.2f} mm", start=f"{json.loads(r.start_at)[1]:.0%} across"))
        secs.append(build(int(r.sec), row, notes))
        print("built", r.sec, flush=True)
    mv = fs.start_moved_um.fillna(0).to_numpy() > 0
    right = np.array([json.loads(v)[1] for v in fs.start_at])
    down = np.array([json.loads(v)[0] for v in fs.start_at])
    legend = ('<span><i style="background:rgba(255,200,0,0.6)"></i>EGL</span><span><i style="background:rgba(40,110,255,0.45)"></i>ML</span>'
              '<span><i style="background:rgba(0,190,160,0.6)"></i>IGL</span><span><i style="background:rgba(240,100,20,0.5)"></i>white matter</span>'
              '<span><i style="background:rgba(225,50,205,0.5)"></i>deep nuclei and white matter</span>'
              '<span><i style="background:rgba(120,130,145,0.85)"></i>cut surface: no EGL, not modelled</span>'
              '<span><i class="line" style="background:#fff;outline:1px solid #000"></i>line fitted through the IGL top and bottom</span>'
              '<span><i class="line" style="background:var(--f-miss)"></i>bridged gap / IGL missing under the line</span>'
              '<span><i class="line" style="background:var(--f-off)"></i>IGL boundary off the line</span>'
              '<span><i class="line" style="background:var(--f-noml)"></i>IGL touches the EGL, no ML</span>'
              '<span><i class="line" style="background:#4dff88"></i>stretch the refinement changed</span>'
              '<span><i class="line" style="background:#c8d0da"></i>columns end before the IGL</span>'
              '<span><i class="line" style="background:#d6dde6;outline:1px solid #555"></i>band above each strip: how fast the column turns (up = outward, down = into a cut; dashed ±180° per 100 µm)</span>'
              '<span><i style="background:rgba(255,120,40,0.6)"></i>sharp outward U-turn: likely a loop in the EGL</span>'
              '<span><i style="background:rgba(110,190,255,0.6)"></i>dip over deep EGL with no cut: likely a fissure without a cut</span>'
              '<span><i class="line" style="background:#ff5a36"></i>error left: loop</span>'
              '<span><i class="line" style="background:#ffd43b"></i>error left: EGL far too deep</span>'
              '<span><i class="line" style="background:#b197fc"></i>error left: ML far too thick or missing</span>'
              '<span><i class="line" style="background:#ced4da"></i>error left: columns end before the IGL</span>')
    data = dict(collection=COLLECTION, sections=secs, labsets=LABSETS, main=MAIN, stains=[["nissl", "Nissl"]], lab_colors=LAB_COLORS,
                edge_code=4, region_bars=True, shape_bars=False, flag_overview=True, flag_overview_um=40, turn_band=True, turn_band_px=56,
                verdicts=[["right", "Looks right"], ["places", "Right, with problems in places"], ["wrong", "Wrong"]],
                extra_cols=[["Cut surface", "cs"], ["Start", "start"]],
                title="Allen P7 flattened layers", findings=findings(fs, fr, mv, right, down), legend_html=legend,
                lede=("The Allen P7 Nissl sections, labelled with the layer model learned on your IF sections and flattened as the IF sections were. "
                      "Each section is unrolled along the outer face of the EGL: the line runs along the surface, down one side of every fissure and back "
                      "up the other, clockwise from the lower left. Columns run inward from it, so the layers should come out as horizontal bands."),
                table_note=("Sections every 80 µm within 0.9 mm of the midline. Numbers use version 8, over the line off the cut surface. &ldquo;EGL under "
                            "it&rdquo;: share of the line that is not cut surface. &ldquo;IGL present&rdquo;: share of that stretch with IGL in the column. "
                            "&ldquo;Line pieces&rdquo;: separate stretches of the fitted IGL line over 100 µm. &ldquo;Short columns&rdquo;: columns that end "
                            "within 60 µm with no IGL. &ldquo;Start&rdquo;: how far across the tissue the walk starts. Click a row to open it."),
                over_note=("The Nissl with the labels as see-through colour (Labels switch); magenta: the fissure cuts the line follows. The line is cyan where "
                           "it has EGL under it, grey on the cut surface; numbers are millimetres along it, from the start. Hover a strip to see that column "
                           "here; click here to jump the strips to that spot. In Flag mode a click here flags the nearest column point."),
                strip_note=("Each band is a stretch of the line, left to right, with the surface at the top and depth going down (1 pixel = 2 µm at zoom 1, "
                            "300 µm deep). Above it, the trace is how fast the column (the perpendicular line) turns as it sweeps along: up = outward, "
                            "round a tip; down = into a cut; a fissure is +90° at its mouth, −180° at its base. Orange: a sharp outward U-turn, the "
                            "line round a thin tip (likely a loop in the EGL); blue: a dip over deep EGL with no cut (likely a fissure without a cut). "
                            "Black: past the end of a column. Bars above the band: the IGL line's flags (orange, pink, red) and the "
                            "refinement's regions (green: changed, grey: columns end before the IGL). In Flag mode, click a spot that is wrong; click it "
                            "again to remove it."))
    page = TEMPLATE.read_text().replace("__DATA__", json.dumps(data, separators=(",", ":")))
    page = page.replace("<title>Flattened Cerebellum</title>", "<title>Allen P7 Layer Labels</title>", 1)
    (PAGE / "index.html").write_text(page)
    tot = sum(f.stat().st_size for f in PAGE.rglob("*") if f.is_file())
    print(f"page: {len(list(PAGE.rglob('*')))} files, {tot / 1e6:.1f} MB")


if __name__ == "__main__":
    main()
