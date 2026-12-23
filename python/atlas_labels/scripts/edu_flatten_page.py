"""
Review page for the flattened EdU slides (edu_flatten.py), in the IF flattening page's layout (flatten_template.html):
a table of sections, then one section at a time, the section with the walked line beside the unrolled strips (DAPI +
EdU, DAPI, EdU; the network layers as see-through fills), and Flag mode (click a wrong spot on a strip or the section; a
verdict and a note per section; answers in the page database, collection edu_flatten_v1). Also the EdU+ nuclei by depth
on the strips (edu_profile).

    python3 scripts/edu_flatten_page.py                    # DAPI-only layers -> outputs/edu_flatten/page/ (index.html, chk/)
    EDU_LAYERS=p27 python3 scripts/edu_flatten_page.py     # DAPI + p27 layers -> outputs/edu_flatten_p27/page/ (db edu_flatten_p27_v1)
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
import edu_flatten as EF  # noqa: E402
import allen_flatten as AF  # noqa: E402
import allen_turning_plot as TP  # noqa: E402
import flatten as F  # noqa: E402
import seg_edu as SE  # noqa: E402

PAGE = EF.OUT / "page"
SUB = "chk"
TEMPLATE = Path(__file__).parent / "flatten_template.html"
P27 = EF.SOURCE == "p27"
COLLECTION = "edu_flatten_p27_v1" if P27 else "edu_flatten_v1"
LABSETS = [["net", "Network layers"]]
MAIN = "net"
UP = 2                                                    # overview at 2 um per pixel
G = EF.GRID
STEP = EF.STEP
FILL = {2: (255, 214, 10), 3: (40, 110, 255), 4: (0, 200, 170), 5: (240, 100, 20)}
LAB_COLORS = {2: [255, 200, 0, 115], 3: [40, 110, 255, 60], 4: [0, 190, 160, 105], 5: [240, 100, 20, 85]}
DAPI_RGB = np.array((70, 120, 255), np.float32)
EDU_RGB = np.array((80, 255, 110), np.float32)
MID_RGB = (255, 60, 200)


def runs(m):
    return [[int(a), int(b)] for a, b in F._runs(np.asarray(m, bool))]


def ints(v):
    return [int(round(x)) if np.isfinite(x) else -1 for x in v]


def norm(a, m, lo_q, hi_q, gamma=1.0):
    lo, hi = np.percentile(a[m], [lo_q, hi_q]) if m.any() else (a.min(), a.max())
    return np.clip((a - lo) / max(hi - lo, 1e-6), 0, 1) ** gamma, (float(lo), float(hi))


def edu_bg(E, sigma_px):
    """EdU minus a broad background (15 um), so the nuclei stand out over the tissue's own glow."""
    return E - ndi.gaussian_filter(E, sigma_px)


def merge(d, e):
    rgb = d[..., None] * DAPI_RGB + e[..., None] * EDU_RGB
    return np.clip(rgb, 0, 255).astype(np.uint8)


def strip_images(Z, img, short):
    valid, ok = Z["valid"], Z["ok"]
    m = valid & ok[:, None]
    D = Z["S_dapi"].astype(np.float32)
    E = edu_bg(Z["S_edu"].astype(np.float32), 15.0 / STEP)
    d, dr = norm(D, m, 1, 99.5)
    e, er = norm(E, m, 50, 99.8, 0.8)
    files = {}
    views = [("merge", merge(d, e)), ("dapi", (d[..., None] * 255).repeat(3, -1).astype(np.uint8)),
             ("edu", (e[..., None] * 255).repeat(3, -1).astype(np.uint8))]
    if P27:                                                   # the second page is p27
        q, _ = norm(Z["S_second"].astype(np.float32), m, 1, 99.5)
        views.append(("p27", (q[..., None] * 255).repeat(3, -1).astype(np.uint8)))
    for k, a in views:
        a[~valid] = 0
        Image.fromarray(a.transpose(1, 0, 2)).save(img / f"{short}_{k}.jpg", quality=82, optimize=True)
        files[k] = f"{SUB}/{short}_{k}.jpg"
    return files, dr, er


def overview_base(id_, shape, dr, er):
    """the section at 2 um per pixel, DAPI + EdU as on the strips."""
    meta = {s["id"]: s for s in SE.sections()}
    raw = tifffile.imread(meta[id_]["path"])
    H, W = shape[0] * UP, shape[1] * UP
    out = []
    for p in (2, 0):
        a = ndi.gaussian_filter(raw[p].astype(np.float32), 1.0 / SE.PX)
        a = ndi.zoom(a, (H / a.shape[0], W / a.shape[1]), order=1)[:H, :W]
        out.append(a)
    D, E = out
    E = edu_bg(E, 15.0 / (G / UP))
    d = np.clip((D - dr[0]) / max(dr[1] - dr[0], 1e-6), 0, 1)
    e = np.clip((E - er[0]) / max(er[1] - er[0], 1e-6), 0, 1) ** 0.8
    return merge(d, e)


def overview(base, lab_if, mid, alpha=0.38):
    b = base.astype(np.float32).copy()
    if lab_if is not None:
        big = np.repeat(np.repeat(lab_if, UP, 0), UP, 1)[:b.shape[0], :b.shape[1]]
        for c, col in FILL.items():
            mm_ = big == c
            b[mm_] = (1 - alpha) * b[mm_] + alpha * np.array(col, np.float32)
    mb = np.repeat(np.repeat(mid, UP, 0), UP, 1)[:b.shape[0], :b.shape[1]]
    b[mb] = MID_RGB
    return Image.fromarray(b.astype(np.uint8))


def edu_profile(Z):
    """EdU+ nuclei on the strip by depth: absolute (um below the line) and layer-relative (0-1 EGL, 1-2 ML, 2-3 IGL,
    3-4 the first 100 um below the IGL), on columns off the cut surface with EGL at the top and the IGL line fitted;
    per mm of such line. Also the EGL's EdU+ nuclei in its outer and inner half."""
    L, valid, ok = Z["L"], Z["valid"], Z["ok"]
    sc = (F.coverage(L, valid, EF.FPRM) & ~Z["cs"]) | ok
    il = F.igl_line(L, valid, sc, EF.FPRM)
    eb, ftop, fbot = il["eb"], il["ftop"], il["fbot"]
    lead = AF.egl_lead(L, valid)
    good = ok & np.isfinite(eb) & np.isfinite(ftop) & np.isfinite(fbot) & (lead == 0) & (ftop > eb) & (fbot > ftop)
    pk = Z["pk"]
    i, k = pk[:, 0], pk[:, 1]
    use = good[i]
    i, k = i[use], k[use]
    d = (k + 0.5) * STEP
    e, t, b = eb[i], ftop[i], fbot[i]
    u = np.where(d < e, d / e, np.where(d < t, 1 + (d - e) / (t - e), np.where(d < b, 2 + (d - t) / (b - t), 3 + (d - b) / 100.0)))
    mm_line = good.sum() * STEP / 1000
    hu, _ = np.histogram(u, bins=np.arange(0, 4.01, 0.1))
    hd, _ = np.histogram(d, bins=np.arange(0, 300.1, 10))
    lay = dict(egl_outer=int((u < 0.5).sum()), egl_inner=int(((u >= 0.5) & (u < 1)).sum()), ml=int(((u >= 1) & (u < 2)).sum()),
               igl=int(((u >= 2) & (u < 3)).sum()), below=int((u >= 3).sum()))
    return dict(mm_line=round(float(mm_line), 2), n=int(len(u)), per_mm_u=(hu / max(mm_line, 1e-6)).round(1).tolist(),
                per_mm_d=(hd / max(mm_line, 1e-6)).round(1).tolist(), layers=lay,
                egl_um=round(float(np.median(eb[good])), 1), ml_um=round(float(np.median((ftop - eb)[good])), 1),
                igl_um=round(float(np.median((fbot - ftop)[good])), 1))


def build(id_, row):
    short = id_.replace("edu_", "")
    Z = np.load(EF.OUT / f"{id_}.npz")
    N, Dn = Z["valid"].shape
    valid, req, cs, Q, X = Z["valid"], Z["ok"], Z["cs"], Z["Q"], Z["X"]
    img = PAGE / SUB
    files, dr, er = strip_images(Z, img, short)
    L = Z["L"]
    Image.fromarray(L.T * 40).save(img / f"{short}_lab_net.png", optimize=True)
    files["lab_net"] = f"{SUB}/{short}_lab_net.png"
    sc = (F.coverage(L, valid, EF.FPRM) & ~cs) | req
    il = F.igl_line(L, valid, sc, EF.FPRM)
    fits = {MAIN: dict(top=ints(il["ftop"][::2]), bot=ints(il["fbot"][::2]), bridged=runs(il["bridged"]))}
    flags = {MAIN: {f: runs(il["flags"][f]) for f in ("missing", "off", "no_ml")}}
    g, mid = Z["g"], Z["mid"].astype(bool)
    base = overview_base(id_, g.shape, dr, er)
    overview(base, None, mid).save(img / f"{short}_over.jpg", quality=84, optimize=True)
    files["over"] = f"{SUB}/{short}_over.jpg"
    overview(base, g, mid).save(img / f"{short}_over_net.jpg", quality=84, optimize=True)
    files["over_net"] = f"{SUB}/{short}_over_net.jpg"
    every, sub = 8, 5
    cols = []
    for i in range(0, N, every):
        n_ = int(valid[i].sum())
        pts = np.vstack([Q[i:i + 1], X[i, :n_:sub]]) * G if n_ else Q[i:i + 1] * G
        cols.append([int(round(v)) for v in pts.ravel()])
    regions = [[a, b, 1, "columns end before the IGL"] for a, b in runs(Z["err_noigl"])]
    _, wt = TP.turning(Z["n"], Z["piece"])
    ev_out, ev_dip = TP.turn_events(Z, wt)
    turn_events = ([[a, b, "out", "sharp outward U-turn: the line goes round a thin tip (likely a loop in the EGL)"] for a, b in runs(ev_out)]
                   + [[a, b, "dip", "dip over deep EGL with no cut (likely a fissure without a cut)"] for a, b in runs(ev_dip)])
    ERRT = dict(loop="error: the line loops round a strip of EGL", egl="error: EGL far deeper than along the line around it",
                ml="error: ML far thicker than around it, or none between EGL and IGL", noigl="error: columns end without reaching the IGL")
    for k_, t_ in ERRT.items():
        turn_events += [[a, b, k_, t_] for a, b in runs(Z[f"err_{k_}"])]
    piece = Z["piece"]
    cut_at = np.flatnonzero(np.diff(piece)) + 1
    st = dict(row, net=il["stats"], midline_um2=int(mid.sum() * G * G))
    data = dict(short=short, group=row["group"], N=int(N), Dn=int(Dn), step=STEP, grid=[int(v) * UP for v in g.shape], grid_um=G / UP,
                ok=runs(req), pieces=[[int(a), int(b)] for a, b in zip(np.r_[0, cut_at], np.r_[cut_at, N])],
                Q=[int(round(v)) for v in (Q[::4] * G).ravel()], col_every=every, col_sub_um=sub * STEP, cols=cols,
                fits=fits, flags=flags, files=files, stats=st, regions=regions,
                turn=[int(round(v)) for v in wt[::2]], turn_events=turn_events)
    (img / f"{short}.json").write_text(json.dumps(data, separators=(",", ":")))
    return dict(short=short, group=row["group"], N=int(N), data=f"{SUB}/{short}.json", stats=st, prev_note=""), edu_profile(Z)


def main():
    (PAGE / SUB).mkdir(parents=True, exist_ok=True)
    fs = pd.read_csv(EF.OUT / "summary.csv")
    meta = {m["id"]: m for m in json.loads((EF.EDU / "meta.json").read_text())}
    secs, prof = [], {}
    for r in fs.sort_values("id").itertuples():
        m = meta[r.id]
        row = dict(group=f"slide {m['slide']} · pos {m['pos']}", length_um=int(r.length_mm * 1000),
                   covered_frac=round(float(np.load(EF.OUT / f"{r.id}.npz")["ok"].mean()), 3), midline_um2=0,
                   extra=dict(err=f"{r.err_um_final / 1000:.2f} mm", edu=f"{r.edu_on_strip / max(r.edu_pos, 1):.0%}"))
        s, p = build(r.id, row)
        secs.append(s)
        prof[r.id] = dict(p, slide=m["slide"], pos=m["pos"])
        print("built", r.id, flush=True)
    (EF.OUT / "edu_profile.json").write_text(json.dumps(prof, indent=1))
    write_page(secs, prof, fs)
    return secs, prof, fs


PROFILE_CARD = """<section class="card" id="profile">
  <div class="bar"><h2 style="margin-right:auto">EdU+ nuclei by depth on the strips</h2>
    <span class="ctl">Depth <span class="seg" role="group" aria-label="Depth scale" id="pscale"></span></span></div>
  <p class="muted" id="pnote"></p>
  <div id="pchart" style="position:relative"></div>
  <div class="tbl"><table id="ptab"></table></div>
</section>
"""

PROFILE_JS = r"""<script>
(() => {
  const P = DATA.profile; if (!P) return;
  const $p = (id) => document.getElementById(id);
  const NS = "http://www.w3.org/2000/svg";
  const mk = (tag, at, par) => { const e = document.createElementNS(NS, tag); for (const k in at) e.setAttribute(k, at[k]); if (par) par.appendChild(e); return e; };
  const S = P.sections;
  const med = (a) => { const s = a.slice().sort((x, y) => x - y), n = s.length; return n % 2 ? s[(n - 1) / 2] : (s[n / 2 - 1] + s[n / 2]) / 2; };
  const st = { scale: "u" };
  const SC = [["u", "Relative to the layers"], ["d", "Microns below the surface"]];
  const g = $p("pscale");
  for (const [v, t] of SC) {
    const b = document.createElement("button"); b.type = "button"; b.dataset.v = v; b.textContent = t; b.setAttribute("aria-pressed", String(v === st.scale));
    b.addEventListener("click", () => { st.scale = v; g.querySelectorAll("button").forEach((x) => x.setAttribute("aria-pressed", String(x.dataset.v === v))); draw(); });
    g.appendChild(b);
  }
  const host = $p("pchart");
  const tip = document.createElement("div");
  tip.style.cssText = "position:absolute;pointer-events:none;background:var(--surface);border:1px solid var(--line);border-radius:4px;padding:6px 8px;font:12px var(--mono);color:var(--fg);display:none;white-space:nowrap;box-shadow:0 2px 8px rgba(0,0,0,.15)";
  function draw() {
    host.textContent = ""; host.appendChild(tip);
    const rel = st.scale === "u";
    const xs = rel ? P.bins_u : P.bins_d, key = rel ? "per_mm_u" : "per_mm_d", bw = rel ? 0.1 : 10;
    const W = Math.max(320, host.clientWidth || 900), H = 300, m = { l: 52, r: 14, t: 26, b: 40 };
    const svg = mk("svg", { width: W, height: H, viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "EdU+ nuclei per mm of line by depth" }, host);
    const x0 = xs[0] - bw / 2, x1 = xs[xs.length - 1] + bw / 2;
    const ymax = Math.max(...S.flatMap((s) => s[key])) * 1.05;
    const X = (v) => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r), Y = (v) => H - m.b - v / ymax * (H - m.t - m.b);
    if (rel) {
      const bands = [[0, 1, "EGL", "rgba(255,200,0,0.16)"], [1, 2, "ML", "rgba(40,110,255,0.10)"], [2, 3, "IGL", "rgba(0,190,160,0.14)"], [3, 4, "below the IGL (100 µm)", "rgba(240,100,20,0.10)"]];
      for (const [a, b, t, c] of bands) {
        mk("rect", { x: X(a), y: m.t, width: X(b) - X(a), height: H - m.t - m.b, fill: c }, svg);
        const tx = mk("text", { x: (X(a) + X(b)) / 2, y: m.t - 8, "text-anchor": "middle", fill: "var(--fg2)", "font-size": 12, "font-family": "var(--text)" }, svg); tx.textContent = t;
      }
      mk("line", { x1: X(0.5), x2: X(0.5), y1: m.t, y2: H - m.b, stroke: "var(--muted)", "stroke-dasharray": "3 3", "stroke-width": 1 }, svg);
      const tx = mk("text", { x: X(0.5) + 4, y: m.t + 14, fill: "var(--muted)", "font-size": 11, "font-family": "var(--mono)" }, svg); tx.textContent = "outer | inner";
    }
    const yt = []; const stepY = ymax > 40 ? 10 : 5;
    for (let v = 0; v <= ymax; v += stepY) yt.push(v);
    for (const v of yt) {
      mk("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), stroke: "var(--line)", "stroke-width": 1 }, svg);
      const t = mk("text", { x: m.l - 6, y: Y(v) + 4, "text-anchor": "end", fill: "var(--muted)", "font-size": 11, "font-family": "var(--mono)" }, svg); t.textContent = v;
    }
    const xt = rel ? [0, 1, 2, 3, 4] : [0, 50, 100, 150, 200, 250, 300];
    for (const v of xt) { const t = mk("text", { x: X(v), y: H - m.b + 16, "text-anchor": "middle", fill: "var(--muted)", "font-size": 11, "font-family": "var(--mono)" }, svg); t.textContent = v; }
    const xl = mk("text", { x: (m.l + W - m.r) / 2, y: H - 6, "text-anchor": "middle", fill: "var(--fg2)", "font-size": 12, "font-family": "var(--text)" }, svg);
    xl.textContent = rel ? "depth: 0 = surface, 1 = EGL bottom, 2 = IGL top, 3 = IGL bottom (each column's own)" : "depth below the line (µm)";
    const yl = mk("text", { x: 14, y: (m.t + H - m.b) / 2, "text-anchor": "middle", fill: "var(--fg2)", "font-size": 12, "font-family": "var(--text)", transform: `rotate(-90 14 ${(m.t + H - m.b) / 2})` }, svg);
    yl.textContent = rel ? "EdU+ per mm of line, per 0.1" : "EdU+ per mm of line, per 10 µm";
    const path = (vals) => vals.map((v, i) => (i ? "L" : "M") + X(xs[i]).toFixed(1) + "," + Y(v).toFixed(1)).join("");
    for (const s of S) mk("path", { d: path(s[key]), fill: "none", stroke: "var(--muted)", "stroke-opacity": 0.45, "stroke-width": 1 }, svg);
    const mv = xs.map((_, i) => med(S.map((s) => s[key][i])));
    mk("path", { d: path(mv), fill: "none", stroke: "var(--accent)", "stroke-width": 2.5, "stroke-linejoin": "round" }, svg);
    const lg = mk("g", {}, svg);
    mk("line", { x1: W - m.r - 190, x2: W - m.r - 170, y1: m.t + 12, y2: m.t + 12, stroke: "var(--accent)", "stroke-width": 2.5 }, lg);
    let t = mk("text", { x: W - m.r - 164, y: m.t + 16, fill: "var(--fg2)", "font-size": 12, "font-family": "var(--text)" }, lg); t.textContent = "median of 12 sections";
    mk("line", { x1: W - m.r - 190, x2: W - m.r - 170, y1: m.t + 30, y2: m.t + 30, stroke: "var(--muted)", "stroke-opacity": 0.6, "stroke-width": 1 }, lg);
    t = mk("text", { x: W - m.r - 164, y: m.t + 34, fill: "var(--fg2)", "font-size": 12, "font-family": "var(--text)" }, lg); t.textContent = "each section";
    const cross = mk("line", { y1: m.t, y2: H - m.b, stroke: "var(--fg2)", "stroke-width": 1, visibility: "hidden" }, svg);
    const dot = mk("circle", { r: 4.5, fill: "var(--accent)", stroke: "var(--surface)", "stroke-width": 2, visibility: "hidden" }, svg);
    const hit = mk("rect", { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: "transparent" }, svg);
    hit.addEventListener("mousemove", (e) => {
      const r = svg.getBoundingClientRect(), px = e.clientX - r.left;
      const v = x0 + (px - m.l) / (W - m.l - m.r) * (x1 - x0);
      const i = Math.max(0, Math.min(xs.length - 1, Math.round((v - xs[0]) / bw)));
      const vals = S.map((s) => s[key][i]);
      cross.setAttribute("x1", X(xs[i])); cross.setAttribute("x2", X(xs[i])); cross.setAttribute("visibility", "visible");
      dot.setAttribute("cx", X(xs[i])); dot.setAttribute("cy", Y(mv[i])); dot.setAttribute("visibility", "visible");
      const lo = (xs[i] - bw / 2), hi = (xs[i] + bw / 2);
      tip.innerHTML = (rel ? `depth ${lo.toFixed(1)}–${hi.toFixed(1)}` : `${lo.toFixed(0)}–${hi.toFixed(0)} µm`) + `<br>median <b>${mv[i].toFixed(1)}</b> per mm<br>range ${Math.min(...vals).toFixed(1)}–${Math.max(...vals).toFixed(1)}`;
      tip.style.display = "block";
      const tx = X(xs[i]) + 12, tw = tip.offsetWidth;
      tip.style.left = (tx + tw > W ? X(xs[i]) - tw - 12 : tx) + "px"; tip.style.top = (m.t + 6) + "px";
    });
    hit.addEventListener("mouseleave", () => { cross.setAttribute("visibility", "hidden"); dot.setAttribute("visibility", "hidden"); tip.style.display = "none"; });
  }
  draw(); window.addEventListener("resize", draw);
  $p("pnote").innerHTML = P.note;
  const T = $p("ptab"), K = [["egl_outer", "Outer EGL"], ["egl_inner", "Inner EGL"], ["ml", "ML"], ["igl", "IGL"], ["below", "Below the IGL"]];
  let hh = "<thead><tr><th>Section</th><th>Position</th><th>EdU+ counted</th><th>per mm of line</th>" + K.map((k) => `<th>${k[1]}</th>`).join("") + "<th>EGL</th><th>ML</th><th>IGL</th></tr></thead><tbody>";
  for (const s of S) {
    const tot = K.reduce((a, k) => a + s.layers[k[0]], 0) || 1;
    hh += `<tr><td>${s.short}</td><td class="num">${s.pos}</td><td class="num">${s.n}</td><td class="num">${(s.n / s.mm_line).toFixed(0)}</td>` + K.map((k) => `<td class="num">${Math.round(100 * s.layers[k[0]] / tot)}%</td>`).join("") + `<td class="num">${Math.round(s.egl_um)} µm</td><td class="num">${Math.round(s.ml_um)} µm</td><td class="num">${Math.round(s.igl_um)} µm</td></tr>`;
  }
  T.innerHTML = hh + "</tbody>";
  T.querySelectorAll("tbody tr").forEach((tr) => { tr.style.cursor = "default"; });
})();
</script>"""


def write_page(secs, prof, fs):
    S = []
    for id_, p in sorted(prof.items(), key=lambda kv: (kv[1]["slide"], kv[1]["pos"])):
        S.append(dict(short=id_.replace("edu_", ""), **p))
    profile = dict(bins_u=[round(0.05 + 0.1 * i, 2) for i in range(40)], bins_d=[5 + 10 * i for i in range(30)], sections=S, note=PROFILE_NOTE)
    legend = ('<span><i style="background:rgba(255,200,0,0.6)"></i>EGL</span><span><i style="background:rgba(40,110,255,0.45)"></i>ML</span>'
              '<span><i style="background:rgba(0,190,160,0.6)"></i>IGL</span><span><i style="background:rgba(240,100,20,0.5)"></i>white matter</span>'
              '<span><i style="background:rgba(120,130,145,0.85)"></i>cut surface: no EGL, not modelled</span>'
              '<span><i class="line" style="background:#fff;outline:1px solid #000"></i>line fitted through the IGL top and bottom</span>'
              '<span><i class="line" style="background:var(--f-miss)"></i>bridged gap / IGL missing under the line</span>'
              '<span><i class="line" style="background:var(--f-off)"></i>IGL boundary off the line</span>'
              '<span><i class="line" style="background:var(--f-noml)"></i>IGL touches the EGL, no ML</span>'
              '<span><i class="line" style="background:#c8d0da"></i>columns end before the IGL</span>'
              '<span><i class="line" style="background:#d6dde6;outline:1px solid #555"></i>band above each strip: how fast the column turns</span>'
              '<span><i style="background:rgba(255,120,40,0.6)"></i>sharp outward U-turn</span>'
              '<span><i style="background:rgba(110,190,255,0.6)"></i>dip over deep EGL with no cut</span>'
              '<span><i class="line" style="background:#ff5a36"></i>error left: loop</span>'
              '<span><i class="line" style="background:#ffd43b"></i>error left: EGL far too deep</span>'
              '<span><i class="line" style="background:#b197fc"></i>error left: ML far too thick or missing</span>'
              '<span><i class="line" style="background:#ced4da"></i>error left: columns end before the IGL</span>')
    data = dict(collection=COLLECTION, sections=secs, labsets=LABSETS, main=MAIN,
                stains=[["merge", "DAPI + EdU"], ["dapi", "DAPI"], ["edu", "EdU"]] + ([["p27", "p27"]] if P27 else []), lab_colors=LAB_COLORS,
                edge_code=4, region_bars=True, shape_bars=False, flag_overview=True, flag_overview_um=40, turn_band=True, turn_band_px=56,
                verdicts=[["right", "Flattening looks right"], ["places", "Right, with problems in places"], ["wrong", "Flattening is wrong"]],
                extra_cols=[["Error left", "err"], ["EdU+ on strip", "edu"]],
                title="Flattened EdU slides", findings=findings(fs, prof), legend_html=legend, profile=profile,
                lede=("The 12 EdU sections, unrolled along the outer face of the EGL as the IF and Allen sections were. The layers are the corpus "
                      "network's, from " + ("DAPI and p27" if P27 else "the DAPI alone") + "; the fissure cuts are found in them (a fused fissure is one block of EGL with the two folia on "
                      "opposite sides). The line runs along the surface, down one side of every fissure and back up the other, clockwise. Columns run "
                      "inward from it, so the layers should come out as horizontal bands, and the EdU+ nuclei can be read by depth."),
                table_note=("Numbers over the line off the cut surface, from the network layers as walked. &ldquo;EGL under it&rdquo;: share of the line that is "
                            "not cut surface. &ldquo;IGL present&rdquo;: share of that stretch with IGL in the column. &ldquo;Error left&rdquo;: the repair "
                            "loop's error signs still on the strip (loops in the EGL, EGL far too deep, ML abnormal, columns that never reach the IGL, extra "
                            "pieces of line). &ldquo;EdU+ on strip&rdquo;: share of the section's EdU+ nuclei that fall within 300 µm of the line. Click a row to open it."),
                over_note=("DAPI blue, EdU green; the network layers as see-through colour (Labels); magenta: the fissure cuts the line follows. The line is "
                           "cyan where it has EGL under it, grey on the cut surface; numbers are millimetres along it, from the start. Hover a strip to see that "
                           "column here; click here to jump the strips to that spot. In Flag mode a click here flags the nearest column point."),
                strip_note=("Each band is a stretch of the line, left to right, with the surface at the top and depth going down (1 pixel = 2 µm at zoom 1, "
                            "300 µm deep). DAPI blue, EdU green (minus its broad background). Above it: how fast the column turns as it sweeps along (up = "
                            "outward round a tip, down = into a cut); bars along its bottom are the errors left. In Flag mode, click a spot that is wrong; "
                            "click it again to remove it."))
    page = TEMPLATE.read_text().replace("__DATA__", json.dumps(data, separators=(",", ":")))
    page = page.replace("<title>Flattened Cerebellum</title>", '<meta charset="utf-8">\n<title>Flattened EdU Slides</title>', 1)
    anchor = '<section class="card">\n  <h2>Every section</h2>'
    assert anchor in page
    page = page.replace(anchor, PROFILE_CARD + anchor, 1)
    page = page.replace("</script>", "</script>\n" + PROFILE_JS, 1) if page.count("</script>") == 1 else page + PROFILE_JS
    (PAGE / "index.html").write_text(page)
    tot = sum(f.stat().st_size for f in PAGE.rglob("*") if f.is_file())
    print(f"page: {len(list(PAGE.rglob('*')))} files, {tot / 1e6:.1f} MB")


PROFILE_NOTE = ("Every EdU+ nucleus (the EdU page's peaks above each section's threshold) placed on its column, on columns off the cut "
                "surface with EGL at the top and an IGL line fitted under them. &ldquo;Relative to the layers&rdquo; uses each column's own EGL "
                "bottom and IGL top and bottom (the fitted IGL line), so folia of different thickness line up. Counts are per mm of line. "
                "The EdU was not used for the layers or the line.")


def p27_note(fs, prof):
    """what the p27 layers changed, against the DAPI-only flattening (outputs/edu_flatten)."""
    d = pd.read_csv(EF.ROOT / "outputs/edu_flatten/summary.csv").set_index("id")
    dp = json.loads((EF.ROOT / "outputs/edu_flatten/edu_profile.json").read_text())
    f = fs.set_index("id").loc[d.index]
    rg = lambda a, k=0, pct=False: (f"{a.min():.0%}–{a.max():.0%}" if pct else f"{a.min():.{k}f}–{a.max():.{k}f}")
    h = json.loads((EF.ROOT / "outputs/seg/edu_p27/heldout.json").read_text())
    h20 = [r for r in h if r["source"] == "IF 20x"]
    med = lambda k, q: float(np.median([r[k][q] for r in h20]))
    better = sum(r["dapi_p27"]["acc_layers"] > r["dapi"]["acc_layers"] for r in h)
    return (f"<b>Layers from DAPI + p27.</b> The second page of these slides is p27, which the layer network was trained with. On the {len(h)} "
            f"hand-labelled IF sections held out from training, adding p27 to DAPI did better on {better} of {len(h)} (20x layer accuracy "
            f"{med('dapi', 'acc_layers'):.3f} → {med('dapi_p27', 'acc_layers'):.3f}, mostly the IGL: Dice {med('dapi', 'igl'):.3f} → {med('dapi_p27', 'igl'):.3f}). "
            "With p27 the network also calls sparse meninges at the surface &ldquo;EGL&rdquo;; EGL cells with nuclei under about a third of the local density "
            "are turned back to ML, and the trim of ML outside the EGL then takes them out "
            f"({fs.outer_ml_um2.min() / 1e6:.2f}–{fs.outer_ml_um2.max() / 1e6:.2f} mm² per section). Against the DAPI-only flattening: EGL at the top "
            f"{rg(d.egl_continuous, pct=True)} → {rg(f.egl_continuous, pct=True)} of the columns, IGL present {rg(d.igl_present, pct=True)} → "
            f"{rg(f.igl_present, pct=True)}, error left (median) {d.err_um_final.median() / 1000:.2f} → {f.err_um_final.median() / 1000:.2f} mm; "
            f"layer thickness EGL {mlr_(dp, 'egl_um')} → {mlr_(prof, 'egl_um')} µm, ML {mlr_(dp, 'ml_um')} → {mlr_(prof, 'ml_um')} µm, "
            f"IGL {mlr_(dp, 'igl_um')} → {mlr_(prof, 'igl_um')} µm.")


def mlr_(ps, k):
    v = [q[k] for q in ps.values()]
    return f"{min(v):.0f}–{max(v):.0f}"


def findings(fs, prof):
    v1 = pd.read_csv(EF.OUT / "v1" / "summary.csv") if (EF.OUT / "v1" / "summary.csv").exists() else None
    K = ["egl_outer", "egl_inner", "ml", "igl", "below"]
    share = {k: [100 * p["layers"][k] / max(sum(p["layers"][q] for q in K), 1) for p in prof.values()] for k in K}
    rng = lambda v: f"{min(v):.0f}–{max(v):.0f}"
    pos3 = [p for p in prof.values() if p["pos"] == 3]
    oth = [p for p in prof.values() if p["pos"] != 3]
    mlr = lambda ps, k: f"{min(q[k] for q in ps):.0f}–{max(q[k] for q in ps):.0f}"
    meninges = fs.outer_ml_um2 / 1e6
    out = [
        "<b>How to use it.</b> Pick a section in the table or the list above the viewer. On the left is the section with the walked line "
        "(cyan where it has EGL under it, grey on the cut surface; numbers are millimetres along it). On the right the line is unrolled into strips, "
        "surface at the top. <b>Stain</b> switches DAPI + EdU, " + ("DAPI, EdU or p27" if P27 else "DAPI or EdU") + "; <b>Labels</b> turns the network layers on or off. To mark a problem, "
        "choose <b>Flag a spot</b> and click it on a strip or on the section; give each section a verdict and a note.",
        f"<b>It works.</b> All {len(fs)} sections unroll as one loop of line ({fs.length_mm.min():.1f}–{fs.length_mm.max():.1f} mm), in steps of at "
        f"most {fs.max_step_um.max():.0f} µm, with no hops over a cut and no closed slits. EGL is at the top of {fs.egl_continuous.min():.0%}–"
        f"{fs.egl_continuous.max():.0%} of the columns off the cut surface, and IGL is present along {fs.igl_present.min():.0%}–{fs.igl_present.max():.0%} "
        f"of the line. The repair loop's error signs left: {fs.err_um_final.min() / 1000:.2f}–{fs.err_um_final.max() / 1000:.2f} mm of line per section "
        f"(median {fs.err_um_final.median() / 1000:.2f} mm), mostly thin stretches where the ML is missing or the column stops short.",
    ]
    if P27:
        out.append(p27_note(fs, prof))
    elif v1 is not None:
        out.append(
            f"<b>The one fix it needed.</b> On the first run 11 of 12 sections failed: EGL at the top of only {v1.egl_continuous.drop(v1.index[v1.id == 'edu_s1_3']).min():.0%}–"
            f"{v1.egl_continuous.drop(v1.index[v1.id == 'edu_s1_3']).max():.0%} of the columns and {v1.err_loop_um_final.median() / 1000:.1f} mm of loops (median). "
            "The DAPI tissue mask takes in the pia and meninges, and the network calls them ML, so the line ran on a rim of &ldquo;ML&rdquo; outside the EGL, and "
            "inside fused fissures the pia between the two EGLs became ML too, which put the cuts in the wrong place. ML that lies outside the EGL (no straight "
            "line from it reaches IGL or white matter before EGL or background) is now taken out: "
            f"{meninges.min():.2f}–{meninges.max():.2f} mm² per section, 21–33% of the network's ML in 11 sections (3% in s1_3). Inside a fused fissure that "
            "opens the pia line, which then becomes the fissure cut. The layer areas on the EdU layers page counted this rim as ML; they now use the same trim.")
    out += [
        f"<b>EdU+ nuclei by depth</b> (the chart below). Every section shows the same two bands: the inner half of the EGL and the top of the IGL, "
        f"with few in the upper ML just under the EGL and a rise through the ML toward the IGL. Of the EdU+ nuclei on the strips, {rng(share['egl_outer'])}% are in the outer half of the EGL, "
        f"{rng(share['egl_inner'])}% in the inner half, {rng(share['ml'])}% in the ML, {rng(share['igl'])}% in the IGL and {rng(share['below'])}% below it. "
        "That is the pattern of cells labelled while dividing in the outer EGL that have since left it and are migrating inward, so the pulse was "
        "probably given a day or more before fixation (please confirm the timing).",
        f"<b>Layer thickness on the strips</b> (each column's own EGL bottom and IGL line, median per section): the four position-3 sections have a thicker "
        f"ML than all eight others ({mlr(pos3, 'ml_um')} vs {mlr(oth, 'ml_um')} µm) and a slightly thicker IGL ({mlr(pos3, 'igl_um')} vs {mlr(oth, 'igl_um')} µm); "
        f"the EGL is the same ({mlr(list(prof.values()), 'egl_um')} µm). They also have the most EdU+ nuclei per mm of line "
        f"({min(q['n'] / q['mm_line'] for q in pos3):.0f}–{max(q['n'] / q['mm_line'] for q in pos3):.0f} vs {min(q['n'] / q['mm_line'] for q in oth):.0f}–"
        f"{max(q['n'] / q['mm_line'] for q in oth):.0f}). Position 3 is the one WT animal and the eight other sections come from three Ezh2 cKO animals (positions 2, 4, 5): the lab notebook says the block was cut from the EdU-labelled animals 1&ndash;5, with the same position map as the p27 slides, and the H3K27me3 slides agree for every position (granule-layer H3K27me3 per DAPI is lower in all four cKO animals than in the WT; one H3K27me3 section per animal). So this is one WT animal against three cKO animals.",
        f"<b>Limits.</b> The layers are the network's, from {'DAPI and p27' if P27 else 'DAPI alone'}, not checked by hand, and not refined along the line (the IF and Allen pages ran a "
        "second model on the strips). Columns are 300 µm deep, so EdU+ nuclei deeper in the white matter and the deep nuclei are not on the strips "
        f"({100 - 100 * (fs.edu_on_strip / fs.edu_pos).max():.0f}–{100 - 100 * (fs.edu_on_strip / fs.edu_pos).min():.0f}% of them). EdU+ nuclei are peaks of "
        "the EdU page above each section's threshold, so tight clusters count low. The EdU was not used for the layers or the line.",
    ]
    return out


if __name__ == "__main__":
    main()
