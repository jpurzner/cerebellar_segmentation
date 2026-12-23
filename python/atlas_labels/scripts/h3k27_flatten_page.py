"""
Review page for the flattened H3K27me3 slides (h3k27_flatten.py), in the IF flattening page's layout
(flatten_template.html, as edu_flatten_page): a table of the five sections, then one at a time, the section with the walked
line beside the unrolled strips (DAPI + H3K27me3, DAPI, H3K27me3, NeuN; the network layers as see-through fills), and
Flag mode (answers in the page database, collection h3k27_flatten_v1). Also H3K27me3 per nucleus by depth on the strips,
WT against cKO (profile.json).

    H3_LAYERS=best python3 scripts/h3k27_flatten_page.py   # per section the layer set with less error -> outputs/h3k27_flatten/best/page/
"""
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image
from scipy import ndimage as ndi

sys.path.insert(0, str(Path(__file__).parent))
import h3k27_flatten as HF  # noqa: E402  (first: points edu_flatten at the H3K27me3 inputs)
import edu_flatten_page as EP  # noqa: E402
import h3k27_layers as HL  # noqa: E402

PAGE = HF.OUT / "page"
SUB = EP.SUB
COLLECTION = "h3k27_flatten_v1" if HF.SOURCE == "best" else f"h3k27_flatten_{HF.SOURCE}_v1"
UP = EP.UP
G = HF.GRID
STEP = HF.STEP
H3_RGB = EP.EDU_RGB                         # H3K27me3 green in the merge, as EdU on the EdU page


def strip_images(Z, img, short):
    valid, ok = Z["valid"], Z["ok"]
    m = valid & ok[:, None]
    d, dr = EP.norm(Z["S_dapi"].astype(np.float32), m, 1, 99.5)
    e, er = EP.norm(Z["S_h3"].astype(np.float32), m, 1, 99.7)
    q, _ = EP.norm(Z["S_neun"].astype(np.float32), m, 1, 99.7)
    files = {}
    grey = lambda a: (a[..., None] * 255).repeat(3, -1).astype(np.uint8)
    for k, a in (("merge", EP.merge(d, e)), ("dapi", grey(d)), ("h3", grey(e)), ("neun", grey(q))):
        a[~valid] = 0
        Image.fromarray(a.transpose(1, 0, 2)).save(img / f"{short}_{k}.jpg", quality=82, optimize=True)
        files[k] = f"{SUB}/{short}_{k}.jpg"
    return files, dr, er


def overview_base(id_, shape, dr, er):
    """the section at 2 um per pixel, DAPI blue + H3K27me3 green as on the strips."""
    raw = HL.load(HF.meta(id_))
    H, W = shape[0] * UP, shape[1] * UP
    out = []
    for p in (2, 0):
        a = ndi.gaussian_filter(raw[p].astype(np.float32), 1.0 / HL.PX)
        out.append(ndi.zoom(a, (H / a.shape[0], W / a.shape[1]), order=1)[:H, :W])
    D, E = out
    d = np.clip((D - dr[0]) / max(dr[1] - dr[0], 1e-6), 0, 1)
    e = np.clip((E - er[0]) / max(er[1] - er[0], 1e-6), 0, 1)
    return EP.merge(d, e)


# edu_flatten_page.build draws the overview and strips through these
EP.strip_images = strip_images
EP.overview_base = overview_base
EP.PAGE = PAGE


def main():
    (PAGE / SUB).mkdir(parents=True, exist_ok=True)
    fs = pd.read_csv(HF.OUT / "summary.csv").sort_values("pos")
    raw = json.loads((HF.OUT / "profile.json").read_text())
    # the measure shown first: H3K27me3/DAPI on nuclei with no pixel at the camera's maximum (DAPI is clipped on 14-91 %
    # of the EGL nuclei; h3k27_flatten.renuclei); every nucleus and H3K27me3 alone are the page's other measures
    prof = {k: dict(p["unclipped"], pos=p["pos"], genotype=p["genotype"]) for k, p in raw.items()}
    secs = []
    for r in fs.itertuples():
        row = dict(group=f"position {r.pos} · {r.genotype}", length_um=int(r.length_mm * 1000),
                   covered_frac=round(float(np.load(HF.OUT / f"{r.id}.npz")["ok"].mean()), 3), midline_um2=0,
                   extra=dict(err=f"{r.err_um_final / 1000:.2f} mm", geno=r.genotype, layers="DAPI + NeuN" if r.layers == "neun" else "DAPI",
                              egl=f"{fx(prof[r.id]['layers']['egl_outer']['med'])} / {fx(prof[r.id]['layers']['egl_inner']['med'])}"))
        s, _ = EP.build(r.id, row)
        s["short"] = r.id.replace("h3_", "")
        secs.append(s)
        print("built", r.id, flush=True)
    write_page(secs, raw, prof, fs)


PROFILE_CARD = """<style>
:root { --wt: #1d5b86; --ko: #c2571a; }
@media (prefers-color-scheme: dark) { :root:not([data-theme="light"]) { --wt: #82b8e2; --ko: #f0a060; } }
:root[data-theme="dark"] { --wt: #82b8e2; --ko: #f0a060; }
</style>
<section class="card" id="profile">
  <div class="bar"><h2 style="margin-right:auto">H3K27me3 per nucleus by depth on the strips</h2>
    <span class="ctl">Show <span class="seg" role="group" aria-label="Measure" id="pmeas"></span></span>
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
  const col = (s) => s.genotype === "WT" ? "var(--wt)" : "var(--ko)";
  const st = { scale: "u", meas: "unclipped" };
  const D = (s) => s.m[st.meas];
  const seg = (id, opts, key) => {
    const g = $p(id);
    for (const [v, t] of opts) {
      const b = document.createElement("button"); b.type = "button"; b.dataset.v = v; b.textContent = t; b.setAttribute("aria-pressed", String(v === st[key]));
      b.addEventListener("click", () => { st[key] = v; g.querySelectorAll("button").forEach((x) => x.setAttribute("aria-pressed", String(x.dataset.v === v))); draw(); });
      g.appendChild(b);
    }
  };
  seg("pmeas", [["unclipped", "H3K27me3/DAPI"], ["all", "H3K27me3/DAPI, every nucleus"], ["h3_alone", "H3K27me3 alone"]], "meas");
  seg("pscale", [["u", "Relative to the layers"], ["d", "Microns below the surface"]], "scale");
  const host = $p("pchart");
  const tip = document.createElement("div");
  tip.style.cssText = "position:absolute;pointer-events:none;background:var(--surface);border:1px solid var(--line);border-radius:4px;padding:6px 8px;font:12px var(--mono);color:var(--fg);display:none;white-space:nowrap;box-shadow:0 2px 8px rgba(0,0,0,.15)";
  const fmt = (v) => v == null ? "–" : Math.exp(v).toFixed(2) + "×";
  function draw() {
    host.textContent = ""; host.appendChild(tip);
    const rel = st.scale === "u";
    const xs = rel ? P.bins_u : P.bins_d, key = "med_" + (rel ? "u" : "d"), bw = rel ? 0.1 : 10;
    const W = Math.max(320, host.clientWidth || 900), H = 320, m = { l: 56, r: 96, t: 26, b: 40 };
    const svg = mk("svg", { width: W, height: H, viewBox: `0 0 ${W} ${H}`, role: "img", "aria-label": "H3K27me3 per nucleus by depth, each section" }, host);
    const x0 = xs[0] - bw / 2, x1 = xs[xs.length - 1] + bw / 2;
    const y0 = Math.log(0.177), y1 = Math.log(2.6);
    const X = (v) => m.l + (v - x0) / (x1 - x0) * (W - m.l - m.r), Y = (v) => H - m.b - (v - y0) / (y1 - y0) * (H - m.t - m.b);
    if (rel) {
      const bands = [[0, 1, "EGL", "rgba(255,200,0,0.16)"], [1, 2, "ML", "rgba(40,110,255,0.10)"], [2, 3, "IGL", "rgba(0,190,160,0.14)"], [3, 4, "below the IGL (100 µm)", "rgba(240,100,20,0.10)"]];
      for (const [a, b, t, c] of bands) {
        mk("rect", { x: X(a), y: m.t, width: X(b) - X(a), height: H - m.t - m.b, fill: c }, svg);
        const tx = mk("text", { x: (X(a) + X(b)) / 2, y: m.t - 8, "text-anchor": "middle", fill: "var(--fg2)", "font-size": 12, "font-family": "var(--text)" }, svg); tx.textContent = t;
      }
      mk("line", { x1: X(0.5), x2: X(0.5), y1: m.t, y2: H - m.b, stroke: "var(--muted)", "stroke-dasharray": "3 3", "stroke-width": 1 }, svg);
      const tx = mk("text", { x: X(0.5) + 4, y: H - m.b - 6, fill: "var(--muted)", "font-size": 11, "font-family": "var(--mono)" }, svg); tx.textContent = "outer | inner";
    }
    for (const [f, lab] of [[0.25, "¼"], [0.5, "½"], [1, "1"], [2, "2"]]) {
      const v = Math.log(f);
      mk("line", { x1: m.l, x2: W - m.r, y1: Y(v), y2: Y(v), stroke: f === 1 ? "var(--fg2)" : "var(--line)", "stroke-width": 1 }, svg);
      const t = mk("text", { x: m.l - 6, y: Y(v) + 4, "text-anchor": "end", fill: "var(--muted)", "font-size": 11, "font-family": "var(--mono)" }, svg);
      t.textContent = lab;
    }
    {
      mk("line", { x1: m.l, x2: W - m.r, y1: Y(Math.log(0.5)), y2: Y(Math.log(0.5)), stroke: "var(--muted)", "stroke-dasharray": "2 4", "stroke-width": 1 }, svg);
      const lx = rel ? X(1.05) : X(52);                       // in the ML, where the lines are above both
      const t = mk("text", { x: lx, y: Y(Math.log(0.5)) - 4, fill: "var(--muted)", "font-size": 11, "font-family": "var(--text)" }, svg); t.textContent = "half the white-matter level";
      const t0 = mk("text", { x: lx, y: Y(0) + 14, fill: "var(--muted)", "font-size": 11, "font-family": "var(--text)" }, svg); t0.textContent = "white-matter level";
    }
    const xt = rel ? [0, 1, 2, 3, 4] : [0, 50, 100, 150, 200, 250, 300];
    for (const v of xt) { const t = mk("text", { x: X(v), y: H - m.b + 16, "text-anchor": "middle", fill: "var(--muted)", "font-size": 11, "font-family": "var(--mono)" }, svg); t.textContent = v; }
    const xl = mk("text", { x: (m.l + W - m.r) / 2, y: H - 6, "text-anchor": "middle", fill: "var(--fg2)", "font-size": 12, "font-family": "var(--text)" }, svg);
    xl.textContent = rel ? "depth: 0 = surface, 1 = EGL bottom, 2 = IGL top, 3 = IGL bottom (each column's own)" : "depth below the line (µm)";
    const yl = mk("text", { x: 14, y: (m.t + H - m.b) / 2, "text-anchor": "middle", fill: "var(--fg2)", "font-size": 12, "font-family": "var(--text)", transform: `rotate(-90 14 ${(m.t + H - m.b) / 2})` }, svg);
    yl.textContent = st.meas === "h3_alone" ? "H3K27me3, × white matter" : "H3K27me3/DAPI, × white matter";
    const path = (v) => { let d = "", pen = false; v.forEach((y, i) => { if (y == null) { pen = false; return; } d += (pen ? "L" : "M") + X(xs[i]).toFixed(1) + "," + Y(Math.max(y0, Math.min(y1, y))).toFixed(1); pen = true; }); return d; };
    const order = S.slice().sort((a, b) => (a.genotype === "WT") - (b.genotype === "WT"));
    const ends = [];
    for (const s of order) {
      mk("path", { d: path(D(s)[key]), fill: "none", stroke: col(s), "stroke-width": s.genotype === "WT" ? 2.5 : 1.8, "stroke-linejoin": "round", "stroke-opacity": s.genotype === "WT" ? 1 : 0.85 }, svg);
      let j = D(s)[key].length - 1; while (j > 0 && D(s)[key][j] == null) j--;
      ends.push({ s, y: Y(Math.max(y0, Math.min(y1, D(s)[key][j]))) });
    }
    ends.sort((a, b) => a.y - b.y);
    for (let i = 1; i < ends.length; i++) if (ends[i].y - ends[i - 1].y < 13) ends[i].y = ends[i - 1].y + 13;
    for (const e of ends) { const t = mk("text", { x: W - m.r + 6, y: e.y + 4, fill: "var(--fg2)", "font-size": 11.5, "font-family": "var(--text)" }, svg); t.textContent = `pos ${e.s.pos} ${e.s.genotype}`; }
    const lg = mk("g", {}, svg);
    [["var(--wt)", "WT (position 3)", 2.5], ["var(--ko)", "Ezh2 cKO (positions 1, 2, 4, 5)", 1.8]].forEach(([c, t, w], i) => {
      mk("line", { x1: m.l + 10, x2: m.l + 30, y1: m.t + 12 + 18 * i, y2: m.t + 12 + 18 * i, stroke: c, "stroke-width": w }, lg);
      const tt = mk("text", { x: m.l + 36, y: m.t + 16 + 18 * i, fill: "var(--fg2)", "font-size": 12, "font-family": "var(--text)" }, lg); tt.textContent = t;
    });
    const cross = mk("line", { y1: m.t, y2: H - m.b, stroke: "var(--fg2)", "stroke-width": 1, visibility: "hidden" }, svg);
    const hit = mk("rect", { x: m.l, y: m.t, width: W - m.l - m.r, height: H - m.t - m.b, fill: "transparent" }, svg);
    hit.addEventListener("mousemove", (e) => {
      const r = svg.getBoundingClientRect(), px = e.clientX - r.left;
      const v = x0 + (px - m.l) / (W - m.l - m.r) * (x1 - x0);
      const i = Math.max(0, Math.min(xs.length - 1, Math.round((v - xs[0]) / bw)));
      cross.setAttribute("x1", X(xs[i])); cross.setAttribute("x2", X(xs[i])); cross.setAttribute("visibility", "visible");
      const lo = xs[i] - bw / 2, hi = xs[i] + bw / 2;
      tip.innerHTML = (rel ? `depth ${lo.toFixed(1)}–${hi.toFixed(1)}` : `${lo.toFixed(0)}–${hi.toFixed(0)} µm`) + "<br>" +
        S.slice().sort((a, b) => a.pos - b.pos).map((s) => `pos ${s.pos} ${s.genotype}: <b>${fmt(D(s)[key][i])}</b> <span style="color:var(--muted)">(${D(s)[(rel ? "n_u" : "n_d")][i]} nuclei)</span>`).join("<br>");
      tip.style.display = "block";
      const tx = X(xs[i]) + 12, tw = tip.offsetWidth;
      tip.style.left = (tx + tw > W ? X(xs[i]) - tw - 12 : tx) + "px"; tip.style.top = (m.t + 6) + "px";
    });
    hit.addEventListener("mouseleave", () => { cross.setAttribute("visibility", "hidden"); tip.style.display = "none"; });
    table();
  }
  const T = $p("ptab"), K = [["egl_outer", "Outer EGL"], ["egl_inner", "Inner EGL"], ["ml", "ML"], ["igl", "IGL"], ["below", "Below the IGL"]];
  function table() {
    let hh = "<thead><tr><th>Section</th><th>Genotype</th><th>Nuclei on the strip</th>" + K.map((k) => `<th>${k[1]}</th>`).join("") + "<th>EGL DAPI clipped</th><th>EGL</th><th>ML</th><th>IGL</th></tr></thead><tbody>";
    for (const s of S.slice().sort((a, b) => a.pos - b.pos)) {
      hh += `<tr><td>position ${s.pos}</td><td>${s.genotype}</td><td class="num">${D(s).n}</td>` + K.map((k) => `<td class="num">${fmt(D(s).layers[k[0]].med)}</td>`).join("") +
        `<td class="num">${Math.round(100 * s.clipped_egl)}%</td><td class="num">${Math.round(s.egl_um)} µm</td><td class="num">${Math.round(s.ml_um)} µm</td><td class="num">${Math.round(s.igl_um)} µm</td></tr>`;
    }
    T.innerHTML = hh + "</tbody>";
    T.querySelectorAll("tbody tr").forEach((tr) => { tr.style.cursor = "default"; });
  }
  draw(); window.addEventListener("resize", draw);
  $p("pnote").innerHTML = P.note;
})();
</script>"""

PROFILE_NOTE = ("Each DAPI nucleus found (the DAPI maxima) placed on its strip column (the nearest column point within 4 µm), on columns off the cut surface with EGL "
                "at the top and an IGL line fitted under them. Per nucleus: the mean in a 2.5 µm disk minus a floor; H3K27me3/DAPI divided by the median "
                "of the section's white-matter nuclei (1× = as much per DAPI as white matter). <b>H3K27me3/DAPI</b> leaves out nuclei with a DAPI or "
                "H3K27me3 pixel at the camera's maximum (4095): DAPI is clipped in many EGL nuclei (the table's last columns), which makes the ratio read high. "
                "<b>Every nucleus</b> keeps them; <b>H3K27me3 alone</b> uses no DAPI (against the white-matter nuclei's H3K27me3). "
                "&ldquo;Relative to the layers&rdquo; uses each column's own EGL bottom and IGL top and bottom, so folia of different thickness line up. "
                "Bins with fewer than 30 nuclei are left out. H3K27me3 was not used for the layers or the line.")


def write_page(secs, raw, prof, fs):
    clip = {r.id: clipped_egl(r.id) for r in fs.itertuples()}
    S = []
    for id_, p in sorted(raw.items(), key=lambda kv: kv[1]["pos"]):
        base_ = {k: v for k, v in p.items() if k not in ("unclipped", "h3_alone", "pos", "genotype")}
        S.append(dict(short=id_.replace("h3_", ""), pos=p["pos"], genotype=p["genotype"], egl_um=p["egl_um"], ml_um=p["ml_um"], igl_um=p["igl_um"],
                      clipped_egl=clip[id_], m=dict(unclipped=p["unclipped"], all=base_, h3_alone=p["h3_alone"])))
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
    data = dict(collection=COLLECTION, sections=secs, labsets=EP.LABSETS, main=EP.MAIN,
                stains=[["merge", "DAPI + H3K27me3"], ["dapi", "DAPI"], ["h3", "H3K27me3"], ["neun", "NeuN"]], lab_colors=EP.LAB_COLORS,
                edge_code=4, region_bars=True, shape_bars=False, flag_overview=True, flag_overview_um=40, turn_band=True, turn_band_px=56,
                verdicts=[["right", "Flattening looks right"], ["places", "Right, with problems in places"], ["wrong", "Flattening is wrong"]],
                extra_cols=[["Genotype", "geno"], ["Layers", "layers"], ["Error left", "err"], ["H3K27me3/DAPI outer / inner EGL", "egl"]],
                title="Flattened H3K27me3 slides", findings=findings(fs, prof, raw, clip), legend_html=legend, profile=profile,
                lede=("The five H3K27me3 sections (one per animal; position 3 WT, the others Ezh2 cKO), unrolled along the outer face of the EGL "
                      "as the EdU sections were. The layers are the corpus network's, from DAPI + NeuN or DAPI alone, whichever flattened with less "
                      "error (the Layers column), with the pia rim taken out; the fissure cuts are found in them. Columns run inward from the line, so the layers should "
                      "come out as horizontal bands, and H3K27me3 can be read per nucleus by depth."),
                table_note=("Numbers over the line off the cut surface, from the network layers as walked. &ldquo;Error left&rdquo;: the repair loop's "
                            "error signs still on the strip (loops in the EGL, EGL far too deep, ML abnormal, columns that never reach the IGL, extra "
                            "pieces of line). &ldquo;H3K27me3/DAPI outer / inner EGL&rdquo;: median per nucleus in the outer and inner half of the EGL on "
                            "the strip, against the section's white matter (nuclei with clipped pixels left out). Click a row to open it."),
                over_note=("DAPI blue, H3K27me3 green; the network layers as see-through colour (Labels); magenta: the fissure cuts the line follows. "
                           "The line is cyan where it has EGL under it, grey on the cut surface; numbers are millimetres along it, from the start. "
                           "Hover a strip to see that column here; click here to jump the strips to that spot. In Flag mode a click here flags the "
                           "nearest column point."),
                strip_note=("Each band is a stretch of the line, left to right, with the surface at the top and depth going down (1 pixel = 2 µm at "
                            "zoom 1, 300 µm deep). DAPI blue, H3K27me3 green. Above it: how fast the column turns as it sweeps along (up = outward "
                            "round a tip, down = into a cut); bars along its bottom are the errors left. In Flag mode, click a spot that is wrong; "
                            "click it again to remove it."))
    page = EP.TEMPLATE.read_text().replace("__DATA__", json.dumps(data, separators=(",", ":")))
    page = page.replace("<title>Flattened Cerebellum</title>", '<meta charset="utf-8">\n<title>Flattened H3K27me3 Slides</title>', 1)
    anchor = '<section class="card">\n  <h2>Every section</h2>'
    assert anchor in page
    page = page.replace(anchor, PROFILE_CARD + anchor, 1)
    page = page.replace("</script>", "</script>\n" + PROFILE_JS, 1) if page.count("</script>") == 1 else page + PROFILE_JS
    (PAGE / "index.html").write_text(page)
    tot = sum(f.stat().st_size for f in PAGE.rglob("*") if f.is_file())
    print(f"page: {len(list(PAGE.rglob('*')))} files, {tot / 1e6:.1f} MB")


def findings(fs, prof, raw, clip):
    base = HF.ROOT / "outputs/h3k27_flatten"
    a = pd.read_csv(base / "neun/summary.csv").set_index("id").loc[fs.id]
    b = pd.read_csv(base / "dapi/summary.csv").set_index("id").loc[fs.id]
    pa = {k: p["unclipped"] for k, p in json.loads((base / "neun/profile.json").read_text()).items()}
    pb = {k: p["unclipped"] for k, p in json.loads((base / "dapi/profile.json").read_text()).items()}
    rg = lambda v, k=2, sgn=False: (lambda lo, hi: lo if lo == hi else f"{lo} to {hi}" if sgn else f"{lo}–{hi}")(*(fmt(x, k, sgn) for x in (min(v), max(v))))
    pc = lambda v: f"{100 * min(v):.0f}–{100 * max(v):.0f}%"
    P = {r.id: prof[r.id] for r in fs.itertuples()}
    wt = [p for p in P.values() if p["genotype"] == "WT"]
    ko = [p for p in P.values() if p["genotype"] == "cKO"]
    w = wt[0]["layers"]
    med = lambda ps, k: [p["layers"][k]["med"] for p in ps]
    A_ = {k: p for k, p in raw.items()}
    wa = A_["h3_pos3"]["layers"]
    koa = [p for p in A_.values() if p["genotype"] == "cKO"]
    H_ = {k: dict(p["h3_alone"], genotype=p["genotype"]) for k, p in raw.items()}
    wh = H_["h3_pos3"]["layers"]
    koh = [p for p in H_.values() if p["genotype"] == "cKO"]
    fxv = lambda v: float(np.exp(v))
    rgx = lambda v: f"{min(map(fxv, v)):.2f}–{max(map(fxv, v)):.2f}×"
    rg_pct = lambda v: f"{100 * min(v):.0f}–{100 * max(v):.0f}%"
    dall = max(abs(fxv(raw[i]["layers"][b]["med"]) - fxv(prof[i]["layers"][b]["med"])) for i in fs.id for b in ("egl_outer", "egl_inner", "igl"))
    dmax = max(abs(pa[i]["layers"][k]["med"] - pb[i]["layers"][k]["med"]) for i in fs.id for k in ("egl_outer", "egl_inner", "ml", "igl"))
    nsrc = {s_: [int(r.pos) for r in fs.itertuples() if r.layers == s_] for s_ in ("neun", "dapi")}
    lay = lambda s_: "DAPI + NeuN" if s_ == "neun" else "DAPI alone"
    th = lambda ps, k: rg([p[k] for p in ps], 0)
    edu = pd.read_csv(HF.ROOT / "outputs/edu_flatten/summary.csv")
    out = [
        "<b>How to use it.</b> Pick a section in the table or the list above the viewer. On the left is the section with the walked line "
        "(cyan where it has EGL under it, grey on the cut surface; numbers are millimetres along it). On the right the line is unrolled into strips, "
        "surface at the top. <b>Stain</b> switches DAPI + H3K27me3, DAPI, H3K27me3 or NeuN; <b>Labels</b> turns the network layers on or off. "
        "To mark a problem, choose <b>Flag a spot</b> and click it on a strip or on the section; give each section a verdict and a note.",
        f"<b>It works.</b> All {len(fs)} sections unroll as one loop of line ({fs.length_mm.min():.1f}–{fs.length_mm.max():.1f} mm), in steps of at most "
        f"{fs.max_step_um.max():.0f} µm, with no hops over a cut and no closed slits. EGL is at the top of {pc(fs.egl_continuous)} of the columns off the "
        f"cut surface and IGL is present along {pc(fs.igl_present)} of the line. Error signs left: {rg(fs.err_um_final / 1000)} mm of line per section "
        f"(median {fs.err_um_final.median() / 1000:.2f} mm; the EdU slides: {rg(edu.err_um_final / 1000)} mm, median {edu.err_um_final.median() / 1000:.2f}). "
        f"Position 5 has the most: {fs.set_index('id').loc['h3_pos5', 'err_ml_um_final'] / 1000:.2f} mm where the ML is far thicker than around it or missing.",
        f"<b>Which layers.</b> Each section was flattened twice, on the layers from DAPI + NeuN and from DAPI alone. Neither is better on every section: "
        f"error left (median) {a.err_um_final.median() / 1000:.2f} mm with NeuN, {b.err_um_final.median() / 1000:.2f} mm without. With NeuN it was lower on "
        f"{int((a.err_um_final < b.err_um_final).sum())} of {len(fs)}; on position 4 it was {a.loc['h3_pos4', 'err_um_final'] / 1000:.2f} mm against "
        f"{b.loc['h3_pos4', 'err_um_final'] / 1000:.2f} (columns that end before the IGL, and loops). Each section is shown with the set that left less error "
        f"({lay('neun')}: positions {', '.join(map(str, nsrc['neun']))}; {lay('dapi')}: {', '.join(map(str, nsrc['dapi']))}; the choice uses only the line, "
        f"not H3K27me3). The H3K27me3 numbers on the strips differ by at most {dmax:.2f} between the two sets.",
        f"<b>H3K27me3 by depth</b> (the chart below; H3K27me3/DAPI per nucleus against the section's white matter). In the WT (position 3) "
        f"H3K27me3/DAPI rises from the outer to the inner half of the EGL ({fx(w['egl_outer']['med'])} → {fx(w['egl_inner']['med'])} of the white-matter "
        f"level) and is at the white-matter level in the IGL ({fx(w['igl']['med'])}). In all four cKO animals the whole depth of the EGL is lower: outer "
        f"half {rgx(med(ko, 'egl_outer'))}, inner half {rgx(med(ko, 'egl_inner'))}, with little or no rise between them, so the gap to the WT is at least as "
        f"large in the inner half as in the outer. The IGL is lower too ({rgx(med(ko, 'igl'))} against {fx(w['igl']['med'])}), most in positions 4 and 5. "
        f"The ML varies between animals ({rgx(med(ko, 'ml'))}, WT {fx(w['ml']['med'])}); it holds migrating granule cells, interneurons and Bergmann glia.",
        f"<b>Clipped DAPI.</b> DAPI is at the camera's maximum (4095) in part of the nucleus for {rg_pct([clip[i] for i in fs.id])} of the EGL nuclei "
        f"(WT {100 * clip['h3_pos3']:.0f}%; positions 4 and 5 {100 * clip['h3_pos4']:.0f}% and {100 * clip['h3_pos5']:.0f}%), which makes H3K27me3/DAPI read "
        "high. The numbers above leave those nuclei out. With every nucleus (the first version of this page) the EGL and IGL numbers differ from these by "
        f"at most {dall:.2f}× (outer EGL: WT {fx(wa['egl_outer']['med'])}, cKO {rgx(med(koa, 'egl_outer'))}). H3K27me3 alone, with no DAPI, gives the same direction: "
        f"outer EGL {fx(wh['egl_outer']['med'])} of the white-matter level in the WT against {rgx(med(koh, 'egl_outer'))} in the cKO, IGL "
        f"{fx(wh['igl']['med'])} against {rgx(med(koh, 'igl'))}. The share of nuclei under a quarter of the white-matter level, given on the first version, "
        f"depends on the measure (cKO outer EGL {rg_pct([p['layers']['egl_outer']['low'] for p in koa])} with every nucleus, "
        f"{rg_pct([p['layers']['egl_outer']['low'] for p in koh])} with H3K27me3 alone) and is no longer shown.",
        f"<b>Layer thickness on the strips</b> (median per section): EGL {th(wt + ko, 'egl_um')} µm in all five; ML {th(wt, 'ml_um')} µm in the WT and "
        f"{th(ko, 'ml_um')} µm in the cKO; IGL {th(wt, 'igl_um')} µm and {th(ko, 'igl_um')} µm. The same direction as on the EdU slides (thicker ML and IGL in "
        "the WT), here from different sections of the same animals.",
        "<b>Limits.</b> One section per animal and one WT animal. The layers are the network's, not checked by hand. H3K27me3 is measured against each "
        "section's own white matter, which assumes white-matter nuclei keep their H3K27me3 in the cKO. The nuclei are DAPI maxima, about "
        f"{min(r.nuclei_on_strip for r in fs.itertuples()) / 1000:.0f}–{max(r.nuclei_on_strip for r in fs.itertuples()) / 1000:.0f} thousand per strip, fewer than "
        "the nuclei in the dense EGL and IGL; a detection two to three times denser moved the layer medians by 0.07 or less. Columns are 300 µm deep. "
        "H3K27me3 was not used for the layers or the line.",
    ]
    return out


def fmt(v, k=2, sgn=True):
    if v is None:
        return "–"
    t = f"{abs(v):.{k}f}"
    if not sgn:
        return f"{v:.{k}f}"
    return t if float(t) == 0 else ("+" if v > 0 else "−") + t


def fx(v):
    """a log value as a multiple of the white-matter level."""
    return "–" if v is None else f"{np.exp(v):.2f}×"


def clipped_egl(id_):
    """share of the EGL nuclei on the strip's usable columns with a DAPI pixel at the camera's maximum."""
    Z = np.load(HF.OUT / f"{id_}.npz")
    eb, ft, fb, good = HF.depth(Z)
    pk = Z["pk"]
    use = good[pk[:, 0]] & Z["pk_good"]
    i, k = pk[use, 0], pk[use, 1]
    d, u = HF.rel_depth(k, eb[i], ft[i], fb[i])
    return round(float(Z["pk_satd"][use][u < 1].mean()), 3)


if __name__ == "__main__":
    main()
