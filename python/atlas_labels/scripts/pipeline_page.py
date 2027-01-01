"""
Summary images of the automated pipeline (cerebellum_pipeline.py), 2026-12-11; the user: "can you show me the summary
images for the segmentation".

Page: every section at a glance (the pipeline's layers over DAPI), then one section at a time: layer fills (pipeline,
or the curated labels for the 19 curated sections; meninges taken out in magenta) over DAPI / NeuN / p27 (the network's
input channels), the flattened strip with its layers, and the numbers; a table of all sections.
2026-12-21: the EGL is shown as outer (p27-) and inner (p27+) EGL (scripts/egl_split.py), in the section fills and in the
strip, with a second strip view of the p27 stain and the boundaries; tissue taken out is grey (magenta is the inner EGL).

    python3 scripts/pipeline_page.py      # -> outputs/pipeline/page/ (index.html, img/)
"""
import json
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from PIL import Image

sys.path.insert(0, str(Path(__file__).parent))
import cerebellum_pipeline as CP  # noqa: E402
import edu_flatten as EF  # noqa: E402
import seg_report as SR  # noqa: E402
import seg_edu_report as SER  # noqa: E402

ROOT = CP.ROOT
PAGE = CP.OUT / "page"
IMG = PAGE / "img"
STYLE_FROM = ROOT / "outputs/seg/edu/page/index.html"
FILL = {2: SR.COL[1], 3: SR.COL[2], 4: SR.COL[3], 5: SR.COL[4]}       # strip codes (IF) -> layer colours
IEGL_RGB = (199, 36, 177)                                            # inner EGL (#c724b1, as Figure 3)
RIM_RGB = (138, 143, 152)                                            # taken out (grey)


def layers7_png(g7, removed, path):
    """layer fills from egl_split's grid (2 outer EGL, 6 inner EGL, 3 ML, 4 IGL, 5 WM), taken-out tissue grey."""
    a = np.zeros(g7.shape + (4,), np.uint8)
    for code, col in ((2, SR.COL[1]), (6, IEGL_RGB), (3, SR.COL[2]), (4, SR.COL[3]), (5, SR.COL[4])):
        m = g7 == code
        a[m, :3] = col
        a[m, 3] = 255
    a[removed, :3] = RIM_RGB
    a[removed, 3] = 255
    return SR.save(Image.fromarray(a, "RGBA"), path)


def surface_png(g, Q, piece, path, V=None, mid=None):
    """lines at twice the page's image size: the edge of the labelled tissue and the surface the section is unrolled along
    (white; it runs between two folia at fissure cuts). 2026-12-22. v2 (the same day, surface_labels / egl_split v5): the
    edge by its label, pia cyan (with the fissure cuts between fused folia), cut surface orange, torn EGL red, pockets at
    the EGL / ML border grey; the damage (torn EGL and 12 um around it) as a red see-through fill. V = egl_split npz."""
    from PIL import ImageDraw
    from scipy import ndimage as ndi
    W, H = int(g.shape[1] / SR.DOWN) * 2, int(g.shape[0] / SR.DOWN) * 2
    f = W / g.shape[1], H / g.shape[0]
    up = lambda m: np.asarray(Image.fromarray(m.astype(np.uint8)).resize((W, H), Image.NEAREST))
    a = np.zeros((H, W, 4), np.uint8)
    if V is None:
        t = up(g > 0) > 0
        a[t & ~ndi.binary_erosion(t, np.ones((3, 3)))] = (0, 229, 255, 255)
    else:
        dm = fit(V["damage"], g.shape)
        a[up(dm) > 0] = (255, 59, 48, 110)
        e = up(fit(V["edge"], g.shape))
        if mid is not None:
            e = np.where(up(fit(mid, g.shape) & (g > 0) & ~dm) > 0, 1, e)
        for code, col in ((1, (0, 229, 255, 255)), (2, (255, 140, 0, 255)), (3, (255, 59, 48, 255)), (4, (176, 176, 176, 255))):
            a[e == code] = col
    im = Image.fromarray(a, "RGBA")
    d = ImageDraw.Draw(im)
    P = np.stack([(Q[:, 1] + 0.5) * f[0], (Q[:, 0] + 0.5) * f[1]], 1)
    brk = np.r_[True, (np.hypot(*np.diff(Q, axis=0).T) > 3.5) | (np.diff(piece) != 0)]
    seg = np.cumsum(brk)
    for k in np.unique(seg):
        xy = [tuple(v) for v in P[seg == k]]
        if len(xy) > 1:
            d.line(xy, fill=(255, 255, 255, 255), width=1)
    im.save(path, optimize=True)
    return im.size


def to_net(g):
    """IF codes (2 EGL, 3 ML, 4 IGL, 5 WM) -> network classes 1-4."""
    return np.select([g == 2, g == 3, g == 4, g == 5], [1, 2, 3, 4], 0).astype(np.uint8)


def fit(a, shape):
    out = np.zeros(shape, a.dtype)
    h, w = min(a.shape[0], shape[0]), min(a.shape[1], shape[1])
    out[:h, :w] = a[:h, :w]
    return out


def thumb(id_, width=260, alpha=0.45):
    base = Image.open(IMG / f"{id_}_dapi.png").convert("RGBA")
    ov = Image.open(IMG / f"{id_}_layers.png").convert("RGBA")
    a = np.asarray(ov).astype(np.float32)
    a[..., 3] *= alpha
    bg = Image.new("RGBA", base.size, (13, 16, 21, 255))
    im = Image.alpha_composite(Image.alpha_composite(bg, base), Image.fromarray(a.astype(np.uint8), "RGBA")).convert("RGB")
    h = int(im.size[1] * width / im.size[0])
    im.resize((width, h), Image.LANCZOS).save(IMG / f"{id_}_thumb.jpg", quality=85, optimize=True)
    return [width, h]


def strip(id_, down=2, alpha=0.4):
    """the flattened strip: DAPI grey with the strip layers as see-through fills, surface at the top, 4 um per pixel."""
    import egl_split as ES
    Z = np.load(CP.OUT / f"{id_}.npz")
    L, valid = Z["L"], Z["valid"]
    C, has, _ = ES.geometry(Z)
    b = np.load(CP.OUT / "egl_split" / f"{id_}.npz")["b"]
    k = np.arange(L.shape[1])[None, :]
    inner = (L == 2) & (k >= b[:, None])
    for st, name in (("DAPI", "strip"), ("p27", "strip_p27")):
        D = Z[f"S_{st}"].astype(np.float32)
        m = valid & np.isfinite(D)
        lo, hi = np.percentile(D[m], [1, 99.5])
        d = np.clip((np.nan_to_num(D) - lo) / max(hi - lo, 1e-6), 0, 1)
        rgb = np.repeat(d[..., None] * 255, 3, -1)
        if st == "DAPI":                                   # layers as fills, the EGL as outer / inner
            for c, col in FILL.items():
                kk = (L == c) & valid & ~inner
                rgb[kk] = (1 - alpha) * rgb[kk] + alpha * np.array(col, np.float32)
            rgb[inner & valid] = (1 - alpha) * rgb[inner & valid] + alpha * np.array(IEGL_RGB, np.float32)
        else:                                              # p27 alone with the boundaries as lines
            rows = np.flatnonzero(has)
            for idx, col in ((C["lead"], SR.COL[1]), (C["eb"], SR.COL[1]), (b, (255, 80, 230))):
                j = np.clip(idx[rows], 0, L.shape[1] - 1)
                rgb[rows, j] = col
        rgb[~valid] = (13, 16, 21)
        rgb = rgb[::down, ::down].transpose(1, 0, 2)
        Image.fromarray(rgb.astype(np.uint8)).save(IMG / f"{id_}_{name}.jpg", quality=85, optimize=True)
    return list(rgb.shape[1::-1])


def build():
    IMG.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(CP.OUT / "sections.csv").set_index("section")
    la = pd.read_csv(CP.OUT / "label_agreement.csv").set_index("section")
    secs = []
    for s in CP.SECTIONS:
        id_ = s["id"]
        Zn = np.load(CP.NET / f"{id_}.npz")
        X, L = Zn["X"].astype(np.float32), Zn["L"]
        tissue = X[4] > 0.5
        g, tis, rm = EF.trim(L)
        net = to_net(g)
        removed = rm["outer_ml"] | rm["debris"] | rm["crumbs"] | rm.get("outside", np.zeros_like(tissue))
        size = SR.stain_png(X[0], tissue, IMG / f"{id_}_dapi.png")
        SR.stain_png(X[2], tissue, IMG / f"{id_}_neun.png")
        SR.stain_png(X[3], tissue, IMG / f"{id_}_p27.png")
        V = np.load(CP.OUT / "egl_split" / f"{id_}.npz")
        g7 = V["grid7"]
        layers7_png(fit(g7, net.shape), removed & (fit(V["edge"], net.shape) != 4), IMG / f"{id_}_layers.png")
        Zp = np.load(CP.OUT / f"{id_}.npz")
        surface_png(fit(Zp["grid_labels"], net.shape), Zp["Q"], Zp["piece"], IMG / f"{id_}_surface.png", V, Zp["mid"])
        if s["curated"]:
            Y = np.load(ROOT / f"outputs/seg/data/{id_}.npz")["Y"]
            Y = np.where(Y == 255, 0, Y).astype(np.uint8)
            SER.layers_rim_png(fit(Y, net.shape), np.zeros(net.shape, bool), IMG / f"{id_}_curated.png")
        tsize = thumb(id_)
        ssize = strip(id_)
        r = df.loc[id_]
        rec = dict(id=id_, genotype=s["genotype"], imaging=s["imaging"], mouse=s["animal"], curated=bool(s["curated"]),
                   network=r["network"], conf=float(r["conf"]), size=size, thumb=tsize, strip=ssize,
                   err_mm=round(float(r["err_um"]) / 1000, 2), igl_present=float(r["igl_present"]), counted=float(r["counted_frac"]),
                   line_mm=float(r["line_mm"]), rim_mm2=float(r["rim_mm2"]), outside_mm2=float(r.get("outside_mm2", 0) or 0),
                   err_cols=float(r.get("err_cols_frac", 0) or 0),
                   thick={**{k: float(r[f"{k}_thick_um"]) for k in ("EGL", "ML")}, "IGL": float(r["IGL_area_per_mm"]),
                          **{k: float(r[f"{k}_thick_tm_um"]) for k in ("oEGL", "iEGL")}},
                   area={k: float(r[f"{k}_area_mm2"]) for k in ("EGL", "ML", "IGL", "WM")})
        if s["curated"]:
            rec["agree"] = float(la.loc[id_, "agree"])
            rec["dice"] = {k: float(la.loc[id_, f"dice_{k}"]) for k in ("EGL", "ML", "IGL", "WM")}
        secs.append(rec)
        print("page", id_, flush=True)
    order = lambda r: (r["imaging"] != "20x", r["mouse"], r["id"])
    secs.sort(key=order)
    style = re.search(r"<style>.*?</style>", STYLE_FROM.read_text(), re.S).group(0)
    extra = """<style>
.sheet { display: grid; grid-template-columns: repeat(auto-fill, minmax(150px, 1fr)); gap: .6rem; }
.sheet button { background: var(--stage); border: 2px solid transparent; border-radius: 6px; padding: 4px; cursor: pointer; text-align: left; color: var(--fg); }
.sheet button[aria-pressed="true"] { border-color: var(--accent); }
.sheet img { display: block; width: 100%; height: auto; border-radius: 3px; }
.sheet .lab { font: 500 .78rem/1.3 var(--body); color: #e5e9ef; padding: .25rem .15rem 0; display: flex; justify-content: space-between; gap: .4rem; }
.sheet .lab span { font-family: var(--mono); color: #96a1af; }
.stripbox { background: var(--stage); border-radius: 6px; padding: .5rem; overflow-x: auto; }
.stripbox img { display: block; height: 150px; width: auto; max-width: none; image-rendering: auto; }
.grp { font: 600 .8rem/1.2 var(--body); color: var(--muted); text-transform: uppercase; letter-spacing: .04em; margin: .9rem 0 .4rem; }
</style>"""
    html = HEAD + style + extra + BODY.replace("__DATA__", json.dumps(dict(sections=secs), separators=(",", ":")))
    (PAGE / "index.html").write_text(html)
    tot = sum(f.stat().st_size for f in PAGE.rglob("*") if f.is_file())
    print(f"page: {len(list(PAGE.rglob('*')))} files, {tot / 1e6:.1f} MB")


HEAD = """<!DOCTYPE html>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>Pipeline Segmentation</title>
<meta name="claude:search" content="A gallery of cerebellar section segmentations from an automated image-analysis pipeline. Thumbnails of every section show layer colours over a nuclear stain; selecting one opens it larger with switchable stains, curated labels for comparison, a flattened strip and a table of layer measurements.">
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500&family=IBM+Plex+Sans+Condensed:wght@500;600&family=IBM+Plex+Sans:wght@400;500;600&display=swap">
"""

BODY = r"""
<div class="wrap">
  <header>
    <div class="eyebrow">Automated pipeline · 25 P7 sections · DAPI, NeuN, p27 · no hand edits</div>
    <h1>Segmentation by the automated pipeline</h1>
    <p>Each section went through the same steps: stitched image → network inputs on a 4 µm grid → U-Net layers (a section whose mouse was in the training set is segmented by the network that never saw that mouse) → meninges, debris and tissue outside the cerebellum removed (magenta) → unrolled along the outer face of the EGL → layers measured in columns at right angles to the surface. The 19 curated sections can be compared with their curated labels; the other six were never labelled.</p>
  </header>
  <section>
    <h2>All sections</h2>
    <p class="cap">Pipeline layers over DAPI. Click one to open it below.</p>
    <div id="sheet"></div>
  </section>
  <section>
    <h2 id="vtitle">Section</h2>
    <div class="figure">
      <div class="viewer">
        <div class="picker" id="picker"></div>
        <div style="display:grid;grid-template-columns:minmax(0,1fr);gap:.75rem;min-width:0">
          <div class="controls">
            <div class="seg" role="group" aria-label="Layers">
              <button id="v-layers" aria-pressed="true">Layers: pipeline</button>
              <button id="v-curated" aria-pressed="false">Layers: curated (EGL whole)</button>
              <button id="v-none" aria-pressed="false">No fill</button>
            </div>
            <div class="seg" role="group" aria-label="Lines">
              <button id="v-surf" aria-pressed="false">Pia, cut surface, damage</button>
            </div>
            <div class="seg" role="group" aria-label="Image">
              <button id="b-dapi" aria-pressed="true">DAPI</button>
              <button id="b-neun" aria-pressed="false">NeuN</button>
              <button id="b-p27" aria-pressed="false">p27</button>
            </div>
            <label class="chip" for="alpha">fill strength <input id="alpha" type="range" min="0" max="100" value="45"></label>
          </div>
          <div class="stage"><div class="box"><img id="base" alt="DAPI"><img id="ov" class="ov" alt=""><img id="surf" class="ov" alt="" hidden></div></div>
          <div class="chips">
            <span class="chip"><span class="sw" style="background:var(--egl)"></span>outer EGL (p27−)</span>
            <span class="chip"><span class="sw" style="background:#c724b1"></span>inner EGL (p27+)</span>
            <span class="chip"><span class="sw" style="background:var(--ml)"></span>ML</span>
            <span class="chip"><span class="sw" style="background:var(--igl)"></span>IGL</span>
            <span class="chip"><span class="sw" style="background:var(--wm)"></span>white matter</span>
            <span class="chip"><span class="sw" style="background:#8a8f98"></span>taken out: meninges, debris, tissue outside the cerebellum</span>
            <span class="chip"><span class="sw" style="background:#00e5ff"></span>edge: pia (with the fissure cuts between fused folia)</span>
            <span class="chip"><span class="sw" style="background:#ff8c00"></span>edge: cut surface (where the cerebellum was cut free, at the deep nuclei)</span>
            <span class="chip"><span class="sw" style="background:#ff3b30"></span>damage: torn EGL (fill: not measured; edge: torn surface)</span>
            <span class="chip"><span class="sw" style="background:#b0b0b0"></span>edge: pocket at the EGL / ML border (taken-out network ML; counted as ML)</span>
            <span class="chip"><span class="sw" style="background:#ffffff;border:1px solid #888"></span>line: the surface the section is unrolled along (between two folia at fissure cuts)</span>
          </div>
          <div class="stats" id="stats"></div>
          <div>
            <div class="controls" style="margin-bottom:.35rem">
              <div class="seg" role="group" aria-label="Strip">
                <button id="s-dapi" aria-pressed="true">Strip: DAPI + layers</button>
                <button id="s-p27" aria-pressed="false">Strip: p27 + boundaries</button>
              </div>
            </div>
            <div class="cap" style="margin-bottom:.35rem">Flattened strip: the line along the outer face of the EGL runs left to right from its start, surface at the top, 300 µm deep, 4 µm per pixel. DAPI view: the strip's layers as fills (outer EGL yellow, inner EGL magenta). p27 view: the p27 stain with the EGL's top and bottom (yellow) and the outer / inner EGL boundary (pink). Scroll sideways.</div>
            <div class="stripbox"><img id="strip" alt="flattened strip"></div>
          </div>
        </div>
      </div>
    </div>
  </section>
  <section>
    <h2>Every section</h2>
    <div class="figure"><div class="scroll"><table id="tab"></table></div>
    <div class="cap">Agreement: share of tissue with the same layer as the curated labels, and Dice per layer (curated sections only; the network that segmented each of these never saw its mouse). Error left: the flattening's error signs still on the strip (loops in the EGL, EGL far too deep, abnormal ML, columns that never reach the IGL). Counted: share of the strip's columns that were measured (EGL, ML and IGL in order, and not within 50 µm of an error sign). Thickness: median over counted columns (IGL: area / surface length). Outer / inner EGL: the p27 split (upper edge of the p27-positive band in each column, continuous along the surface; a column without a band, where p27 labelling is eroded, takes the inner EGL of its neighbours). In the label map the outer EGL lies along the pia and the inner EGL along the ML (where the EGL is one 4 µm cell thick, the column decides); the damage (torn EGL) is not measured and has no rules.</div></div>
  </section>
  <p class="cap">Code: <code>scripts/cerebellum_pipeline.py</code> (the pipeline), <code>pipeline_page.py</code> (this page). Numbers in <code>outputs/pipeline/sections.csv</code>.</p>
</div>

<script>
const D = __DATA__;
const $ = (id) => document.getElementById(id);
const f2 = (v) => v == null || isNaN(v) ? "–" : v.toFixed(2);
const f0 = (v) => v == null || isNaN(v) ? "–" : Math.round(v).toString();
const pc = (v) => v == null || isNaN(v) ? "–" : Math.round(100 * v) + "%";
const S = D.sections;
let cur = null, view = "layers", base = "dapi", stripKind = "strip", surf = false;
const VIEWS = ["layers", "curated", "none"], BASES = ["dapi", "neun", "p27"];
const label = (s) => `${s.id} · ${s.genotype} · mouse ${s.mouse}`;
function draw() {
  if (!cur) return;
  $("vtitle").textContent = label(cur) + (cur.curated ? "" : " · not curated");
  $("v-curated").disabled = !cur.curated;
  if (!cur.curated && view === "curated") view = "layers";
  VIEWS.forEach((q) => $("v-" + q).setAttribute("aria-pressed", q === view));
  $("base").src = `img/${cur.id}_${base}.png`; $("base").alt = {dapi: "DAPI", neun: "NeuN", p27: "p27"}[base];
  $("ov").hidden = view === "none"; if (view !== "none") $("ov").src = `img/${cur.id}_${view}.png`;
  $("ov").style.opacity = $("alpha").value / 100;
  $("surf").hidden = !surf; if (surf) $("surf").src = `img/${cur.id}_surface.png`; $("v-surf").setAttribute("aria-pressed", surf);
  $("strip").src = `img/${cur.id}_${stripKind}.jpg`;
  const t = cur.thick, a = cur.area;
  $("stats").innerHTML = `${cur.imaging} · ${cur.network} · mean confidence ${f2(cur.conf)}` +
    (cur.curated ? ` · same layer as curated on ${pc(cur.agree)} (Dice EGL ${f2(cur.dice.EGL)}, ML ${f2(cur.dice.ML)}, IGL ${f2(cur.dice.IGL)}, WM ${f2(cur.dice.WM)})` : "") +
    `<br>Line ${cur.line_mm.toFixed(1)} mm · error left ${cur.err_mm.toFixed(2)} mm · IGL present along ${pc(cur.igl_present)} · columns counted ${pc(cur.counted)} (near an error sign, not measured: ${pc(cur.err_cols)}) · meninges out ${f2(cur.rim_mm2)} mm² · outside the cerebellum out ${f2(cur.outside_mm2)} mm²` +
    `<br>Thickness EGL ${f0(t.EGL)} µm (outer ${f0(t.oEGL)}, inner ${f0(t.iEGL)}; trimmed means) · ML ${f0(t.ML)} µm · IGL area / surface ${f0(t.IGL)} µm · areas EGL ${f2(a.EGL)}, ML ${f2(a.ML)}, IGL ${f2(a.IGL)}, WM ${f2(a.WM)} mm²`;
  document.querySelectorAll("[data-id]").forEach((b) => b.setAttribute("aria-pressed", b.dataset.id === cur.id));
}
function pick(s) { cur = s; draw(); }
VIEWS.forEach((k) => $("v-" + k).onclick = () => { view = k; draw(); });
BASES.forEach((k) => $("b-" + k).onclick = () => { base = k; BASES.forEach((q) => $("b-" + q).setAttribute("aria-pressed", q === k)); draw(); });
$("alpha").oninput = draw;
$("v-surf").onclick = () => { surf = !surf; draw(); };
for (const [id, k] of [["s-dapi", "strip"], ["s-p27", "strip_p27"]]) $(id).onclick = () => {
  stripKind = k; $("s-dapi").setAttribute("aria-pressed", k === "strip"); $("s-p27").setAttribute("aria-pressed", k === "strip_p27"); draw(); };
// contact sheet by litter
const sheet = $("sheet");
for (const [img, title] of [["20x", "2018 litter, 20× (mouse = slide position; 3 WT)"], ["10x", "2017 litter, 10× (mouse = letter; C, F, G WT)"]]) {
  const h = document.createElement("div"); h.className = "grp"; h.textContent = title; sheet.appendChild(h);
  const g = document.createElement("div"); g.className = "sheet"; sheet.appendChild(g);
  for (const s of S.filter((x) => x.imaging === img)) {
    const b = document.createElement("button"); b.dataset.id = s.id; b.setAttribute("aria-pressed", "false");
    b.innerHTML = `<img loading="lazy" src="img/${s.id}_thumb.jpg" width="${s.thumb[0]}" height="${s.thumb[1]}" alt="${s.id}"><div class="lab">${s.id} ${s.genotype}<span>${s.curated ? pc(s.agree) : "new"}</span></div>`;
    b.onclick = () => { pick(s); $("vtitle").scrollIntoView({behavior: "smooth"}); };
    g.appendChild(b);
  }
}
const pk = $("picker");
for (const s of S) {
  const b = document.createElement("button"); b.dataset.id = s.id; b.setAttribute("aria-pressed", "false");
  b.innerHTML = `${s.id} ${s.genotype} <span>${s.err_mm.toFixed(1)} mm</span>`;
  b.onclick = () => pick(s); pk.appendChild(b);
}
let h = `<thead><tr><th>section</th><th>litter</th><th>mouse</th><th>genotype</th><th>network</th><th>agreement</th><th>Dice EGL</th><th>Dice ML</th><th>Dice IGL</th><th>Dice WM</th><th>error left (mm)</th><th>IGL present</th><th>counted</th><th>EGL µm</th><th>outer EGL µm</th><th>inner EGL µm</th><th>ML µm</th><th>IGL µm (area / surface)</th><th>EGL mm²</th><th>ML mm²</th><th>IGL mm²</th><th>WM mm²</th></tr></thead><tbody>`;
for (const s of S) {
  const d = s.dice || {};
  h += `<tr data-row="${s.id}"><td>${s.id}</td><td>${s.imaging === "20x" ? "2018" : "2017"}</td><td>${s.mouse}</td><td>${s.genotype}</td><td>${s.network.startsWith("fold") ? "held-out fold" : "4 folds"}</td><td class="num">${s.curated ? pc(s.agree) : "–"}</td><td class="num">${f2(d.EGL)}</td><td class="num">${f2(d.ML)}</td><td class="num">${f2(d.IGL)}</td><td class="num">${f2(d.WM)}</td><td class="num">${s.err_mm.toFixed(2)}</td><td class="num">${pc(s.igl_present)}</td><td class="num">${pc(s.counted)}</td><td class="num">${f0(s.thick.EGL)}</td><td class="num">${f0(s.thick.oEGL)}</td><td class="num">${f0(s.thick.iEGL)}</td><td class="num">${f0(s.thick.ML)}</td><td class="num">${f0(s.thick.IGL)}</td><td class="num">${f2(s.area.EGL)}</td><td class="num">${f2(s.area.ML)}</td><td class="num">${f2(s.area.IGL)}</td><td class="num">${f2(s.area.WM)}</td></tr>`;
}
$("tab").innerHTML = h + "</tbody>";
document.querySelectorAll("[data-row]").forEach((tr) => { tr.style.cursor = "pointer"; tr.onclick = () => { pick(S.find((s) => s.id === tr.dataset.row)); $("vtitle").scrollIntoView({behavior: "smooth"}); }; });
pick(S[0]);
</script>
"""


if __name__ == "__main__":
    build()
