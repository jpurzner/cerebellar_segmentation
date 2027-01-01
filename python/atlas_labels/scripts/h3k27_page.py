"""
Page for the H3K27me3 slides (h3k27_layers.py), in the EdU layers page's layout: section picker, layer fills (DAPI + NeuN,
or DAPI alone; pia rim magenta) over DAPI / H3K27me3 / NeuN, layer areas and H3K27me3 per DAPI by layer.

    python3 scripts/h3k27_page.py      # -> outputs/seg/h3k27/page/ (index.html, data.json, img/)
"""
import csv
import json
import re
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
import seg_report as SR  # noqa: E402
import seg_new as SN  # noqa: E402
import seg_edu_report as SER  # noqa: E402
import h3k27_layers as H  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
PAGE = H.OUT / "page"
IMG = PAGE / "img"
STYLE_FROM = ROOT / "outputs/seg/edu/page/index.html"


def page_map(raw, k, shape):
    """log(page / section median) on the 4 um grid, as the network's nuclei channel."""
    return SN.channels(np.stack([raw[k] * 0, raw[1] * 0 + 1, raw[k]]), shape)[0][0]


def build():
    IMG.mkdir(parents=True, exist_ok=True)
    summ = {r["id"]: r for r in json.loads((H.OUT / "summary.json").read_text())}
    secs = []
    for s in H.sections():
        if s["id"] not in summ:
            continue
        r = summ[s["id"]]
        if s["crop"]:                              # IF_AST s1 / s2 = positions 1 / 2 uncropped (IGL Dice 0.97): repeat check
            continue
        Z = np.load(H.OUT / f"{s['id']}.npz")
        X, Lc, lab = Z["X"].astype(np.float32), Z["Lc"], Z["lab"]
        raw = H.load(s)
        b = Z["box"]
        raw = raw[:, b[0]:b[1], b[2]:b[3]]
        if "cmask" in Z.files and Z["cmask"].size:                        # whole sections: off the cerebellum = background, as in h3k27_layers
            raw = raw * Z["cmask"][None].astype(raw.dtype)
        tissue = X[4] > 0.5
        size = SR.stain_png(X[0], tissue, IMG / f"{s['id']}_dapi.png")
        SR.stain_png(page_map(raw, 0, Lc.shape), tissue, IMG / f"{s['id']}_h3.png")
        SR.stain_png(page_map(raw, 1, Lc.shape), tissue, IMG / f"{s['id']}_c488.png")
        removed = (Z["L"] > 0) & (Lc == 0)
        SER.layers_rim_png(Lc, removed, IMG / f"{s['id']}_layers.png")
        if "Lc_neun" in Z.files:
            SER.layers_rim_png(Z["Lc_neun"], (Z["L_neun"] > 0) & (Z["Lc_neun"] == 0), IMG / f"{s['id']}_layers_neun.png")
        secs.append(dict({k: v for k, v in r.items() if k not in ("src",)}, size=size))
        print("page", s["id"], flush=True)
    # the same animals on the other slides: EdU slides (DAPI layers, rim out) and the p27 slides' network layers
    edu = list(csv.DictReader(open(ROOT / "outputs/seg/edu/layers_dapi_only.csv")))
    ref = {}
    for p in (1, 2, 3, 4, 5):
        rows = [q for q in edu if int(q["pos"]) == p]
        if rows:
            ref[p] = {k: round(float(np.median([float(q[k + "_frac"]) for q in rows])), 3) for k in ("egl", "ml", "igl", "wm")} | {"n": len(rows), "src": "EdU slides"}
    repeat = []
    for a_id, b_id in (("h3_IF_AST_s1", "h3_pos1"), ("h3_IF_AST_s2", "h3_pos2")):
        if a_id in summ and b_id in summ:
            A, B = np.load(H.OUT / f"{a_id}.npz")["Lc"], np.load(H.OUT / f"{b_id}.npz")["Lc"]
            repeat.append(dict(id=a_id, same_as=b_id, igl_dice=igl_dice(A, B), conf=summ[a_id]["conf"], tissue_mm2=summ[a_id]["tissue_mm2"],
                               h3k27me3=summ[a_id]["h3k27me3"], h3k27me3_low=summ[a_id]["h3k27me3_low"],
                               shares=[summ[a_id][k + "_frac"] for k in ("egl", "ml", "igl", "wm")]))
    (PAGE / "data.json").write_text(json.dumps(dict(sections=secs, ref=ref, repeat=repeat)))
    write_html()


def igl_dice(A, B):
    """IGL overlap of two layer maps of one section after the best integer shift (phase correlation)."""
    from skimage.registration import phase_cross_correlation
    from scipy import ndimage as ndi
    H_, W_ = max(A.shape[0], B.shape[0]) + 50, max(A.shape[1], B.shape[1]) + 50
    pa, pb = np.zeros((H_, W_)), np.zeros((H_, W_))
    pa[:A.shape[0], :A.shape[1]] = A == 3
    pb[:B.shape[0], :B.shape[1]] = B == 3
    sh = phase_cross_correlation(pa, pb, normalization=None)[0]
    pb = ndi.shift(pb, sh, order=0)
    return round(float(2 * (pa * pb).sum() / (pa.sum() + pb.sum())), 3)


def write_html():
    style = re.search(r"<style>.*?</style>", STYLE_FROM.read_text(), re.S).group(0)
    (PAGE / "index.html").write_text(HEAD + style + BODY)


HEAD = """<meta charset="utf-8">
<title>P7 H3K27me3 Slides</title>
<meta name="claude:viewport-fit-sides" content="cover">
<link rel="preconnect" href="https://fonts.googleapis.com">
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=IBM+Plex+Mono:wght@400;500&family=IBM+Plex+Sans+Condensed:wght@500;600&family=IBM+Plex+Sans:wght@400;500;600&display=swap">
"""

BODY = r"""
<div class="wrap">
  <header>
    <div class="eyebrow">2018_05_22 H3K27me3 slides · positions 1–5, one per animal · 20x · layers from DAPI + NeuN</div>
    <h1>Layers on the H3K27me3 slides</h1>
    <p>The corpus layer network run on the H3K27me3 slides with DAPI and NeuN (the 488 page), and with DAPI alone, with the pia rim the network calls “ML” taken out (magenta), as on the EdU slides. The five sections are the stitched crops in <code>edu_repeat/2018_05_22_h3k27me3_ezh2ko</code>, one per slide position (animal); positions 4 and 5 were added on 2026-11-28. The two whole sagittal sections in <code>IF_AST_h3k27me3</code> (s1, s2) are the uncropped stitches of positions 1 and 2; they were run again from scratch as a repeat check.</p>
  </header>
  <section><div class="verdict" id="verdict"></div></section>
  <section>
    <h2>Sections</h2>
    <div class="figure">
      <div class="viewer">
        <div class="picker" id="picker"></div>
        <div style="display:grid;gap:.75rem;min-width:0">
          <div class="controls">
            <div class="seg" role="group" aria-label="Fill">
              <button id="v-layers_neun" aria-pressed="true">Layers: DAPI + NeuN</button>
              <button id="v-layers" aria-pressed="false">Layers: DAPI</button>
              <button id="v-none" aria-pressed="false">No fill</button>
            </div>
            <div class="seg" role="group" aria-label="Image">
              <button id="b-dapi" aria-pressed="true">DAPI</button>
              <button id="b-h3" aria-pressed="false">H3K27me3</button>
              <button id="b-c488" aria-pressed="false">NeuN</button>
            </div>
            <label class="chip" for="alpha">fill strength <input id="alpha" type="range" min="0" max="100" value="45"></label>
          </div>
          <div class="stage"><div class="box"><img id="base" alt="DAPI"><img id="ov" class="ov" alt=""></div></div>
          <div class="chips">
            <span class="chip"><span class="sw" style="background:var(--egl)"></span>EGL</span>
            <span class="chip"><span class="sw" style="background:var(--ml)"></span>ML</span>
            <span class="chip"><span class="sw" style="background:var(--igl)"></span>IGL</span>
            <span class="chip"><span class="sw" style="background:var(--wm)"></span>white matter</span>
            <span class="chip"><span class="sw" style="background:var(--rim)"></span>taken out: pia/meninges called ML</span>
          </div>
          <div class="stats" id="stats"></div>
        </div>
      </div>
    </div>
  </section>
  <section>
    <h2>Layer areas and H3K27me3</h2>
    <div class="figure"><div class="scroll"><table id="tab"></table></div>
    <div class="cap">Layer areas in mm² from the network on DAPI + NeuN after the pia rim is taken out (“EGL” with sparse nuclei turned to ML first, then ML from which no straight ray meets IGL or white matter before EGL or background), and as a share of the four layers; confidence is the mean top-class probability over tissue (four fold networks averaged). “DAPI only” gives the shares from the network on DAPI alone, trimmed the same way, and the share of tissue with the same layer in both. H3K27me3 per nucleus: DAPI maxima, mean in a 2.5 µm disk minus a floor (5th percentile in tissue), log(H3K27me3 / DAPI), median per layer (DAPI + NeuN layers) minus the white-matter median (0 = as much H3K27me3 per DAPI as white-matter nuclei, −0.69 = half). “EGL nuclei low”: share of EGL nuclei under a quarter of the white-matter level. Genotype by slide position from the lab notebook (block cut from the EdU-labelled animals 1–5; 3 WT, the others Ezh2 cKO).</div></div>
  </section>
  <p class="cap">Code: <code>scripts/h3k27_layers.py</code> (crops, network, trim, H3K27me3 by layer), <code>h3k27_page.py</code> (this page), <code>edu_layers_p27.py</code> (held-out test by stain set, the dense-EGL rule). Numbers in <code>outputs/seg/h3k27/summary.json</code>.</p>
</div>

<script>
const $ = (id) => document.getElementById(id);
const f2 = (v) => v == null || isNaN(v) ? "–" : v.toFixed(2);
const f0 = (v) => v == null || isNaN(v) ? "–" : Math.round(v).toString();
const sg = (v) => v == null || isNaN(v) ? "–" : (v > 0 ? "+" : v < 0 ? "−" : "") + Math.abs(v).toFixed(2);
const short = (s) => s.id.replace("h3_", "").replace("IF_AST_", "IF_AST ");
fetch("data.json").then(r => r.json()).then(D => {
  const S = D.sections.slice().sort((a, b) => a.pos - b.pos), R = D.repeat || [];
  const rng = (a, d = 0) => { const lo = Math.min(...a), hi = Math.max(...a); return lo.toFixed(d) === hi.toFixed(d) ? lo.toFixed(d) : `${lo.toFixed(d)}–${hi.toFixed(d)}`; };
  const N = (s) => s.neun || s;
  const ko = S.filter(s => s.genotype === "cKO"), wt = S.filter(s => s.genotype === "WT");
  const byId = Object.fromEntries(S.map(s => [s.id, s]));
  const refTxt = Object.entries(D.ref).map(([p, r]) => `${p}: ${f2(r.egl)}/${f2(r.ml)}/${f2(r.igl)}/${f2(r.wm)}`).join("; ");
  $("verdict").innerHTML = `<h3>All five animals segment; H3K27me3 agrees with the genotype map</h3>
    <p><b>H3K27me3.</b> Per DAPI, against each section's own white matter, the granule layers of the four cKO animals carry less H3K27me3 than those of the WT: EGL ${ko.map(s => sg(N(s).h3k27me3.EGL)).join(", ")} (cKO, positions ${ko.map(s => s.pos).join(", ")}) vs ${wt.map(s => sg(N(s).h3k27me3.EGL)).join(", ")} (WT); IGL ${ko.map(s => sg(N(s).h3k27me3.IGL)).join(", ")} vs ${wt.map(s => sg(N(s).h3k27me3.IGL)).join(", ")}; EGL nuclei under a quarter of the white-matter level ${ko.map(s => f0(100 * N(s).h3k27me3_low.EGL) + "%").join(", ")} vs ${wt.map(s => f0(100 * N(s).h3k27me3_low.EGL) + "%").join(", ")}. A partial loss, not an absence; one section per animal and one WT animal.</p>
    <p><b>Layers.</b> NeuN is the 488 page, the same NeuN stain the network was trained with on the p27 slides, so the layers here use DAPI + NeuN. On the 8 hand-labelled 20x sections held out from training, DAPI + NeuN did best of the stain sets (layer accuracy 0.887, against 0.851 for DAPI alone and 0.871 for DAPI + p27; IGL Dice 0.90). Like p27, NeuN makes the network call sparse meninges at the surface “EGL”; those cells are turned back to ML (EGL needs dense nuclei) and trimmed with the rim. Unlike p27 on the EdU slides, it does not call more sparse tissue white matter. Here confidence is ${rng(S.map(s => N(s).conf), 2)} (DAPI alone ${rng(S.map(s => s.conf), 2)}) and the two layer sets agree on ${rng(S.map(s => 100 * N(s).agree_dapi))}% of the tissue. Shares EGL/ML/IGL/WM by position: ${S.map(s => `${s.pos}: ${["egl", "ml", "igl", "wm"].map(k => f2(N(s)[k + "_frac"])).join("/")}`).join("; ")}; the same animals on the EdU slides (median, DAPI layers): ${refTxt}.</p>
    ${R.length ? `<p><b>Repeat check.</b> Positions 1 and 2 run again from their uncropped stitches (IF_AST s1, s2), cut down to the cerebellum automatically, DAPI layers: the layers agree (IGL Dice ${R.map(r => f2(r.igl_dice)).join(", ")}) and H3K27me3 in the EGL comes out ${R.map(r => `${sg(r.h3k27me3.EGL)} vs ${sg(byId[r.same_as].h3k27me3.EGL)}`).join(" and ")}. So about ±0.2 is the measurement's own spread on one section; the cKO–WT gap in the EGL (${rng(ko.map(s => Math.abs(N(s).h3k27me3.EGL - N(wt[0]).h3k27me3.EGL)), 2)}) is about twice that.</p>` : ""}`;
  let h = `<thead><tr><th>section</th><th>position</th><th>genotype</th><th>tissue</th><th>EGL</th><th>ML</th><th>IGL</th><th>WM</th><th>EGL share</th><th>ML share</th><th>IGL share</th><th>WM share</th><th>rim out</th><th>confidence</th><th>DAPI only shares</th><th>same as DAPI only</th><th>H3K27me3 EGL</th><th>H3K27me3 ML</th><th>H3K27me3 IGL</th><th>EGL nuclei low</th></tr></thead><tbody>`;
  S.forEach(s => { const n = N(s); h += `<tr><td>${short(s)}</td><td class="num">${s.pos}</td><td>${s.genotype}</td><td class="num">${f2(n.tissue_mm2)}</td><td class="num">${f2(n.egl_mm2)}</td><td class="num">${f2(n.ml_mm2)}</td><td class="num">${f2(n.igl_mm2)}</td><td class="num">${f2(n.wm_mm2)}</td><td class="num">${f2(n.egl_frac)}</td><td class="num">${f2(n.ml_frac)}</td><td class="num">${f2(n.igl_frac)}</td><td class="num">${f2(n.wm_frac)}</td><td class="num">${f2(n.rim_mm2)}</td><td class="num">${f2(n.conf)}</td><td class="num">${["egl", "ml", "igl", "wm"].map(k => f2(s[k + "_frac"])).join("/")}</td><td class="num">${f0(100 * n.agree_dapi)}%</td><td class="num">${sg(n.h3k27me3.EGL)}</td><td class="num">${sg(n.h3k27me3.ML)}</td><td class="num">${sg(n.h3k27me3.IGL)}</td><td class="num">${f0(100 * n.h3k27me3_low.EGL)}%</td></tr>`; });
  $("tab").innerHTML = h + "</tbody>";
  let cur = null, view = "layers_neun", base = "dapi";
  const VIEWS = ["layers_neun", "layers", "none"], BASES = ["dapi", "h3", "c488"];
  const draw = () => {
    if (!cur) return;
    $("base").src = `img/${cur.id}_${base}.png`; $("base").alt = {dapi: "DAPI", h3: "H3K27me3", c488: "NeuN"}[base];
    $("ov").hidden = view === "none"; if (view !== "none") $("ov").src = `img/${cur.id}_${view}.png`;
    $("ov").style.opacity = $("alpha").value / 100;
    const n = N(cur);
    $("stats").innerHTML = `${cur.name} · position ${cur.pos} (${cur.genotype}) · confidence ${f2(n.conf)} (DAPI only ${f2(cur.conf)})<br>EGL ${f2(n.egl_mm2)} · ML ${f2(n.ml_mm2)} · IGL ${f2(n.igl_mm2)} · WM ${f2(n.wm_mm2)} mm² of ${f2(n.tissue_mm2)} mm² tissue · rim taken out ${f2(n.rim_mm2)} mm² · same layer as DAPI only on ${f0(100 * n.agree_dapi)}%<br>H3K27me3 per DAPI vs white matter: EGL ${sg(n.h3k27me3.EGL)} · ML ${sg(n.h3k27me3.ML)} · IGL ${sg(n.h3k27me3.IGL)}`;
  };
  VIEWS.forEach(k => $("v-" + k).onclick = () => { view = k; VIEWS.forEach(q => $("v-" + q).setAttribute("aria-pressed", q === k)); draw(); });
  BASES.forEach(k => $("b-" + k).onclick = () => { base = k; BASES.forEach(q => $("b-" + q).setAttribute("aria-pressed", q === k)); draw(); });
  $("alpha").oninput = draw;
  const pk = $("picker");
  S.forEach((s, i) => {
    const b = document.createElement("button");
    b.innerHTML = `${short(s)} ${s.genotype} <span>${f2(N(s).conf)}</span>`;
    b.setAttribute("aria-pressed", "false");
    b.onclick = () => { [...pk.children].forEach(c => c.setAttribute("aria-pressed", "false")); b.setAttribute("aria-pressed", "true"); cur = s; draw(); };
    pk.appendChild(b); if (i === 0) b.click();
  });
});
</script>
"""

if __name__ == "__main__":
    build()
