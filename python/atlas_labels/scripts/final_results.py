"""
Final results freeze (2026-12-23; the user: "ok this is good enough can you update the repo, and finalize the results,
we then need to move on with the writing changes").

    python3 scripts/final_results.py [--commit HASH]

Writes outputs/final_<date>/:
  RESULTS.md   every tested measure, recomputed here from the section tables with figstyle.tests (cKO - WT on mouse
               means, litter as a factor; pooled Welch; the 2017 litter alone) and, for the 2018 litter, the WT mouse
               against the cKO mice (Crawford-Howell). Each recomputed test is checked against the stats table the
               figures were drawn from (difference and p within 1e-4); a mismatch stops the script.
  MANIFEST.md  every frozen file with its size, md5, the script that made it and its date; the code commit if given.
  figures/, tables/, text/   copies of the final figures, tables, legends and methods.

Versions frozen: cerebellum_pipeline (out-of-fold U-Net, flatten, measures), ML nuclei v7 (Cellpose, NeuN+ = local
background x 1.44), outer / inner EGL v5 (mirror rule, surface_labels.py: pia / cut surface / torn EGL / pocket; damaged
columns left out of the split measures only), NeuN at the inner EGL / ML junction (junction_*.py; Figure 3-figure
supplement 2 K-M, added 2026-12-31). figures/main (main_figure.py) is superseded by Figure 3 G-I and
Figure 3-figure supplement 2 and is not frozen.
"""
import datetime as dt
import hashlib
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import figstyle as S  # noqa: E402
from ml_radial import crawford_howell  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
P = ROOT / "outputs" / "pipeline"
DATE = dt.date.today().isoformat()
OUT = ROOT / "outputs" / f"final_{DATE}"

# (file, frozen name, kind, script that made it)
FILES = [
    ("figures/fig3/fig3_GHI_insert.pdf", None, "figures", "fig3_segmentation_insert.py"),
    ("figures/fig3/fig3_GHI_insert_300dpi.png", None, "figures", "fig3_segmentation_insert.py"),
    ("figures/fig3/fig3_mock.pdf", None, "figures", "fig3_segmentation_insert.py"),
    ("figures/fig3/supp_layer_measures.pdf", "Figure3_figure_supplement1.pdf", "figures", "supp_layer_measures.py"),
    ("figures/fig3/supp_layer_measures.png", "Figure3_figure_supplement1.png", "figures", "supp_layer_measures.py"),
    ("figures/neun/elife/Figure3_figure_supplement2.pdf", None, "figures", "neun_figure.py"),
    ("figures/neun/elife/Figure3_figure_supplement2.tif", None, "figures", "neun_figure.py"),
    ("figures/neun/neun_figure.pdf", None, "figures", "neun_figure.py"),
    ("figures/fig3/egl_split_check.pdf", None, "figures/checks", "egl_split_check.py"),
    ("figures/fig3/egl_surface_check.pdf", None, "figures/checks", "egl_surface_check.py"),
    ("figures/neun/neun_threshold_check.pdf", None, "figures/checks", "neun_threshold_check.py"),
] + [(f"figures/quant_pipeline/{q}.pdf", None, "figures/quant", "quant_figures.py" if q[:2] != "Q4" else "ml_nuclei_figures.py")
     for q in ("Q1_layer_size", "Q1c_columns_measured", "Q1s_column_thickness", "Q2_profiles_layer", "Q2s_profiles_depth",
               "Q3_layer_intensity", "Q4_ml_nuclei", "Q5_inner_egl")] + [
    (f"figures/response/{r}.pdf", None, "figures/response", s) for r, s in (
        ("R5a_neun_images", "response_neun.py"), ("R5b_neun_layers", "response_neun.py"),
        ("R5c_ml_nuclei_20x", "response_neun.py"), ("R5d_radial_field", "ml_radial.py"),
        ("R5e_metaneuron", "metaneuron_figure.py"), ("R5e_metaneuron_neun", "metaneuron_figure.py"),
        ("R5f_radial_method", "radial_method_figure.py"))] + [
    ("outputs/pipeline/quant/sections.csv", "layers_sections.csv", "tables", "cerebellum_pipeline.py quant"),
    ("outputs/pipeline/quant/stats.csv", "layers_stats.csv", "tables", "quant_figures.py"),
    ("outputs/pipeline/quant/profiles.npz", "layers_profiles.npz", "tables", "cerebellum_pipeline.py quant"),
    ("outputs/pipeline/quant/supp_layer_measures.csv", None, "tables", "supp_layer_measures.py"),
    ("outputs/pipeline/egl_split/sections.csv", "egl_split_sections.csv", "tables", "egl_split.py"),
    ("outputs/pipeline/egl_split/stats.csv", "egl_split_stats.csv", "tables", "egl_split.py"),
    ("outputs/pipeline/surface/sections.csv", "surface_sections.csv", "tables", "surface_labels.py"),
    ("outputs/pipeline/surface/damage_spots.csv", None, "tables", "surface_labels.py"),
    ("outputs/pipeline/label_agreement.csv", None, "tables", "cerebellum_pipeline.py"),
    ("outputs/pipeline/quant/curated_new_rule.csv", None, "tables", "cerebellum_pipeline.py"),
    ("outputs/pipeline/quant/curated_new_rule_stats.csv", None, "tables", "cerebellum_pipeline.py"),
    ("outputs/pipeline/quant/ml_nuclei_per_section.csv", None, "tables", "cerebellum_pipeline.py nuclei"),
    ("outputs/pipeline/quant/ml_nuclei_sections.csv", None, "tables", "cerebellum_pipeline.py nuclei"),
    ("outputs/pipeline/quant/ml_stats.csv", None, "tables", "ml_nuclei_figures.py"),
    ("outputs/pipeline/quant/neun_threshold_check.csv", None, "tables", "neun_threshold_check.py"),
    ("outputs/pipeline/quant/radial_map_bins.csv", None, "tables", "radial_map.py"),
] + [(f"figures/response/{t}.csv", None, "tables/response", s) for t, s in (
    ("R5b_stats", "response_neun.py"), ("R5c_stats", "response_neun.py"), ("R5d_stats", "ml_radial.py"),
    ("R5e_stats", "metaneuron_figure.py"), ("R5e_tests", "metaneuron_figure.py"))] + [
    ("figures/fig3/fig3_GHI_legend.md", None, "text", "-"),
    ("figures/fig3/supp_layer_measures_legend.md", None, "text", "-"),
    ("figures/neun/neun_figure_legend.md", None, "text", "-"),
    ("figures/neun/neun_methods_results.md", None, "text", "-"),
    ("figures/response/R5_legends_and_response.md", None, "text", "-"),
    ("methods_segmentation.md", None, "text", "-"),
    ("methods_segmentation_detailed.md", None, "text", "-"),
    # NeuN at the inner EGL / ML junction (2026-12-28..31; Figure 3-figure supplement 2 K-M)
    ("figures/junction/junction_closeups_legend.md", None, "text", "junction_closeups.py"),
] + [(f"figures/junction/{n}.pdf", None, "figures/junction", f"{s}.py") for n, s in (
    ("junction_closeups", "junction_closeups"), ("junction_neun", "junction_neun"), ("junction_shape", "junction_shape"),
    ("junction_edge_cell", "junction_edge_cell"), ("junction_row", "junction_row"), ("junction_cells", "junction_cells"))] + [
    (f"outputs/pipeline/junction/{f}", n, "tables/junction", s) for f, n, s in (
        ("sections.csv", "junction_sections.csv", "junction_neun.py"), ("stats.csv", "junction_stats.csv", "junction_neun.py"),
        ("shape_sections.csv", None, "junction_shape.py"), ("shape_stats.csv", None, "junction_shape.py"),
        ("crops_located.csv", None, "junction_shape.py"), ("closeup_windows.csv", None, "junction_closeups.py"),
        ("row_sections.csv", None, "junction_row.py"), ("row_stats.csv", None, "junction_row.py"),
        ("cell_sections.csv", None, "junction_edge_cell.py"), ("cell_stats.csv", None, "junction_edge_cell.py"),
        ("cells/centres_sections.csv", None, "junction_cells.py"), ("cells/centres_stats.csv", None, "junction_cells.py"))]

KEYS = ["section", "animal", "genotype", "imaging"]

LAYER = [  # Figure 3 H-I, Figure 3-figure supplement 1
    ("EGL_thick_tm_um", "EGL thickness", "µm"),
    ("oEGL_thick_tm_um", "Outer EGL thickness", "µm"),
    ("iEGL_thick_tm_um", "Inner EGL thickness", "µm"),
    ("iEGL_frac", "Inner share of the EGL", ""),
    ("ML_thick_tm_um", "ML thickness", "µm"),
    ("IGL_area_per_mm", "IGL area / surface length", "µm"),
]
AREA = [  # Figure 3-figure supplement 1, the other two measures
    ("EGL_area_per_mm", "EGL area / surface length", "µm"),
    ("oEGL_area_per_mm", "Outer EGL area / surface length", "µm"),
    ("iEGL_area_per_mm", "Inner EGL area / surface length", "µm"),
    ("ML_area_per_mm", "ML area / surface length", "µm"),
    ("EGL_area_frac", "EGL share of section area", ""),
    ("oEGL_area_frac", "Outer EGL share of section area", ""),
    ("iEGL_area_frac", "Inner EGL share of section area", ""),
    ("ML_area_frac", "ML share of section area", ""),
    ("IGL_area_frac", "IGL share of section area", ""),
    ("WM_area_frac", "WM share of section area", ""),
]
STAIN = [(f"{s}_{l}_rel_ML", f"{s}, {n} / ML", "") for s in ("p27", "NeuN", "DAPI")
         for l, n in (("oEGL", "outer EGL"), ("iEGL", "inner EGL"), ("IGL", "IGL"))]
SPLIT_CHECKS = [  # the outer / inner EGL under other choices (egl_split.py validate / one)
    ("withdamage", "damaged columns kept"), ("v4", "v4 (before the mirror rule)"), ("v3", "v3"),
    ("bandonly", "columns with a p27+ band only"), ("mid40", "p27 cut 0.4"), ("mid60", "p27 cut 0.6"),
    ("lam2", "Viterbi smoothing 2"), ("step", "step edge"), ("section", "section-wide p27 scale"),
    ("eglscale", "EGL-only p27 scale"),
]
DAMAGE = [
    ("damage_spots", "Damage spots per section", ""),
    ("damaged_of_measured", "Share of measured columns at damage", ""),
    ("iEGL_pia_contact", "Inner EGL share of EGL cells at the pia", ""),
    ("oEGL_ML_contact", "Outer EGL share of EGL cells at the ML", ""),
]
R5E = {"aspect": "Metaneuron aspect (long / short)", "elongated_share": "Elongated share",
       "radial30_of_elongated": "Radial (within 30°) share of elongated", "tangential60_of_elongated":
       "Tangential (over 60°) share of elongated"}
NUCLEI = [  # Figure 3-figure supplement 2 (20x, 2018 litter)
    ("ecc", "Eccentricity", ""), ("elong_frac", "Elongated share", ""),
    ("angle_elong", "Angle of elongated nuclei to the radial line", "°"), ("neun_frac", "NeuN+ share", ""),
]


def sections():
    q = pd.read_csv(P / "quant" / "sections.csv")
    e = pd.read_csv(P / "egl_split" / "sections.csv")
    s = pd.read_csv(P / "surface" / "sections.csv").rename(columns={"section": "section"})
    d = q.merge(e[["section"] + [c for c in e.columns if c not in q.columns]], on="section", how="left")
    d = d.merge(s[["section"] + [c for c in s.columns if c not in d.columns]], on="section", how="left")
    return d


def fmt(v, unit=""):
    if not np.isfinite(v):
        return "–"
    a = abs(v)
    s = f"{v:.3f}" if a < 1 else f"{v:.2f}" if a < 10 else f"{v:.1f}"
    s = s.replace("-", "\u2212")
    return s + (f" {unit}" if unit and unit != "°" else unit)


def fp(p):
    return "–" if not np.isfinite(p) else f"{p:.2g}" if p >= 0.001 else "< 0.001"


def one(d, col, label, unit, ref=None, one_litter=False):
    am = S.animal_means(d, col)
    r = S.tests(am, col)
    if ref is not None and col in ref.index:  # the table the figures used
        g = ref.loc[col]
        if abs(g["diff"] - r["diff"]) > 1e-4 or abs(g["p"] - r["p"]) > 1e-4:
            raise SystemExit(f"{col}: recomputed {r['diff']:.5f} p {r['p']:.5f} != table {g['diff']:.5f} p {g['p']:.5f}")
    wt, ko = am[am.genotype == "WT"][col], am[am.genotype == "cKO"][col]
    w18 = am[(am.genotype == "WT") & (am.imaging == "20x")][col].dropna()
    k18 = am[(am.genotype == "cKO") & (am.imaging == "20x")][col].dropna()
    ch = crawford_howell(w18.iloc[0], k18.values)[1] if len(w18) == 1 and len(k18) > 1 else np.nan
    row = dict(measure=col, label=label, unit=unit, wt=wt.mean(), cko=ko.mean(), diff=r["diff"], lo=r["lo"], hi=r["hi"],
               p=r["p"], p_pooled=r["p_pooled"], diff_17=r["diff_10x"], p_17=r["p_10x"],
               wt18=w18.iloc[0] if len(w18) == 1 else np.nan, k18lo=k18.min() if len(k18) else np.nan,
               k18hi=k18.max() if len(k18) else np.nan, p_ch=ch, checked=ref is not None and col in ref.index)
    if one_litter:
        row.update(p_pooled=np.nan, diff_17=np.nan, p_17=np.nan)
    return row


def table(rows, title, note="", one_litter=False):
    L = [f"### {title}", ""]
    if note:
        L += [note, ""]
    if one_litter:
        L += ["| Measure | WT | cKO (range) | cKO − WT (95% CI) | p |", "|---|---|---|---|---|"]
        for r in rows:
            L.append(f"| {r['label']} | {fmt(r['wt18'], r['unit'])} | {fmt(r['k18lo'])}–{fmt(r['k18hi'], r['unit'])} | "
                     f"{fmt(r['diff'], r['unit'])} ({fmt(r['lo'])} to {fmt(r['hi'])}) | {fp(r['p'])} |")
        return L + [""]
    L += ["| Measure | WT | cKO | cKO − WT (95% CI) | p | p, no litter term | 2017: cKO − WT, p | "
          "2018: WT vs cKO range, C&H p |", "|---|---|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r['label']} | {fmt(r['wt'], r['unit'])} | {fmt(r['cko'], r['unit'])} | "
                 f"{fmt(r['diff'], r['unit'])} ({fmt(r['lo'])} to {fmt(r['hi'])}) | **{fp(r['p'])}** | {fp(r['p_pooled'])} | "
                 f"{fmt(r['diff_17'])}, {fp(r['p_17'])} | {fmt(r['wt18'])} vs {fmt(r['k18lo'])}–{fmt(r['k18hi'])}, "
                 f"{fp(r['p_ch'])} |")
    return L + [""]


def results(d):
    qs = pd.read_csv(P / "quant" / "stats.csv").set_index("measure")
    es = pd.read_csv(P / "egl_split" / "stats.csv").set_index("measure")
    ref = pd.concat([qs, es[~es.index.isin(qs.index)]])
    ms = pd.read_csv(P / "quant" / "ml_stats.csv").set_index("measure")
    n = d.groupby(["imaging", "genotype"]).agg(sections=("section", "size"), mice=("animal", "nunique"))
    L = [f"# Final results, {DATE}", "",
         "Generated by `scripts/final_results.py` from the section tables in `tables/`; no number here is typed in. "
         "Each mouse is the mean of its sections. **p** = cKO − WT by least squares on mouse means with litter as a "
         "factor (the paper's test). Beside it: the same without the litter term (Welch), the 2017 litter alone "
         "(Welch), and the 2018 litter's single WT mouse against its cKO mice (Crawford–Howell). Rows marked † were "
         "checked against the table the figures were drawn from.", "",
         "## Data", "",
         "| Litter | Imaging | µm/px | WT sections (mice) | cKO sections (mice) |", "|---|---|---|---|---|"]
    for im, lit, px in (("10x", "2017", "1.0239"), ("20x", "2018", "0.5119")):
        L.append(f"| {lit} | {im} | {px} | {n.loc[(im, 'WT'), 'sections']} ({n.loc[(im, 'WT'), 'mice']}) | "
                 f"{n.loc[(im, 'cKO'), 'sections']} ({n.loc[(im, 'cKO'), 'mice']}) |")
    L += ["", "## Layer size (Figure 3 H–I; Figure 3—figure supplement 1)", ""]

    def rows(spec, refr):
        out = [one(d, c, lab, u, refr) for c, lab, u in spec if c in d.columns]
        for r in out:
            r["label"] += " †" if r["checked"] else ""
        return out

    L += table(rows(LAYER, ref), "Column thickness (trimmed mean) and IGL area per surface length")
    L += table(rows(AREA, ref), "Areas (Figure 3—figure supplement 1)")
    L += ["## Stain intensity, relative to the ML (Figure 3—figure supplement 1 / Q3)", ""]
    L += table(rows(STAIN, ref), "Median over columns, each layer ÷ the column's ML")
    chk = []
    for k, lab in SPLIT_CHECKS:
        for lay, nm in (("oEGL", "Outer"), ("iEGL", "Inner")):
            c = f"{lay}_thick_tm_um_{k}"
            if c in d.columns:
                chk.append(one(d, c, f"{nm} EGL, {lab}", "µm", ref))
                chk[-1]["label"] += " †" if chk[-1]["checked"] else ""
    L += ["## Outer / inner EGL under other choices (robustness)", ""]
    L += table(chk, "Thickness of each part when one choice is changed",
               "The main rows are in the first table. Each row changes one choice of `egl_split.py`.")
    po = [r["p"] for r in chk if r["measure"].startswith("oEGL")]
    pi = [r["p"] for r in chk if r["measure"].startswith("iEGL")]
    L += [f"Outer EGL p across these checks: {fp(min(po))}–{fp(max(po))}; inner EGL p: {fp(min(pi))}–{fp(max(pi))}.", ""]
    L += ["## Edge of the tissue and damage (surface_labels.py)", ""]
    L += table(rows(DAMAGE, ref), "Per section")
    nu = pd.read_csv(P / "quant" / "ml_nuclei_per_section.csv")
    nr = [one(nu, c, lab, u, ms, one_litter=True) for c, lab, u in NUCLEI]
    for r in nr:
        r["label"] += " †" if r["checked"] else ""
    L += ["## Molecular-layer nuclei, 20x (2018 litter; Figure 3—figure supplement 2)", ""]
    L += table(nr, "Core-ML NeuN+ nuclei (Cellpose), 1 WT mouse vs 4 cKO mice",
               "p = the WT mouse against the cKO mice (least squares with one litter, the same as Crawford–Howell "
               "up to the variance term).", one_litter=True)
    t = pd.read_csv(ROOT / "figures/response/R5e_tests.csv")
    e = pd.read_csv(ROOT / "figures/response/R5e_stats.csv")
    L += ["### Metaneuron (R5e), per mouse", "", "| Measure | WT | cKO range | C&H p |", "|---|---|---|---|"]
    for _, r in t.iterrows():
        w = e[e.genotype == "WT"][r.measure]
        k = e[e.genotype == "cKO"][r.measure]
        L.append(f"| {R5E.get(r.measure, r.measure)} | {fmt(w.iloc[0])} | {fmt(k.min())}–{fmt(k.max())} | {fp(r.p_crawford_howell)} |")
    la = pd.read_csv(P / "label_agreement.csv")
    im = d.drop_duplicates("section").set_index("section")["imaging"]
    la["imaging"] = la.section.map(im)
    L += ["", "## Segmentation against the curated labels (out-of-fold network)", "",
          "| Imaging | Sections | Pixel agreement, median (range) |", "|---|---|---|"]
    for k, g in la.groupby("imaging"):
        L.append(f"| {k} | {len(g)} | {g.agree.median():.2f} ({g.agree.min():.2f}–{g.agree.max():.2f}) |")
    return L + [""]



def ch(d, col, label, unit="µm", ref_p=None):
    """20x litter: the WT mouse against the cKO mice (Crawford-Howell) and each cKO section against its slide's WT
    section; ref_p = the p value the figure / stats table shows, checked to 1e-4."""
    q = d[d.imaging == "20x"] if "imaging" in d else d
    am = q.groupby(["animal", "genotype"], as_index=False)[col].mean()
    w = am[am.genotype == "WT"][col].iloc[0]
    k = am[am.genotype == "cKO"][col].dropna()
    p = crawford_howell(w, k.values)[1]
    if ref_p is not None and abs(p - ref_p) > 1e-4:
        raise SystemExit(f"{col} ({label}): recomputed p {p:.5f} != table {ref_p:.5f}")
    n_up, n = 0, 0
    for _, g in q.assign(slide=q.section.str[1]).groupby("slide"):
        wt = g[g.genotype == "WT"][col]
        if len(wt) and np.isfinite(wt.iloc[0]):
            v = g[g.genotype == "cKO"][col].dropna()
            n_up += int((v > wt.iloc[0]).sum())
            n += len(v)
    return f"| {label}{' †' if ref_p is not None else ''} | {fmt(w, unit)} | {fmt(k.min())}–{fmt(k.max(), unit)} | {fp(p)} | {n_up}/{n} |"


def junction_results():
    J = P / "junction"
    sh = pd.read_csv(J / "shape_sections.csv")
    st = pd.read_csv(J / "shape_stats.csv").set_index(["set", "measure"])
    hdr = ["| Measure | WT mouse | cKO mice | p (Crawford–Howell) | cKO above its slide's WT |", "|---|---|---|---|---|"]
    L = ["## NeuN at the inner EGL / ML junction (Figure 3—figure supplement 2 K–M)", "",
         "20x litter (1 WT, 4 cKO mice). Edge = lower edge of the NeuN band at the base of the inner EGL per 12 µm block; "
         "unevenness = SD about its ±50 µm running median, noise removed (junction_neun.py). Rows marked † were checked "
         "against the stats table the figures were drawn from.", "",
         "### Curated straight crops (main; supplement 2 L, M) and shape classes", ""] + hdr
    for set_, nm in (("curated", "curated crops"), ("straight", "straight walls"), ("tip", "folium tips")):
        for col, lab in (("NeuN_edge_sdc", "NeuN edge"), ("DAPI_edge_sdc", "DAPI edge (control)")):
            q = sh[sh.set == set_]
            L.append(ch(q, col, f"{lab}, {nm}", ref_p=st.loc[(set_, col)].p_ch_20x))
    js = pd.read_csv(J / "sections.csv")
    jst = pd.read_csv(J / "stats.csv").set_index("measure")
    L += ["", "### Whole sections", ""] + hdr
    for col, lab in (("NeuN_edge_sdc", "NeuN edge"), ("DAPI_edge_sdc", "DAPI edge (control)"), ("p27_edge_sdc", "p27 edge")):
        L.append(ch(js, col, lab, ref_p=jst.loc[col].p_ch_20x))
    rows = [one(js, c, lab, "µm", jst) for c, lab in (("NeuN_edge_sdc", "NeuN edge"), ("DAPI_edge_sdc", "DAPI edge (control)"),
                                                       ("p27_edge_sdc", "p27 edge"))]
    for r in rows:
        r["label"] += " †"
    L += [""] + table(rows, "All 25 sections, both litters (litter as a factor)")
    rs = pd.read_csv(J / "row_sections.csv")
    rst = pd.read_csv(J / "row_stats.csv").set_index("measure")
    cs = pd.read_csv(J / "cell_sections.csv")
    cst = pd.read_csv(J / "cell_stats.csv").set_index("measure")
    ce = pd.read_csv(J / "cells" / "centres_sections.csv")
    cest = pd.read_csv(J / "cells" / "centres_stats.csv").set_index(["subset", "measure"])
    L += ["### Supporting measures (not in the figure)", ""] + hdr
    for col, lab, u in (("neun_porosity", "Porosity of the NeuN+ row", ""), ("neun_gap5_share", "Row length in NeuN gaps ≥ 5 µm", ""),
                        ("neun_lac8", "Lacunarity, 8 µm", "")):
        L.append(ch(rs, col, lab, u, ref_p=rst.loc[col].p_ch))
    for col, lab in (("neun_rms5_bj", "Edge depth difference 5 µm apart"), ("neun_rms50_bj", "Edge depth difference 50 µm apart"),
                     ("dapi_rms50_bj", "DAPI edge, 50 µm apart")):
        L.append(ch(cs, col, lab, ref_p=cst.loc[col].p_ch))
    cc = ce[ce.subset == "curated"]
    for col, lab, u in (("row_pos_per_mm", "NeuN+ nuclei in the row, per mm (curated)", ""),
                        ("ml_pos_per_mm", "NeuN+ nuclei in the first 25 µm of the ML, per mm (curated)", ""),
                        ("below_row_fraction", "Share of junctional NeuN+ nuclei below the row (curated)", ""),
                        ("egl_density_k_mm2", "EGL nuclei found, thousand per mm² (detection check)", "")):
        L.append(ch(cc, col, lab, u, ref_p=cest.loc[("curated", col)].p_ch))
    return L + [""]


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def freeze(commit):
    if OUT.exists():
        shutil.rmtree(OUT)
    rows = []
    for src, name, kind, script in FILES:
        s = ROOT / src
        if not s.exists():
            raise SystemExit(f"missing {src}")
        dst = OUT / kind / (name or s.name)
        dst.parent.mkdir(parents=True, exist_ok=True)
        if dst.exists():
            raise SystemExit(f"two files frozen as {dst}")
        shutil.copy2(s, dst)
        rows.append((dst.relative_to(OUT), src, script, s.stat().st_size, md5(s),
                     dt.datetime.fromtimestamp(s.stat().st_mtime).strftime("%Y-%m-%d %H:%M")))
    L = [f"# Frozen results, {DATE}", "",
         "Copies of the final figures, tables and text. The originals stay where they are; scripts rewrite the "
         "originals, never this folder. `RESULTS.md` has every tested number.", ""]
    if commit:
        L += [f"Code: github.com/jpurzner/cerebellar_segmentation, `python/atlas_labels/scripts`, commit `{commit}`.", ""]
    L += ["| Frozen as | Original | Made by | Size | md5 | Modified |", "|---|---|---|---|---|---|"]
    for r in rows:
        L.append(f"| {r[0]} | {r[1]} | {r[2]} | {r[3] / 1e6:.2f} MB | `{r[4]}` | {r[5]} |")
    (OUT / "MANIFEST.md").write_text("\n".join(L) + "\n")
    return len(rows)


def main():
    commit = sys.argv[sys.argv.index("--commit") + 1] if "--commit" in sys.argv else ""
    d = sections()
    L = results(d) + junction_results()
    k = freeze(commit)
    (OUT / "RESULTS.md").write_text("\n".join(L))
    print(f"{OUT}: {k} files, RESULTS.md {len(L)} lines; every † row matched its table")


if __name__ == "__main__":
    main()
