"""
The review page for the layer and ML-nuclei quantification (2026-11-24): builds outputs/quant/report/index.html
from outputs/quant/*.csv and figures/quant/*.png (copied beside the page). Every number on the page is read from
those files.

    python scripts/quant_report.py
    QUANT_SRC=pipeline python3 scripts/quant_report.py   # the automated pipeline's figures -> outputs/pipeline/quant/report
                                                         # (template quant_report_pipeline_template.html)
"""
import html
import json
import os
import shutil
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import quant_layers as QL  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = QL.OUT
FIG = ROOT / "figures/quant"
SRC = os.environ.get("QUANT_SRC", "curated")
TEMPLATE = "quant_report_template.html"
if SRC == "pipeline":
    OUT = ROOT / "outputs/pipeline/quant"
    FIG = ROOT / "figures/quant_pipeline"
    TEMPLATE = "quant_report_pipeline_template.html"
REP = OUT / "report"

NAMES = {
    "counted_frac": ("share of surface counted", ""), "IGL_area_per_mm": ("IGL area per mm of surface", "µm"),
    "EGL_area_per_mm": ("EGL area per mm of surface", "µm"), "ML_area_per_mm": ("ML area per mm of surface", "µm"),
    "complete_frac": ("share where the IGL also ends in the column", ""), "igl_bottom_unseen_frac": ("share measured, IGL bottom past the column", ""),
    "nocount_no_egl_frac": ("share not measured: no EGL at the top", ""), "nocount_no_igl_frac": ("share not measured: IGL not reached", ""),
    "nocount_near_error_frac": ("share not measured: near a flattening error", ""),
    "IGL_thick_complete_tm_um": ("IGL thickness, columns where the IGL ends", "µm"), "iEGLp27_40_frac": ("p27+ share of EGL (cut 0.4)", ""),
    "EGL_stain_thick_tm_um": ("EGL, stain-only boundary", "µm"), "ML_stain_thick_tm_um": ("ML, stain-only boundaries", "µm"),
    "IGLtop_depth_tm_um": ("IGL top below surface, labels", "µm"), "IGLtop_stain_depth_tm_um": ("IGL top below surface, stains", "µm"),
    "EGL_thick_tm_um": ("EGL thickness, trimmed mean", "µm"), "ML_thick_tm_um": ("ML thickness, trimmed mean", "µm"),
    "IGL_thick_tm_um": ("IGL thickness, trimmed mean", "µm"), "iEGLp27_thick_tm_um": ("p27+ inner EGL", "µm"),
    "oEGLp27_thick_tm_um": ("p27− outer EGL", "µm"), "iEGLp27_frac": ("p27+ share of EGL (cut 0.5)", ""),
    "iEGLp27_60_frac": ("p27+ share of EGL (cut 0.6)", ""),
    "oEGL_thick_tm_um": ("p27− outer EGL", "µm"), "iEGL_thick_tm_um": ("p27+ inner EGL", "µm"), "iEGL_frac": ("p27+ share of EGL", ""),
    "oEGL_thick_tm_um_mid40": ("p27− outer EGL, cut 0.4", "µm"), "oEGL_thick_tm_um_mid60": ("p27− outer EGL, cut 0.6", "µm"),
    "iEGL_thick_tm_um_mid40": ("p27+ inner EGL, cut 0.4", "µm"), "iEGL_thick_tm_um_mid60": ("p27+ inner EGL, cut 0.6", "µm"),
    "EGL_thick_um": ("EGL thickness, median", "µm"), "ML_thick_um": ("ML thickness, median", "µm"), "IGL_thick_um": ("IGL thickness, median", "µm"),
    "layers_area_mm2": ("labelled area", "mm²"), "EGL_area_frac": ("EGL share of area", ""), "ML_area_frac": ("ML share of area", ""),
    "IGL_area_frac": ("IGL share of area", ""), "WM_area_frac": ("white matter share", ""),
    "p27_oEGL_rel_ML": ("p27, outer EGL / ML", ""), "p27_iEGL_rel_ML": ("p27, inner EGL / ML", ""), "p27_IGL_rel_ML": ("p27, IGL / ML", ""),
    "NeuN_oEGL_rel_ML": ("NeuN, outer EGL / ML", ""), "NeuN_iEGL_rel_ML": ("NeuN, inner EGL / ML", ""), "NeuN_IGL_rel_ML": ("NeuN, IGL / ML", ""),
    "DAPI_oEGL_rel_ML": ("DAPI, outer EGL / ML", ""), "DAPI_iEGL_rel_ML": ("DAPI, inner EGL / ML", ""), "DAPI_IGL_rel_ML": ("DAPI, IGL / ML", ""),
    "ecc": ("eccentricity, NeuN+ ML nuclei", ""), "angle": ("angle to IGL perpendicular, all NeuN+", "°"), "radial30": ("share within 30° of radial", ""),
    "neun_frac": ("NeuN+ share of ML nuclei", ""), "angle_clean_geometry": ("angle, straight ML only", "°"),
    "angle_egl": ("angle to EGL perpendicular, all NeuN+", "°"), "pooledcrops_ecc": ("eccentricity, 2017 sections + 2018 crops", ""), "pooledcrops_elong_frac": ("share elongated, 2017 sections + 2018 crops", ""), "pooledcrops_angle_elong": ("angle of elongated nuclei, 2017 sections + 2018 crops", "°"), "pooledcrops_neun_frac": ("NeuN+ share, 2017 sections + 2018 crops", ""), "elong_frac": ("share elongated (ecc ≥ 0.85)", ""), "angle_elong": ("angle of elongated nuclei", "°"), "minor_um": ("nucleus width", "µm"),
}


def _f(v, unit=""):
    if v is None or not np.isfinite(v):
        return "–"
    a = abs(v)
    s = f"{v:.3f}" if a < 1 else f"{v:.2f}" if a < 10 else f"{v:.1f}"
    return s.replace("-", "\u2212")


def _na(v, fmt):
    return "–" if v is None or not np.isfinite(v) else format(v, fmt)


def litter_table(sec):
    """each litter alone (2026-12-15): 2017 (10x) Welch on 3 v 3 mouse means; 2018 (20x) the WT mouse against the four
    cKO mice (Crawford & Howell). Returns the table rows and the numbers for the text (l17.<m>.*, l18.<m>.*)."""
    import figstyle as FS
    from scipy import stats as sst
    ms = ["EGL_thick_tm_um", "ML_thick_tm_um", "IGL_area_per_mm", "oEGL_thick_tm_um", "iEGL_thick_tm_um", "IGL_area_frac",
          "NeuN_IGL_rel_ML", "p27_IGL_rel_ML", "DAPI_IGL_rel_ML", "p27_iEGL_rel_ML", "DAPI_iEGL_rel_ML"]
    rows, nums = [], {}
    for m in ms:
        am = FS.animal_means(sec, m)
        a, b = am[am.imaging == "10x"], am[am.imaging == "20x"]
        w = FS.welch(a[a.genotype == "WT"][m], a[a.genotype == "cKO"][m])
        wt18, ko = b[b.genotype == "WT"][m].iloc[0], b[b.genotype == "cKO"][m].to_numpy(float)
        t = (wt18 - ko.mean()) / (ko.std(ddof=1) * np.sqrt((len(ko) + 1) / len(ko)))
        p18 = float(2 * sst.t.sf(abs(t), len(ko) - 1))
        w17 = a[a.genotype == "WT"][m].mean()
        nums.update({f"l17.{m}.diff": w["diff"], f"l17.{m}.pct": w["diff"] / w17, f"l17.{m}.p": w["p"],
                     f"l18.{m}.diff": ko.mean() - wt18, f"l18.{m}.pct": (ko.mean() - wt18) / wt18, f"l18.{m}.p": p18})
        label, unit = NAMES[m]
        cell = lambda d, pc, pv: (f"<td>{_f(d)}</td><td class=\"muted\">{pc:+.0%}</td>".replace("-", "\u2212") +
                                  f"<td class=\"{'' if pv < 0.05 else 'muted'}\">{_p(pv)}</td>")
        rows.append(f"<tr><th scope=\"row\">{html.escape(label)}{' (' + unit + ')' if unit else ''}</th>"
                    + cell(w["diff"], w["diff"] / w17, w["p"]) + cell(ko.mean() - wt18, (ko.mean() - wt18) / wt18, p18)
                    + f"<td class=\"wt\">{_f(wt18)}</td><td class=\"ko\">{_f(ko.min())} to {_f(ko.max())}</td></tr>")
    return "\n".join(rows), nums


def _p(v):
    return "–" if v is None or not np.isfinite(v) else "%.2g" % v


def group_means(df, col):
    """mouse means: WT (both litters), cKO 2017 (10x), cKO 2018 (20x); pipeline: WT, cKO (both litters), WT 2018."""
    am = df.groupby(["animal", "genotype", "imaging"], as_index=False)[col].mean()
    g = lambda gg, m: am[(am.genotype == gg) & (am.imaging == m)][col]
    if SRC == "pipeline":
        return am[am.genotype == "WT"][col].mean(), am[am.genotype == "cKO"][col].mean(), g("WT", "20x").mean()
    return am[am.genotype == "WT"][col].mean(), g("cKO", "10x").mean(), g("cKO", "20x").mean()


def stats_table(st, frames, short=False):
    """short: no 'no litter term' / '2017 only' columns (single-litter measures, e.g. the 20x-only nuclei)."""
    rows = []
    for _, r in st.iterrows():
        nm = r.measure
        if nm not in NAMES:
            continue
        label, unit = NAMES[nm]
        src = frames.get(nm)
        wt = ck = c20 = np.nan
        if src is not None:
            df, col = src
            wt, ck, c20 = group_means(df, col)
        sig = r.p < 0.05 if np.isfinite(r.p) else False
        rows.append(f"<tr class=\"{'sig' if sig else ''}\"><th scope=\"row\">{html.escape(label)}{' (' + unit + ')' if unit else ''}</th>"
                    f"<td class=\"wt\">{_f(wt)}</td><td class=\"ko\">{_f(ck)}</td>" + ("" if SRC == "pipeline" else f"<td class=\"k20\">{_f(c20)}</td>") + f"<td>{_f(r['diff'])}</td>"
                    f"<td>{_f(r.lo)} to {_f(r.hi)}</td><td>{_p(r.p)}</td>" +
                    ("" if short else f"<td class=\"muted\">{_p(r.get('p_pooled'))}</td><td class=\"muted\">{_p(r.get('p_10x'))}</td>") + "</tr>")
    return "\n".join(rows)


def curated_new_rule():
    """the curated labels measured with the pipeline's column rule (2026-12-12): EGL and ML thickness, 10 % trimmed means
    over the columns that reach the IGL, on the curated strips; the area shares from outputs/quant/sections.csv; IGL area
    per mm as the curated IGL area over the pipeline's surface length for the same section (the curated flattening
    unrolled only 23.6 of s4_A's 28.5 mm of surface, which put that section's IGL at 107 um per mm against 73-95 for
    the other 10x sections). Labels only. -> OUT/curated_new_rule.csv (sections) and _stats.csv."""
    import figstyle as FS
    from scipy.stats import trim_mean
    cur = pd.read_csv(ROOT / "outputs/quant/sections.csv")
    rows = []
    for short in cur.section:
        Z = np.load(QL.F.OUT2 / f"{short}.npz")
        R = np.load(QL.FIX / f"{short}.npz")
        use = R["ok_new"] & ~R["geo"]
        step = QL.STEP * QL.um_scale(short)
        C = QL.column_layers(R["L_new"], Z["valid"], step)
        top = use & (C["lead"] >= 0) & (C["it"] > C["eb"])
        n = max(use.sum(), 1)
        rows.append(dict(section=short, EGL_thick_tm_um=trim_mean(((C["eb"] - C["lead"]) * step)[top], 0.1),
                         ML_thick_tm_um=trim_mean(((C["it"] - C["eb"]) * step)[top], 0.1),
                         counted_frac=top.sum() / n, complete_frac=(use & C["complete"]).sum() / n))
    keep = ["section", "animal", "genotype", "imaging", "IGL_area_per_mm", "EGL_area_frac", "ML_area_frac", "IGL_area_frac", "WM_area_frac"]
    d = cur[keep].merge(pd.DataFrame(rows), on="section")
    pip = pd.read_csv(ROOT / "outputs/pipeline/sections.csv").set_index("section")
    d["IGL_area_per_mm"] = [cur.set_index("section").loc[x, "IGL_area_mm2"] / pip.loc[x, "covered_mm"] * 1000 for x in d.section]
    d.to_csv(OUT / "curated_new_rule.csv", index=False)
    st = []
    for c in [c for c in d.columns if c not in keep[:4]]:
        am = d.groupby(["animal", "genotype", "imaging"], as_index=False)[c].mean()
        st.append(dict(measure=c, **FS.tests(am, c)))
    st = pd.DataFrame(st)
    st.to_csv(OUT / "curated_new_rule_stats.csv", index=False)
    return st


def main():
    REP.mkdir(parents=True, exist_ok=True)
    (REP / "img").mkdir(exist_ok=True)
    for p in FIG.glob("*.png"):
        shutil.copy(p, REP / "img" / p.name)
    for p in (FIG / "qc").glob("*.png"):
        shutil.copy(p, REP / "img" / p.name)
    sec = pd.read_csv(OUT / "sections.csv")
    st = pd.read_csv(OUT / "stats.csv")
    ml_st = pd.read_csv(OUT / "ml_stats.csv") if (OUT / "ml_stats.csv").exists() else pd.DataFrame()
    mlp = pd.read_csv(OUT / "ml_nuclei_per_section.csv") if (OUT / "ml_nuclei_per_section.csv").exists() else pd.DataFrame()
    frames = {c: (sec, c) for c in sec.columns}
    for c in ("ecc", "angle", "radial30", "neun_frac", "angle_egl", "minor", "elong_frac", "angle_elong", "radial_elong"):
        if c in mlp:
            frames[c] = (mlp, c)
    frames["minor_um"] = (mlp, "minor") if "minor" in mlp else None
    PIPE = SRC == "pipeline"
    order = lambda ms: st[st.measure.isin(ms)].set_index("measure").loc[[m for m in ms if m in set(st.measure)]].reset_index()
    t_size = stats_table(order(["EGL_thick_tm_um", "ML_thick_tm_um", "IGL_area_per_mm"] if PIPE else ["EGL_thick_um", "ML_thick_um", "IGL_thick_um"])
                         .pipe(lambda a: pd.concat([a, order(["layers_area_mm2", "EGL_area_frac", "ML_area_frac", "IGL_area_frac", "WM_area_frac"])])), frames)
    t_iegl = stats_table(order(["iEGL_thick_tm_um", "oEGL_thick_tm_um", "iEGL_frac", "oEGL_thick_tm_um_mid40", "oEGL_thick_tm_um_mid60", "EGL_thick_um", "ML_thick_um"] if PIPE else
                               ["iEGLp27_thick_tm_um", "oEGLp27_thick_tm_um", "iEGLp27_frac", "iEGLp27_60_frac", "EGL_thick_tm_um", "ML_thick_tm_um", "IGL_thick_tm_um"]), frames)
    t_int = stats_table(st[st.measure.str.endswith("rel_ML")], frames)
    t_ml = stats_table(ml_st[ml_st.measure.isin(["ecc", "elong_frac", "angle_elong", "angle", "angle_egl", "neun_frac", "minor_um"])], frames,
                       short=PIPE) if len(ml_st) else ""
    fr_c = {}
    if (OUT / "ml_nuclei_crops.csv.gz").exists() and len(mlp):     # 2017 whole sections + 2018 crops (the 2018 WT is only in the crops)
        import ml_nuclei_figures as MF
        both = pd.concat([mlp[mlp.imaging == "10x"], MF.per_section(pd.read_csv(OUT / "ml_nuclei_crops.csv.gz").assign(imaging="20x"))], ignore_index=True)
        fr_c = {f"pooledcrops_{c}": (both, c) for c in ("ecc", "elong_frac", "angle_elong", "neun_frac")}
        frames.update(fr_c)
    t_mlc = stats_table(ml_st[ml_st.measure.isin(list(fr_c))], fr_c) if len(ml_st) else ""
    geno = "\n".join(f"<tr><th scope=\"row\">{r.section}</th><td>{r.animal}</td><td class=\"{'wt' if r.genotype == 'WT' else 'ko'}\">{r.genotype}</td>"
                     f"<td>{r.imaging}</td><td>{r.px_um:.4f}</td><td>{r.counted_mm:.1f}</td></tr>" for r in sec.itertuples())
    t_check = stats_table(st[st.measure.isin(["EGL_thick_tm_um", "EGL_stain_thick_tm_um", "ML_thick_tm_um", "ML_stain_thick_tm_um",
                                               "IGLtop_depth_tm_um", "IGLtop_stain_depth_tm_um"])], frames)
    t_cols = stats_table(order(["counted_frac", "nocount_no_egl_frac", "nocount_no_igl_frac", "nocount_near_error_frac", "igl_bottom_unseen_frac",
                                "complete_frac", "IGL_thick_complete_tm_um", "IGL_area_per_mm", "EGL_area_per_mm", "ML_area_per_mm"]), frames)
    per = sec.merge(mlp[["section", "ecc", "elong_frac", "angle_elong", "neun_frac"]], on="section", how="left") if len(mlp) else sec
    t_sec = "\n".join(
        f"<tr><th scope=\"row\">{r.section}</th><td>{r.animal}</td><td class=\"{'wt' if r.genotype == 'WT' else 'ko'}\">{r.genotype}</td><td>{r.imaging}</td>"
        f"<td>{r.EGL_thick_tm_um:.1f}</td><td>{(r.iEGL_thick_tm_um if PIPE else r.iEGLp27_thick_tm_um):.1f}</td><td>{r.ML_thick_tm_um:.1f}</td><td>{(r.IGL_area_per_mm if PIPE else r.IGL_thick_tm_um):.1f}</td>"
        f"<td>{r.p27_iEGL_rel_ML:.2f}</td><td>{r.p27_IGL_rel_ML:.2f}</td><td>{_na(r.ecc, '.3f')}</td><td>{_na(r.angle_elong, '.1f')}</td><td>{_na(r.neun_frac, '.2f')}</td></tr>"
        for r in per.itertuples())
    t_litter, lnums = litter_table(sec) if PIPE else ("", {})
    data = dict(t_size=t_size, t_iegl=t_iegl, t_int=t_int, t_ml=t_ml, t_mlc=t_mlc, geno=geno, t_check=t_check, t_sec=t_sec, t_cols=t_cols,
                t_litter=t_litter)
    tpl = (Path(__file__).parent / TEMPLATE).read_text()
    for k, v in data.items():
        tpl = tpl.replace("{{" + k + "}}", v)
    # numbers quoted in the text
    nums = dict(lnums)
    pxs = pd.read_csv(ROOT / "outputs/px_scale/allen_fit_summary.csv") if (ROOT / "outputs/px_scale/allen_fit_summary.csv").exists() else None
    if pxs is not None:
        m = pxs.groupby(["animal", "imaging"]).scale_top5.mean().reset_index()
        nums["allen.s10"] = m[m.imaging == "10x"].scale_top5.mean()
        nums["allen.s20"] = m[m.imaging == "20x"].scale_top5.mean()
        nums["allen.rel10"] = QL.PX_TRUE["10x"] / QL.PX_BUILT["10x"] / nums["allen.s10"]
        nums["allen.rel20"] = 1 / nums["allen.s20"]
    for _, r in pd.concat([st, ml_st]).iterrows():
        for f in ("diff", "lo", "hi", "p", "diff_pooled", "p_pooled", "diff_10x", "p_10x"):
            if f in r and pd.notna(r[f]):
                nums[f"{r.measure}.{f}"] = r[f]
    if SRC == "pipeline":                                         # the same tests elsewhere: curated labels, one network for all
        curated_new_rule()
        for tag, f in (("cur", ROOT / "outputs/quant/stats.csv"), ("cur", ROOT / "outputs/quant/ml_stats.csv"),
                       ("curn", OUT / "curated_new_rule_stats.csv"), ("ens", ROOT / "outputs/pipeline_ens/stats.csv")):
            if f.exists():
                for _, r in pd.read_csv(f).iterrows():
                    for k in ("diff", "lo", "hi", "p", "p_10x", "diff_10x"):
                        if pd.notna(r.get(k)):
                            nums[f"{tag}.{r.measure}.{k}"] = r[k]
        cur = ROOT / "outputs/quant/ml_nuclei_per_section.csv"
        if cur.exists() and len(mlp):                            # nuclei per section, pipeline vs curated labels
            j = mlp.set_index("section").join(pd.read_csv(cur).set_index("section"), rsuffix="_cur", how="inner")
            nums["nucr.n"] = len(j)
            for c in ("ecc", "angle_elong", "neun_frac"):
                nums[f"nucr.{c}"] = float(np.corrcoef(j[c], j[f"{c}_cur"])[0, 1])
        nums["n.sections"] = len(sec)
        nums["n.mice"] = sec.animal.nunique()
        nums["counted.min"], nums["counted.max"] = sec.counted_frac.min(), sec.counted_frac.max()
        nums["err.total_mm"] = sec.err_um.sum() / 1000
        if len(mlp):
            for m in ("10x", "20x"):
                d = mlp[mlp.imaging == m]
                nums[f"nuc.{m}.n.min"], nums[f"nuc.{m}.n.max"] = d.n.min(), d.n.max()
                nums[f"nuc.{m}.pos.min"], nums[f"nuc.{m}.pos.max"] = d.n_pos.min(), d.n_pos.max()
    for k, (df, col) in [(k, v) for k, v in frames.items() if v is not None]:
        try:
            wt, ck, c20 = group_means(df, col)
            nums[f"{k}.wt"], nums[f"{k}.ko"], nums[f"{k}.k20"] = wt, ck, c20
        except Exception:
            pass
    if SRC == "pipeline":                                         # one row per measure: pipeline | curated labels | one network
        cmp_rows = []
        old = {"oEGL_thick_tm_um": "oEGLp27_thick_tm_um", "iEGL_thick_tm_um": "iEGLp27_thick_tm_um"}   # the other runs have the earlier split only
        for m in ("EGL_thick_tm_um", "ML_thick_tm_um", "IGL_area_per_mm", "oEGL_thick_tm_um", "iEGL_thick_tm_um", "EGL_area_frac",
                  "ML_area_frac", "IGL_area_frac", "WM_area_frac", "p27_iEGL_rel_ML", "NeuN_IGL_rel_ML", "DAPI_IGL_rel_ML",
                  "IGL_thick_complete_tm_um"):
            cells = []
            # curated labels: the pipeline's rule where it could be applied to them (curn), else the earlier report's (cur, marked)
            ctag = "curn." if f"curn.{m}.diff" in nums else "cur."
            for tag in ("", ctag, "ens."):
                key = "IGL_thick_tm_um" if (tag == "cur." and m == "IGL_thick_complete_tm_um") else (old.get(m, m) if tag else m)
                d, pv = nums.get(f"{tag}{key}.diff"), nums.get(f"{tag}{key}.p")
                mark = "†" if tag == "cur." and m in ("oEGL_thick_tm_um", "iEGL_thick_tm_um", "p27_iEGL_rel_ML", "NeuN_IGL_rel_ML", "DAPI_IGL_rel_ML") else ""
                mark += "‡" if tag and m in old and d is not None else ""
                cells.append(f"<td>{_f(d) if d is not None else '–'}{mark}</td><td class=\"{'' if pv is not None and pv < 0.05 else 'muted'}\">{_p(pv) if pv is not None else '–'}</td>")
            label, unit = NAMES[m]
            cmp_rows.append(f"<tr><th scope=\"row\">{html.escape(label)}{' (' + unit + ')' if unit else ''}</th>{''.join(cells)}</tr>")
        tpl = tpl.replace("{{t_cmp}}", "\n".join(cmp_rows))
    import re

    def sub(m):
        key, fmt = m.group(1), m.group(2) or ".1f"
        v = nums.get(key)
        if v is None or not np.isfinite(v):
            return "–"
        return format(v, fmt).replace("-", "\u2212")
    if (OUT / "ml_nuclei_crops.csv.gz").exists():                 # the 20x crops: mouse means, WT (1) and cKO (4)
        import ml_nuclei_figures as MF
        Pc = MF.per_section(pd.read_csv(OUT / "ml_nuclei_crops.csv.gz").assign(imaging="20x"))
        for col in ("ecc", "elong_frac", "angle_elong", "radial_elong", "neun_frac"):
            am = Pc.groupby(["animal", "genotype"])[col].mean().reset_index()
            nums[f"crops.{col}.wt"] = am[am.genotype == "WT"][col].mean()
            ko = am[am.genotype == "cKO"][col]
            nums[f"crops.{col}.komin"], nums[f"crops.{col}.komax"] = ko.min(), ko.max()
    tpl = re.sub(r"\{\{n:([A-Za-z0-9_.]+)(?:\|([^}]+))?\}\}", sub, tpl)
    left = re.findall(r"\{\{[^}]+\}\}", tpl)
    assert not left, left
    (REP / "index.html").write_text(tpl)
    print("report", REP / "index.html", len(tpl), "chars; images", len(list((REP / "img").glob("*.png"))))


if __name__ == "__main__":
    main()
