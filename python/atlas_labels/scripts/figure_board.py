"""
Figure selection board (2026-12-15): every candidate figure for the revision on one page, each with a choice (main /
supplement / response only / drop) and a note, saved in the artifact's database (collection "choices", one document
per figure id) so Claude can read the picks.

    python3 scripts/figure_board.py     # -> outputs/figure_board/index.html + img/*.jpg (web copies, <= 1600 px wide)
"""
import html
import json
import sys
from pathlib import Path

import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs/figure_board"
FIG = ROOT / "figures"


def entries():
    E = []
    add = lambda group, id_, path, title, cap: E.append(dict(group=group, id=id_, path=str(path), title=title, cap=cap))
    g = "Reviewer point 5"
    R = FIG / "response"
    add(g, "R5a", R / "R5a_neun_images.png", "R5a · NeuN in vivo",
        "WT and cKO from one slide: whole sections (NeuN, p27, DAPI) and the straight lobule 4/5 crops with their molecular-layer nuclei.")
    add(g, "R5b", R / "R5b_neun_layers.png", "R5b · NeuN by layer, layer size",
        "All 25 sections, 4 WT and 7 cKO mice, both litters: NeuN through the layers relative to the ML; EGL, ML and IGL size.")
    add(g, "R5c", R / "R5c_ml_nuclei_20x.png", "R5c · Molecular-layer nuclei, 20x",
        "Straight crops (top) and whole sections (bottom): NeuN+ share, eccentricity, share elongated, share radial; WT mouse vs 4 cKO mice.")
    add(g, "R5d", R / "R5d_radial_field.png", "R5d · Radial direction in curved cortex",
        "Laplace field lines define radial everywhere; elongation and angle to the field line in straight vs curved molecular layer.")
    add(g, "R5e", R / "R5e_metaneuron.png", "R5e · The average NeuN+ nucleus",
        "Core-ML NeuN+ nuclei turned into their radial frame: gallery, outlines, average nucleus per genotype and mouse, angle roses.")
    add(g, "R5e_neun", R / "R5e_metaneuron_neun.png", "R5e (alt) · Average NeuN signal",
        "The same average built from the NeuN signal alone.")
    add(g, "R5f", R / "R5f_radial_method.png", "R5f · How radial alignment is measured",
        "WT s1_3 and the most similar cKO section s3_1: every measured nucleus, a folium tip, field lines and the angle close-up.")
    g = "Layer segmentation examples"
    add(g, "seg20", FIG / "segmentation/layer_segmentation_examples.png", "Layers, 20x litter (s3_3 WT, s3_5 cKO)",
        "One slide; the WT and cKO sections closest to their genotype's mean layer sizes with few flattening errors. IF, layers, measured columns.")
    add(g, "seg10", FIG / "segmentation/layer_segmentation_examples_10x.png", "Layers, 10x litter (s5_G WT, s5_B cKO)",
        "The same rule applied to the 2017 litter imaged at 10x.")
    g = "Labelled ML nuclei, every 20x section"
    add(g, "sheet", R / "sections/ml_nuclei_all_sections.png", "All 14 sections",
        "Every measured nucleus of each section, coloured by angle to the radial direction (white: not elongated).")
    tab = R / "sections/ml_nuclei_sections.csv"
    if tab.exists():
        for r in pd.read_csv(tab).itertuples():
            add(g, f"sec_{r.section}", R / f"sections/ml_nuclei_{r.section}.png", f"{r.section} · {r.genotype}, mouse {r.mouse}",
                f"{r.measured:,} measured nuclei; {r.not_elongated:.0%} not elongated; of the elongated {r.radial_of_elong:.0%} radial, "
                f"{r.tangential_of_elong:.0%} tangential. Six 150 µm windows with every nucleus outlined.")
    g = "Layer quantification (automated pipeline)"
    Q = FIG / "quant_pipeline"
    for id_, t, c in (("Q1_layer_size", "Q1 · Layer size", "EGL and ML thickness and IGL area per mm of surface, WT vs cKO, both litters."),
                      ("Q1c_columns_measured", "Q1c · Columns measured", "Where along each section the thickness columns were measured."),
                      ("Q1s_column_thickness", "Q1s · Column thickness", "Thickness along the columns, per section."),
                      ("Q2_profiles_layer", "Q2 · Stain profiles by layer", "p27, NeuN and DAPI through the layers, each layer scaled to its thickness."),
                      ("Q2s_profiles_depth", "Q2s · Stain profiles by depth", "The same profiles against depth from the surface."),
                      ("Q3_layer_intensity", "Q3 · Stain intensity by layer", "Mean stain per layer relative to the ML."),
                      ("Q4_ml_nuclei", "Q4 · ML nuclei (20x)", "Nuclear shape and orientation of NeuN+ ML nuclei, 20x litter."),
                      ("Q5_inner_egl", "Q5 · Inner EGL", "The p27-positive inner EGL: thickness and share of the EGL.")):
        add(g, id_.split("_")[0], Q / f"{id_}.png", t, c)
    g = "NeuN call checks"
    C = R / "sparse_check"
    add(g, "neun_thr", C / "neun_threshold_distributions.png", "NeuN threshold distributions",
        "Corrected NeuN per nucleus by genotype, region and section, and every measure against the threshold (1.44 used).")
    add(g, "neun_local", C / "neun_local_s1_3.png", "Local NeuN correction, s1_3",
        "Calls before and after the local background correction in the dim stretches and an ordinary one.")
    add(g, "sparse", C / "sparse_ml_s1_3.png", "Dim NeuN stretches, s1_3",
        "Where the global threshold found almost no NeuN+ nuclei, with NeuN and DAPI at one display range.")
    return [e for e in E if Path(e["path"]).exists()]


def web_copy(src, dst, width=1600):
    im = Image.open(src)
    im = im.convert("RGB")
    if im.width > width:
        im = im.resize((width, round(im.height * width / im.width)), Image.LANCZOS)
    im.save(dst, quality=86, optimize=True)
    return im.width, im.height


def main():
    (OUT / "img").mkdir(parents=True, exist_ok=True)
    E = entries()
    for e in E:
        w, h = web_copy(e["path"], OUT / "img" / f"{e['id']}.jpg")
        e.update(src=f"img/{e['id']}.jpg", w=w, h=h, file=str(Path(e["path"]).relative_to(ROOT)))
        del e["path"]
    tpl = (Path(__file__).parent / "figure_board_template.html").read_text()
    data = json.dumps(E, ensure_ascii=False).replace("<", "\\u003c")
    (OUT / "index.html").write_text(tpl.replace("/*FIGS*/[]", data))
    print(len(E), "figures ->", OUT / "index.html")


if __name__ == "__main__":
    main()
