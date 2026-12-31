# Automated layer segmentation and layer quantification (P7 Ezh2 cKO)

Code for the layer measurements of the P7 Ezh2 cKO cerebellum (p27 / NeuN / DAPI immunofluorescence), wild type
against Ezh2 cKO: layer thickness and area (EGL, its outer and inner parts, ML, IGL), stain intensity per layer, and
the shape and orientation of the nuclei in the molecular layer.

The measured results come from one automated pipeline, `scripts/cerebellum_pipeline.py`, with no hand edits to any
measured section. The curated label maps (stages 1–3 below) are used only to train and check its network.

This folder holds the code only. Its working copy, with the inputs and outputs (panoramas, label maps, flattened
strips, network weights, figures), is `~/Dropbox/Q_research/py_projects/cerebellar_atlas_labels`; each script's paths
point there and to `python/` of this repository (`SEG`). Every script starts with a docstring giving its purpose,
inputs, outputs and the decisions behind it.

## Sections, pixel sizes, genotypes

| set | sections | camera | µm / px |
|---|---|---|---|
| 2017 litter, 10x panoramas | s4_A, s4_C, s4_F, s5_A, s5_B, s5_C, s5_E, s5_F, s5_G, s6_C, s6_G | AxioCam MR3, 0.63× adapter | 1.0239 |
| 2018 litter, 20x panoramas | s1_2, s1_3, s1_4, s1_5, s2_1, s2_2, s2_3, s2_4, s2_5, s3_1, s3_2, s3_3, s3_4, s3_5 | AxioCam MR3, 0.63× adapter | 0.5119 |

25 sections from 4 WT and 7 cKO mice. Both sets come from the same Axio Imager.M2 (6.45 µm camera pixels /
(objective × 0.63)); `scripts/zvi_read.py` reads the `.zvi` metadata and `scripts/px_scale_check.py` checks the 10x
scale against nuclear texture and the Allen P7 atlas.

Genotypes follow the original analysis notebook (`R_projects/cerebellar_layer_quant/analysis/p27_NeuN_Ezh2_cko_2024_1_09.Rmd`):
10x mice A, B, E cKO and C, D, F, G WT (the section letter is the mouse); 20x slide position 1–5 cKO, cKO, WT,
cKO, cKO. `quant_layers.genotype()` encodes this.

## The pipeline (`cerebellum_pipeline.py`)

1. **Read** the stitched panorama, minus the camera offset.
2. **Network inputs** on a 4 µm grid (`seg_new.channels`).
3. **Layers** by a U-Net (`seg_unet.py`, trained by `seg_data.py` on the curated IF labels plus the Allen P7 Nissl
   layers of `allen_layers.py` / `allen_flatten.py`, with damage augmentation). Each section is segmented by the
   cross-validation network that held its mouse out.
4. **Clean**: sparse "EGL" to ML, meninges called ML removed, specks and crumbs dropped.
5. **Flatten** (`edu_flatten.flatten_core`, `walk.py`): one clockwise line along the outer face of the EGL, columns
   at right angles 2 µm apart, find-repair-repeat on the strip's error signs.
6. **Measure** per column (`quant_layers.column_layers`): EGL and ML thickness on columns that reach the IGL, IGL area
   per surface length, stains per layer, layer areas.
7. **Outer / inner EGL** (`egl_split.py`): one p27 boundary per column on the local p27 scale (ML 0, IGL 1), cut 0.5,
   solved along the surface. The edge of the tissue is labelled by `surface_labels.py` (pia, cut surface, torn EGL,
   pockets at the EGL/ML border). EGL cells on the pia are outer and EGL cells on the ML are inner; every column keeps
   at least one sample of each; columns at torn EGL are left out of the split measures.
8. **Stats**: each mouse is the mean of its sections; cKO − WT by least squares on mouse means with litter as a
   factor (`figstyle.tests`), with the pooled and 2017-only Welch tests beside it; the 2018 litter's single WT mouse
   against its cKO mice by Crawford–Howell (`ml_radial.crawford_howell`).

**ML nuclei** (`cerebellum_pipeline.py nuclei`, `ml_nuclei.py`): 20x only, Cellpose-SAM objects on DAPI
(`cellpose_ml.py`, run in its own venv) cut to the DAPI foreground; NeuN+ = NeuN above 1.44 × the local ML background
over 30% of the nucleus; shape and angle to the radial line through the ML (`ml_radial.py`, Laplace field), on the
core of the ML (`ml_core_orientation.py`). `stardist_ml.py` was the comparison.

```bash
python3 scripts/seg_data.py                                    # training data
python3 scripts/seg_unet.py train <fold>                       # each cross-validation fold
python3 scripts/cerebellum_pipeline.py run                     # read .. measure -> outputs/pipeline/<id>.npz, sections.csv
python3 scripts/surface_labels.py                              # edge labels and damage -> outputs/pipeline/surface/
python3 scripts/cerebellum_pipeline.py split                   # outer / inner EGL (egl_split run + stats)
python3 scripts/cerebellum_pipeline.py quant                   # tables for the figures -> outputs/pipeline/quant/
python3 scripts/cellpose_ml.py --plan <20x ids> && ~/envs/cellpose/bin/python scripts/cellpose_ml.py --run
python3 scripts/cerebellum_pipeline.py nuclei                  # ML nuclei
python3 scripts/ml_radial.py && python3 scripts/metaneuron.py collect
QUANT_SRC=pipeline python3 scripts/quant_figures.py            # Q1-Q3, Q5
QUANT_SRC=pipeline python3 scripts/ml_nuclei_figures.py        # Q4
python3 scripts/fig3_segmentation_insert.py                    # Figure 3 G-I
python3 scripts/supp_layer_measures.py                         # Figure 3-figure supplement 1
python3 scripts/neun_figure.py                                 # Figure 3-figure supplement 2 (+ eLife files)
python3 scripts/final_results.py                               # frozen copy + RESULTS.md with every tested number
```

Check sheets and review pages: `egl_split_check.py`, `egl_surface_check.py`, `egl_split_threshold.py`,
`neun_threshold_check.py`, `pipeline_page.py`, `quant_report.py`, and the `*_page.py` scripts with their
`*_template.html`. Reviewer-response figures: `response_neun.py`, `ml_radial.py`, `metaneuron_figure.py`,
`radial_method_figure.py`.

## NeuN at the inner EGL / ML junction (Figure 3—figure supplement 2 K–M)

Whether the NeuN+ cells at the base of the inner EGL line up along the ML border (20x litter; WT mouse vs cKO mice by
Crawford–Howell, and each cKO section against the WT section of its slide).

- `junction_neun.py`: the lower edge of the NeuN band per 12 µm block of flattened columns (half way from the band's
  peak to the ML level); unevenness = SD about its ±50 µm running median, noise from even / odd columns removed;
  DAPI and p27 edges as controls. Main measure.
- `junction_shape.py`: the 43 curated straight crops located in their panoramas (template matching over rotation);
  straight walls / folium tips / fissure bases by the curvature of the EGL/ML border. The curated crops are the
  comparison in the paper.
- `junction_closeups.py`: close-ups (windows chosen by rule) and a page on how the measure is made, plus a draft legend.
- Checks: `junction_edge_cell.py` (edge at 0.5 µm, roughness by scale), `junction_row.py` (porosity, gaps,
  lacunarity of the NeuN+ row), `junction_cells.py` (single nuclei as DAPI centres; Cellpose on the band is kept as a
  pilot record, it merged the dense EGL nuclei).

```bash
python3 scripts/junction_neun.py run && python3 scripts/junction_neun.py stats
python3 scripts/junction_shape.py locate && python3 scripts/junction_shape.py run && python3 scripts/junction_shape.py stats
python3 scripts/junction_closeups.py
python3 scripts/neun_figure.py                                 # supplement 2 with K-M
```

## Earlier stages (training labels and explorations)

1. **Allen reference**: `download_allen_nissl.py`, `allen_nissl_template.py`, `fit_p7_template.py`; Allen P7 layers
   and flattening `allen_layers.py`, `allen_flatten.py`.
2. **IGL repair**: `igl_detect.py`, `igl_gapfill.py` / `igl_gapfill_apply.py`, `igl_trace_apply.py`, `igl_finalize.py`,
   `folium_repair.py`; `final_labels.py` freezes the reviewed control label maps with a manifest.
3. **EGL repair and flattening**: `egl_repair.py`, `flatten.py`, `walk.py`, `shape_check.py`, `flat_fix.py`.
4. **First quantification** on the curated labels: `quant_layers.py`, `ml_nuclei_crops.py`.
5. **Shape model** (not used for measures): `shape_corpus.py`, `shape_atlas.py`, `shape_model.py`, `shape_fit.py`.
6. **Other slides**: EdU (`seg_edu.py`, `edu_flatten.py`, `edu_layers_p27.py`), H3K27me3 (`h3k27_layers.py`,
   `h3k27_flatten.py`, `h3k27_figures.py`).
7. **Purkinje cells** (shelved until calbindin staining): `purkinje*.py`.

Python 3 with numpy, scipy, pandas, scikit-image, tifffile, SimpleITK, matplotlib and PyTorch (the U-Net);
Cellpose 4 and StarDist in separate venvs (`~/envs/cellpose`, `~/envs/stardist`).
