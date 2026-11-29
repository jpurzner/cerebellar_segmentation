# Allen Developing Mouse Brain Atlas: P4 pilot

Goal: run our cerebellar layer segmentation on the Allen Developing Mouse Brain Atlas ISH images
(developingmouse.brain-map.org) and quantify each gene's expression per layer, starting at P4.

This folder holds the code. The data (crops, label set, cached API records) live in
`~/Dropbox/Q_research/py_projects/cerebellar_allen_p4` (override with `--out` / `--data`).

## What the atlas has at P4

Checked against the API on 2026-11-28:

- 2,141 sagittal ISH series (about 2,070 genes), 79 coronal ISH series, 378 sagittal Nissl series, 395 brains.
- Each brain was cut into 8 interleaved series (1 Nissl + 7 genes), one 20 um section in every 8. So a
  gene series is about 17-20 sections 160 um apart, from the lateral hemisphere to the midline. Every ISH
  section has a Nissl section of the same brain 20-80 um away.
- 0.99 um/px at full resolution (our 10x scans are 1.02 um/px).
- ISH signal is colorimetric BCIP/NBT (dark). Every ISH section also carries a yellow Feulgen-HP
  nuclear counterstain. The layers are visible in that counterstain even for genes with no
  cerebellar expression, so layers can be segmented on the ISH section itself.
- The P4 reference annotation goes only to ontology level 5: no cerebellum label as such, and no EGL / ML /
  PCL / IGL. That gap is what our segmentation fills.
- Not in the P4 set: Cdkn1b (p27), Rbfox3 (NeuN), Mki67, Ezh2, Car8, Ccnd1.

## Pipeline so far

| step | script | what it does |
|---|---|---|
| 1 | `download_p4.py` | Finds the P4 series for the genes in `markers.py`, plus the Nissl series of the same brains. Locates the cerebellum in every section and downloads full-resolution JPEG crops (quality 90). Writes `manifest.tsv` and one QC contact sheet per series. Resumable. |
| 2 | `make_label_set.py` | Picks 12 crops for hand labelling: 8 near-midline ISH (different brains and genes, Chat first), 2 lateral ISH and 2 Nissl. Writes TIFFs plus a rough prelabel. |
| 3 | `label_napari.py` | Opens one crop in napari, starting from saved labels or the prelabel. Ctrl-S, the Save button or closing the window saves to `label_set/labels/`. |
| check | `marker_check.py` | Runs the whole chain before any model exists: ISH signal inside a rough EGL mask against the rest of the tissue, per gene. |

- `allen_api.py` holds the API helpers, the pixel-to-reference transform, the P4 annotation and the crop logic.
- `stain.py` unmixes the yellow counterstain from the ISH signal (see below).

```bash
python3 download_p4.py                    # 22-gene pilot panel + Nissl: 672 crops, 1.4 GB, ~10 min
python3 make_label_set.py
python3 label_napari.py                   # list the label set
python3 label_napari.py Chat_3731         # label one crop
python3 marker_check.py
```

## Counterstain vs ISH signal (`stain.py`)

The layer mask must come from the counterstain only. If it comes from total stain density, a strongly
expressed gene pulls its own pattern into the mask. In the first marker check, Calb1 came out 5.5x
"EGL-enriched" because the densest pixels were its Purkinje band, and Mbp 18x because of its
white-matter cells.

In optical density the two stains have distinct colour vectors (normalised R, G, B), cosine about 0.73:

- yellow Feulgen counterstain: (0.14, 0.27, 0.95), measured on Chat;
- BCIP/NBT: (0.58, 0.64, 0.50), the same within +-0.03 across seven strongly expressed genes.

Least squares onto the two gives:

- a counterstain image that shows the layers the same way for every gene. It reads like a DAPI image
  and is the input for the segmentation model;
- an ISH image that is the gene's pattern: Calb1 Purkinje band, Mbp white-matter cells, Gdf10 Bergmann glia.

The ISH channel has a per-experiment background haze (Chat is not zero), so compare levels after
subtracting a per-section baseline.

## Marker check (2026-11-28, 22 genes, 2-5 sections each within 400 um of the midline)

ISH signal in the rough EGL mask (counterstain-only) / rest of the tissue:

- above 1, all 8 granule-lineage genes: Mycn 5.6, Neurod1 4.9, Cntn2 3.6, Barhl1 3.4, Nhlh1 3.1,
  Atoh1 2.9, Pax6 2.8, Zic1 1.75;
- below 1, all Purkinje, white-matter and DCN genes and the control: Calb1 0.17, Pcp2 0.23,
  Foxp2 0.78, Mbp 0.23, Olig2 0.55, Tbr1 0.24, Slc17a6 0.19, Chat 0.18;
- the exception: Gdf10 (Bergmann glia) 1.85. Its band lies against the inner edge of the EGL, and
  the 8 um-smoothed mask most likely takes some of it in.

So the chain (download, counterstain mask, ISH channel, per-compartment number) behaves. The real
numbers need the trained segmentation; "rest" here mixes every other layer with brainstem. Output is
in `marker_check.tsv` / `.jpg` under the data folder.

## How the cerebellum is located

Each section image has a 2-D alignment (`alignment2d`), and each series has a 3-D alignment to the
P4 reference space (`alignment3d`). For a pixel `p` in the section's own frame:

```
(u, v) = A2 @ p + t2        A2, t2 = tsv_00..03, tsv_04..05
w      = section_number * section_thickness
ref    = A3 @ (u, v, w) + t3     A3, t3 = tvr_00..08, tvr_09..11      (um; X anterior->posterior, Y dorsal->ventral, Z lateral->medial)
```

This matches the API's `image_to_reference` exactly. `cerebellum_box` maps a 32 px grid of the section
into reference space and looks up the P4 annotation (well-known file 263212138). The cerebellum is the
union of the level-5 labels isR, isA, r1R and r1A; the vermis sits under isA and the hemispheres under
r1A. The volume holds one hemisphere, so points past the midline are mirrored. The box is that region
plus 300 um, which takes in some brainstem; non-cerebellar tissue is labelled 0.

The download service wants `left` / `top` in slide pixels (section `x` / `y` plus the offset) and
`width` / `height` in pixels of the requested downsample level, and answers with a redirect.
`quality=100` is honoured and gives about 2x the bytes of quality 90.

## Linearization (`linearize.py`, `depth_profiles.py`)

This unrolls the cortex along the outer face of the EGL so the layers become horizontal bands. Each
crop becomes strips of (position along the surface) x (depth below it), at 2 um, holding the
counterstain, the ISH signal and RGB. It is a port of the core of `flatten.py` (branch
`atlas-labels-quant`, the P7 sections) with its parameters: fissure-midline cuts through fused EGL,
the outer contour of the cut tissue as the reference line, and columns as streamlines of the smoothed
depth field. It runs on what an Allen crop has before any trained model: tissue and the EGL candidate,
both from the counterstain.

Allen-specific parts:

- **Cerebellum mask.** The sections hold the whole brain. The tissue the line may run round is the
  main EGL pieces, plus the non-EGL tissue inside their convex hull that lines the EGL's inner face
  (EGL contact at least 25% of the best piece's), plus a 12 um rim outside it. Midbrain and brainstem
  pressed against the outer face of the EGL touch it along one side only and are left out. The hull
  cuts the cerebellum off the brainstem across the peduncle.
- **Thin rims are not cortex.** The counterstain EGL candidate stops a few um short of the tissue
  edge. Counted as cortex, that rim put cortex on both sides of the whole EGL, and the fissure finder
  cut along the entire EGL. Only non-EGL tissue thicker than 24 um (opened with a 12 um disk) is cortex.
- **Lumens stay open.** Only vessel-sized holes (<= 400 um2) are filled. Filled, the open lumen at a
  fissure base read as cortex ringed by EGL, and the cut looped round it.
- **Coverage.** Columns are kept where EGL lies within 20 um of their first EGL-or-cortex sample, with
  up to 40 um of meninges skipped (as in `flatten.coverage`) and gaps up to 200 um bridged. Strips
  shorter than 300 um, or whose columns reach a median under 100 um, are dropped (EGL-only slivers).
  The strip starts at its anterior (image-left) end.

`depth_profiles.py` pools every column of every strip on one depth axis that allows for EGL
thickness: fraction of the EGL from pia (0) to its bottom (1), then um below the EGL. It then plots
each gene's baseline-subtracted ISH signal on that axis, each row scaled to its own maximum.

```bash
python3 linearize.py --genes Atoh1 Calb1 Chat --midline-um 400   # -> <data>/linear/<id>.npz + QC .jpg
python3 depth_profiles.py                                         # -> <data>/depth_profiles.tsv / .jpg
```

### First run (2026-11-29: 22 marker genes, 87 sections within 400 um of the midline)

- All 87 linearized, with no errors. The main strip is a median 9.1 mm (about 11 mm of cortex per
  section including fissure-wall strips). In 11 sections the main strip is under 5 mm, because the
  cortex came out in two or more pieces (see the limitation below).
- EGL thickness over 332k columns: median 48 um (IQR 40-58).
- Depth profiles, with the Chat control subtracted, rows scaled to their own maximum, and fold over
  control in brackets:
  - **Outer EGL** (20-40% of the way into the EGL): Atoh1 (6x), Barhl1 (10x), Mycn (10x).
  - **Inner EGL** (70-100%): Nhlh1 (11x), Cntn2 (18x), Neurod1 (19x), Zic1 (9x; Zic1 is also in the IGL).
    The inner/outer EGL split comes out of the Allen data with no p27.
  - **Pax6** (5x) runs across the whole EGL and below.
  - **Purkinje layer**, 20-40 um below the EGL: Calb1 (25x), Foxp2 (8x), Pcp2 (3x).
  - **Bergmann glia**, 40-55 um below: Gdf10 (20x), Sox2 (3.5x).
  - **Deep tissue**: Olig2 (4x) and Pax2 (4x) run on into the white matter.
  - **Gabra6** is at the 2x cut-off, consistent with its onset after P4.
  - **Not above control** (under 2x Chat): Mbp, Gli1, Tbr1, Pvalb, Slc17a6. The DCN genes would need
    the core, which the 300 um columns do not reach.
- The unmixing leaves a small artifact that rises where the counterstain is sparse, just below the EGL.
  Row-scaled, it made Chat and every weak gene "peak" in the Purkinje layer. Hence the control
  subtraction and the 2x cut-off.

**Known limitation.** Where a gene's EGL signal swamps the counterstain (Neurod1 on the dorsal
surface), the EGL candidate drops out there, the hull cuts that surface off, and the cortex comes out
as two strips. The same root cause, EGL detection, sits under both this and the labelling work.
A trained segmentation, or the same brain's Nissl section registered to the ISH, fixes it at the source.

## Labelling conventions (P4)

Same label numbers as the main pipeline (see the top-level README). One P4 difference: neither the
counterstain nor Nissl separates inner from outer EGL. So paint the whole EGL as **3**, and use **2**
(iEGL) only where the inner zone is clearly visible. The split is then derived from depth within the
EGL and checked against Atoh1 / Mycn (outer) and Cntn2 / Nhlh1 (inner).

The prelabel marks tissue (1) and an EGL candidate (3). The candidate is the densest of three
nuclear-density classes, read from the unmixed counterstain (summed OD for Nissl). At P4 the fissures
are closed, so the EGL lining them lies far below the outer surface, and density separates EGL from IGL
where depth does not. Expect ventricle linings in class 3 as well. IGL, ML, PCL, white matter and nuclei
start unassigned.

## Next steps

1. Hand-label the 12 crops. Our P7 gold slide took about 10 h, but these are smaller and the EGL
   prelabel does the slowest ribbon.
2. Train or fine-tune the segmentation on the unmixed counterstain channel (Nissl: summed OD), using
   crops of many genes so it never sees the signal. Hold out crops by brain.
3. Measure per layer, from the ISH channel of `stain.py` (or Allen's own expression mask,
   `&view=expression`), the area fraction expressing and the baseline-subtracted mean signal.
4. Sanity check on the marker panel. Atoh1 / Mycn should fall in the outer EGL, Calb1 / Pcp2 / Foxp2
   in the PCL, Olig2 / Mbp in white matter, Tbr1 / Slc17a6 in the DCN, and Chat nowhere.
5. Scale up with `download_p4.py --all-genes`. The pilot averaged 16 crops per series and 2.1 MB per
   crop, about 1 s per crop with 4 threads. So all 2,141 P4 ISH series come to about 35k crops,
   ~75 GB at quality 90 and ~10 h; `--max-from-midline` or `--downsample 1` cut that.

## Prior work (for context)

Nobody we found has quantified Allen developmental ISH per cerebellar layer with a segmentation network.

- Kirsch et al. 2012 (PLoS Comput Biol) classified whole adult Allen cerebellum images by layer, with no EGL.
- SeBRe (Iqbal et al. 2019, Nat Mach Intell) segmented whole regions in developmental ISH including P4.
- DevCCF (Kronman et al. 2024) labels cerebellar layers only from P14.
- Possible validation sets: P7 Visium (Luo et al. 2021, GSE156633) and P7 Stereo-seq (Cheng et al. 2022).
