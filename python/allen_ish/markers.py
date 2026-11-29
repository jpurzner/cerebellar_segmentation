"""
Pilot gene panel: P4 cerebellar layer markers that have a sagittal P4 ISH series in the Allen
Developing Mouse Brain Atlas (checked against the API, 2026-11-28).

`expected` is the layer each gene is expected to mark at P4, taken from the cerebellar development
literature. These are what the pilot checks the segmentation against: if a layer mask is right,
each marker's signal should concentrate in its expected layer. They are expectations to verify,
not ground truth. Gabra6 and Mbp in particular switch on around P4-P7 and may be weak or absent.

Not available at P4 in the atlas: Cdkn1b (p27), Rbfox3 (NeuN), Mki67, Ezh2, Car8, Ccnd1, Ccnd2,
Fabp7, Wls, Aldh1l1.
"""

MARKERS = {
    # gene     : expected P4 compartment
    "Atoh1":   "oEGL (proliferating granule precursors)",
    "Mycn":    "oEGL (proliferating granule precursors)",
    "Gli1":    "oEGL and Bergmann glia (Shh-responsive)",
    "Barhl1":  "EGL and migrating granule cells",
    "Cntn2":   "iEGL (TAG-1, premigratory granule cells)",
    "Nhlh1":   "iEGL (postmitotic granule cells)",
    "Pax6":    "EGL and IGL (granule lineage)",
    "Zic1":    "EGL and IGL (granule lineage)",
    "Neurod1": "iEGL and IGL",
    "Gabra6":  "IGL (mature granule cells; onset near P5-P7)",
    "Calb1":   "Purkinje cells (PCL)",
    "Pcp2":    "Purkinje cells (PCL)",
    "Foxp2":   "Purkinje cells (PCL)",
    "Sox2":    "Bergmann glia (PCL) and white-matter astrocytes",
    "Gdf10":   "Bergmann glia (PCL)",
    "Pax2":    "interneuron precursors (white matter, ML)",
    "Pvalb":   "Purkinje cells, later ML interneurons",
    "Olig2":   "oligodendrocyte lineage (white matter)",
    "Mbp":     "myelin (white matter; early at P4)",
    "Tbr1":    "deep cerebellar nuclei (fastigial)",
    "Slc17a6": "deep cerebellar nuclei (glutamatergic)",
    "Chat":    "negative control (no cerebellar cortex expression)",
}
