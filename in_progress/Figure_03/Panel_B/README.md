# Figure 3B — whole-genome synteny

**Content:** representative whole-genome alignments between 12 study
assemblies and their species-matched NCBI reference assemblies. The labels and
sample/reference pairs, not historical figure numbers, define this panel.

**Pairs, in displayed order:**

1. 16R08468_Le / GCA_010724455.1 (*A. lentulus*)
2. 19AA0161_Ja / GCA_003184785.1 (*A. japonicus*)
3. 19AA0610_Ac / GCA_003184765.1 (*A. aculeatinus*)
4. 19Z06518_CL / GCA_000002715.1 (*A. clavatus*)
5. 19Z08204_Ve / GCA_021436935.1 (*A. creber*)
6. 20Z14564_Sy / GCA_001890705.1 (*A. sydowii*)
7. 21R00137_Te / GCA_000149615.1 (*A. terreus*)
8. 21Z08631_Mo / GCA_020826735.1 (*A. montevidensis*)
9. 21Z18711_Oc / GCA_004849945.1 (*A. ochraceus*)
10. 18Z12399_Ni / GCA_000002855.2 (*A. niger*)
11. 19AA0847_Ni / GCA_003344945.1 (*A. welwitschiae*)
12. 19AA0888_Tu / GCA_013340325.1 (*A. tubingensis*)

**Current publication-style outputs:** `output/publication_restyle/` contains
the 12-species main panel (150 × 117 mm) and a 14-isolate supplementary panel
(150 × 156 mm), each as vector PDF, editable SVG, and PNG preview. The main
panel uses the 12 pairs listed above. The supplementary panel retains the
previous 11-isolate set and adds 19AA0382_Fu, 17Z32715_Fe, and 19AA0419_Fl.

**Reproduction:** this style-only pipeline starts from the 26 packaged V7
individual vector circos PDFs, the curated main/supplement manifests, and the
displayed-contig counts in `input_data/publication_restyle/`. It reuses the
existing alignments and contig layout; no genome alignment is rerun. It
increases ribbon opacity, strengthens existing colors, alternates outer-band
lightness, adds dark contig outlines, and composes editable text labels. The
figure data and ordering are recorded in the two manifests.

Run from this panel directory with Python 3.10+ and the versions listed in
`code/publication_restyle/requirements.txt`:

```sh
python3 code/publication_restyle/restyle_figure3B_synteny.py
```

The earlier analysis-oriented renderer and composition workflow remain below
for provenance and comparison. They are not required to reproduce the current
publication-style outputs.

**Code/input comparison:** the older panel pipeline regenerated the 12 pairs
from staged synteny-block tables and then assembled them. The current restyle
pipeline instead starts from the final V7 individual vector PDFs to preserve
their validated orientation/layout exactly; only panel selection, labels,
styling, and the supplementary-panel membership changed. All 26 study/reference
pairs are packaged for reproducibility. The three taxonomic labels in this
panel are *A. aculeatinus*, *A. welwitschiae*, and *A. creber*; the isolate ID
`19Z08204_Ve` is retained as its sample identifier while its species label is
*A. creber*.

**Archived manuscript panel:** `output/Figure3B_synteny_12species_150x117mm.pdf`
and `.svg` are retained as historical source outputs, separate from the
publication-restyled versions.

The supplementary PDF in this package was regenerated from the code and
inputs. A later Illustrator-resaved PDF in the analysis workspace had a page
size inconsistent with the specified 150 × 156 mm canvas, so it was not used
as the reproducible output.

**Archived manuscript panel:** `output/Figure3B_synteny_12species_150x117mm.pdf`
and `.svg` are the 12-panel vector composite used as the source figure.

**Rerender:** from this panel directory, run:

```sh
Rscript code/plot_figure3B_12_species.R \
  --manifest input_data/figure3B_12_sample_manifest.tsv \
  --input-root input_data/alignments \
  --output-root output/current_panel_12_rerender \
  --sample-ids '16R08468_Le,19AA0161_Ja,19AA0610_Ac,19Z06518_CL,19Z08204_Ve,20Z14564_Sy,21R00137_Te,21Z08631_Mo,21Z18711_Oc,18Z12399_Ni,19AA0847_Ni,19AA0888_Tu' \
  --reference-order reverse --text-scale 1.8
python3 code/assemble_figure3B_12_species.py
```

The legacy renderer writes individual circles; the assembly script writes a
reconstructed, editable SVG in `output/reproduced/` and a PDF when CairoSVG is
available. The archived manuscript composite is preserved separately for
comparison. Tested R packages are circlize 0.4.17, viridisLite 0.4.3 and
svglite 2.2.2 (R 4.4.2).
