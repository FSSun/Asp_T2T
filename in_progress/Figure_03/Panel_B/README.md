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

**Inputs and code:** the manifest, per-pair synteny-block tables, contig
length tables, and the per-isolate renderer are included here. The original
comparison workflow and matching editable V9 plots are documented in
`output/figure2c_26strain_synteny_20260812_v9_editable/` in the analysis
workspace; the archived manuscript composite is copied to this panel's
`output/` folder.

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

The renderer writes individual circles; the assembly script writes a
reconstructed, editable SVG in `output/reproduced/` and a PDF when CairoSVG is
available. The archived manuscript composite is preserved separately for
comparison. Tested R packages are circlize 0.4.17, viridisLite 0.4.3 and
svglite 2.2.2 (R 4.4.2).
