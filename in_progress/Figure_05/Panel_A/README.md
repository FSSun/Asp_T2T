# Figure 5A — virulence-associated copy-number heatmap

**Content.** Copy-number profiles of the curated 364-protein set across the 26
clinical study isolates, with sample section and functional-category
annotations.

**Inputs.** `mat_strain_vf_cn_02_class_to_8_types_20241119.csv` contains the
copy-number matrix and functional labels. `strain_vf_mt.csv` supplies sample
names, species and sections; it includes the taxonomic label updates from the
handover discussion.

**Code and run.** `code/plot_figure05A.R` is a portable adaptation of the
horizontal heatmap script from the legacy `Figure3A` folder. From this panel
directory, run:

```sh
Rscript code/plot_figure05A.R
```

The script was run successfully with R, `tidyverse`, `ComplexHeatmap` and
`circlize`. It writes `output/Figure05A_gene_copy_number_heatmap_rerender.pdf`.
The historical script is not duplicated here with its original personal
absolute path; its source remains in the project handover directory.

**Verification.** The portable rerender has the same 26-isolate matrix and
overall structure as the current panel. The current figure displays seven
functional annotation rows; the legacy input table has an additional `Unknown`
class, which the staged renderer omits to match the current panel. Compare the
rerender with `output/Figure05A_current_composite_crop.pdf` before release.
`output/source_legacy_heatmap_horizontal.pdf` is the archived standalone
historical render, not the current manuscript crop.
