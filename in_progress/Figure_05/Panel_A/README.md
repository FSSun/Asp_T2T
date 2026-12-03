# Figure 5A — DIAMOND hit-count heatmap

## What the panel shows

The panel displays the number of qualifying DIAMOND hits for 364 *A. fumigatus*
Af293 reference proteins across the 26 study isolates. “DIAMOND hit count” is
the plotted quantity; it is not a direct gene-copy-number estimate. The heatmap
uses the manuscript panel's existing isolate order, section colors, seven
functional annotation tracks, and 364-protein label set. The functional labels
are mapped to Af293 protein IDs in `input_data/Af293_364_protein_label_map.tsv`.
Nine historically ambiguous labels have explicit resolution notes in
`input_data/legacy_label_resolution.tsv`.

## Data and thresholds

The hit-level audit table contains DIAMOND alignments with amino-acid identity
at least 70%. A hit is counted only when both query and subject coverage are at
least 70%. Of 6,872 audited hits, 6,286 pass and 586 fail this dual-coverage
filter. The protein-by-isolate matrix retains all 364 reference proteins:
361 have at least one passing hit and three are all-zero rows. Heatmap colors
are displayed on a 0–4 scale, with values of four or more shown in the top bin.

`DIAMOND_identity70_coverage_audit.tsv` is the derived hit-level input used to
rebuild the matrix; `DIAMOND_coverage_summary.tsv` records per-isolate and total
QC counts. The full upstream DIAMOND search files and server-only source
proteomes are not included. Thus this package reproduces the dual-coverage
filter-to-matrix step from the saved audit table, but does not rerun the DIAMOND
search or independently recalculate protein coverage from raw alignments.

`Figure5A_functional_annotations.tsv` contains only the seven functional
annotation tracks shown in the panel. The legacy copy-number columns and the
legacy `unknown` category are not used in the updated plot. The old matrix
`mat_strain_vf_cn_02_class_to_8_types_20241119.csv` and the prior standalone
renders remain in this folder as historical comparison files; the updated
scripts do not read the old abundance matrix.

## Reproduce

From this panel directory, rebuild the matrix and render the figure:

```sh
python3 code/build_DIAMOND_hit_matrix.py
Rscript code/plot_figure05A.R
```

The rebuilt matrix is written to
`output/DIAMOND_70identity_70dualcoverage_protein_matrix_rebuilt.tsv`. To plot
that exact rebuild rather than the checked-in matrix, run:

```sh
Rscript code/plot_figure05A.R output/DIAMOND_70identity_70dualcoverage_protein_matrix_rebuilt.tsv
```

Dependencies: Python 3 standard library; R with `tidyverse`, `ComplexHeatmap`
and `circlize`. The figure uses Euclidean distance and complete-linkage
hierarchical clustering for the protein columns; the 26 isolate rows remain in
the explicit manuscript order stored in the plotting script. Outputs are
`output/Figure05A_DIAMOND_hit_count_364_proteins.pdf` and `.png` (350 dpi).

## Comparison with the previous release

The prior script plotted values from the legacy copy-number matrix and labeled
the scale “Copy number.” The updated script replaces only the plotted 364 × 26
abundance matrix with DIAMOND hit counts and relabels the scale accordingly.
The reference-protein set, isolate order, section annotation, functional
category tracks, colors, and broad heatmap layout are retained. Protein columns
are reclustered using the updated hit-count matrix, so their dendrogram and
left-to-right order can differ. Nine legacy labels were mapped to the resolved
Af293 protein IDs documented with the label-map inputs.

`output/Figure05A_DIAMOND_hit_count_364_proteins.pdf/.png` are standalone
rerenders from the updated code. The existing
`output/Figure05A_current_composite_crop.pdf/.png` is retained as the earlier
manuscript-artwork reference; it is not overwritten or presented as the new
DIAMOND result. This panel package does not replace or modify the submitted
composite Figure 5 artwork.
