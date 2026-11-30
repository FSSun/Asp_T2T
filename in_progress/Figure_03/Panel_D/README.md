# Figure 3D — functional composition of gains

**Content:** functional classes represented among gene-presence and
copy-number gains, summarized as species-level means.

**Inputs:** the gene-gain and copy-gain functional summaries are in
`input_data/focus26_species_gene_gain_function_summary_mean.tsv` and
`input_data/focus26_species_copy_gain_function_summary_mean.tsv`. The gains
summary determines the displayed species order; the 12-species manifest
restricts the panel to the current comparison set.

**Code:** `code/plot_figure3D.R` recreates the archived dot plot and preserves
the original non-exclusive functional categories and encodings. The upstream
multi-panel source is retained at
`../shared_code/source_reformat_figure2_panels_20260914.R` for provenance;
use the panel-specific renderer for reruns.

**Outputs:** `output/Figure3D_functional_gain_80x120mm.pdf` and `.png` are the
archived panel files. Running the script writes separate copies under
`output/reproduced/`.

Run from this panel directory with `Rscript code/plot_figure3D.R`.

Tested with R 4.4.2, readr 2.2.0, dplyr 1.2.0, stringr 1.6.0 and ggplot2 4.0.2.
