# Figure 3C — gene and copy-number gains

**Content:** species-level mean numbers of gene-presence gains and copy-number
gains in the study assemblies relative to the matched NCBI references.

**Inputs:** `input_data/focus26_species_gain_summary_mean.tsv` supplies the
reanalysed event summaries; `figure3_12_species_manifest.tsv` selects the 12
species displayed in the current figure.

**Code:** `code/plot_figure3C.R` recreates the panel-specific plot using the
archived event definitions, species filtering, ordering and visual settings.
The upstream multi-panel source is retained at
`../shared_code/source_reformat_figure2_panels_20260914.R` for provenance;
use the panel-specific renderer for reruns.

**Outputs:** `output/Figure3C_gene_copy_gain_180x120mm.pdf` and `.png` are the
archived panel files. Running the script writes separate copies under
`output/reproduced/`.

Run from this panel directory with `Rscript code/plot_figure3C.R`.

Tested with R 4.4.2, readr 2.2.0, dplyr 1.2.0, stringr 1.6.0 and ggplot2 4.0.2.
