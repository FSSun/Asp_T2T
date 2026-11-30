# Figure 3A — assembly metrics

**Content:** genome size, contig N50, number of contigs and predicted gene
counts, comparing 12 study assemblies with their species-matched NCBI
references.

**Inputs:** `input_data/figure3_12_species_manifest.tsv` selects the 12 matched
pairs; `figure2b_metrics_sample_labelled.tsv` contains the assembly metrics.
`figure3A_ncbi_gene_counts.tsv` records the NCBI GFF gene-feature counts used
by the archived renderer. The original workflow had no mapped GFF count for
the *A. creber* and *A. montevidensis* references, so their NCBI gene-count
values remain missing, matching the archived figure.

**Code:** `code/plot_figure3A.R` renders the panel from the staged inputs. It
retains the archived independent two-sided Welch t-tests (`t.test(value ~
source)`) and the original visual settings. The upstream multi-panel source is
also retained at `../shared_code/source_reformat_figure2_panels_20260914.R`
for provenance; use the panel-specific renderer for reruns.

**Outputs:** `output/Figure3A_assembly_metrics_50x130mm.pdf` and `.png` are the
archived panel files. Running the script writes separate copies under
`output/reproduced/`.

Run from this panel directory with `Rscript code/plot_figure3A.R`.

Tested with R 4.4.2, readr 2.2.0, dplyr 1.2.0, tidyr 1.3.2 and ggplot2 4.0.2.
