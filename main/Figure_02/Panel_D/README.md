# Figure 2D: assembly and annotation metrics

Shows five metrics for the 26 study strains: BUSCO completeness, genome size,
contig N50, total predicted proteins and annotated proteins. The tRNA metric
from the archived figure was removed to match the current Figure 2.

**Input:** `input_data/figure2_D_current_pdf_reverse_extracted.tsv`.

The 26 rows and displayed values were transcribed from the current Figure 2
PDF text layer. BUSCO, genome size and N50 match the archived assembly-stat
table; the protein-count columns intentionally preserve the updated values
shown in the current figure.

**Code:** `code/run_panel_D.R` calls the shared script at
`../../code/reproduce_current_figure2_AD.R`; it rebuilds all four panels as a
consistent set.

**Output:** `output/Figure2_panel_D.pdf`.
