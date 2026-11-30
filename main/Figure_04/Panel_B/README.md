# 4B

**Caption:** Figure 4. Expanded reference genome representation improves species-level classification of simulated Aspergillus reads. (A) Distribution of genus- and species-level classification outcomes for simulated fungal reads using RefSeq-only and RefSeq+T2T26 reference databases. Percentages are relative to all input fungal reads. (B) Species-level precision, recall, and F1 score for each of the 15 tested species. (C) Per-source-genome proportions of reads assigned to the correct species, stratified by species; numbers in parentheses give the number of independent test assemblies. Paired comparisons were performed only for species represented by multiple test assemblies; significance markers indicate adjusted tests as shown in the source analysis. (D–G) Read-level classification transitions between the two databases for A. fumigatus, A. lentulus, A. ochraceus, and A. niger, respectively. Outcome categories are correct species, incorrect species, unresolved within Aspergillus, and unclassified. The displayed incorrect-species lists show the leading misassignment destinations.

**Current composite output:** `Figure_PDFs_8figures_20261127/Figure_04_Simulated_species_identification.pdf`

**Candidate code/data source:** `output/Kraken2_primary137/`

**Reproduced source:** `input_data/C_PRF1_one_vs_rest_accuracy.csv`, derived from the 137-genome benchmark. The current panel displays Precision, Recall and F1; the prior four-metric candidate also included Accuracy and is retained under `output/archive_unmatched_candidate/`, not used here.

**Runnable code:** `code/plot_figure4_panel_B_metrics.R`

**Run:** `Rscript code/plot_figure4_panel_B_metrics.R input_data output`

**Audit status:** rerun completed. The three metrics and species ordering match the current Figure 4B. PDF, 600-dpi PNG, and plot data are included. Required R packages: `readr`, `dplyr`, `tidyr`, `ggplot2`, and `ragg`.
