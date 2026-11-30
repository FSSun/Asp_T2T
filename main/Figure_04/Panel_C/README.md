# 4C

**Caption:** Figure 4. Expanded reference genome representation improves species-level classification of simulated Aspergillus reads. (A) Distribution of genus- and species-level classification outcomes for simulated fungal reads using RefSeq-only and RefSeq+T2T26 reference databases. Percentages are relative to all input fungal reads. (B) Species-level precision, recall, and F1 score for each of the 15 tested species. (C) Per-source-genome proportions of reads assigned to the correct species, stratified by species; numbers in parentheses give the number of independent test assemblies. Paired comparisons were performed only for species represented by multiple test assemblies; significance markers indicate adjusted tests as shown in the source analysis. (D–G) Read-level classification transitions between the two databases for A. fumigatus, A. lentulus, A. ochraceus, and A. niger, respectively. Outcome categories are correct species, incorrect species, unresolved within Aspergillus, and unclassified. The displayed incorrect-species lists show the leading misassignment destinations.

**Current composite output:** `Figure_PDFs_8figures_20261127/Figure_04_Simulated_species_identification.pdf`

**Candidate code/data source:** `output/Kraken2_primary137/`

**Reproduced source:** `input_data/C_source_data.csv` and `input_data/C_paired_tests.csv`, generated for the 137-genome cohort from pooled assignment counts and paired species-level tests.

**Runnable code:** `code/plot_figure4_panel_C_species_boxplots.R`

**Run:** `Rscript code/plot_figure4_panel_C_species_boxplots.R input_data output`

**Audit status:** rerun completed. Facet species order, sample counts, boxplots, and BH-adjusted significance labels correspond to the current Figure 4C. PDF, 600-dpi PNG, and plot data are included. The previous delta-plot candidate is archived separately and is not the current panel.
