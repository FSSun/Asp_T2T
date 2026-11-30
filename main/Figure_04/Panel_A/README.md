# 4A

**Caption:** Figure 4. Expanded reference genome representation improves species-level classification of simulated Aspergillus reads. (A) Distribution of genus- and species-level classification outcomes for simulated fungal reads using RefSeq-only and RefSeq+T2T26 reference databases. Percentages are relative to all input fungal reads. (B) Species-level precision, recall, and F1 score for each of the 15 tested species. (C) Per-source-genome proportions of reads assigned to the correct species, stratified by species; numbers in parentheses give the number of independent test assemblies. Paired comparisons were performed only for species represented by multiple test assemblies; significance markers indicate adjusted tests as shown in the source analysis. (D–G) Read-level classification transitions between the two databases for A. fumigatus, A. lentulus, A. ochraceus, and A. niger, respectively. Outcome categories are correct species, incorrect species, unresolved within Aspergillus, and unclassified. The displayed incorrect-species lists show the leading misassignment destinations.

**Current composite output:** `Figure_PDFs_8figures_20261127/Figure_04_Simulated_species_identification.pdf`

**Candidate code/data source:** `output/Kraken2_primary137/`

**Reproduced source:** `input_data/All_samples_assignment_counts.csv` (137-genome pooled/technical-draw assignments) and `input_data/Species_TP_FP_FN_TN_PRF1.csv`. `code/plot_figure4_panel.R` is a portable adaptation of the reviewed 2026-11-24 plotting code with a panel selector.

**Run:** `Rscript code/plot_figure4_panel.R input_data output A`

**Audit status:** rerun completed. The genus/species composition and key proportions match panel A in the current composite. PDF/PNG outputs and `A_source_data.csv` are included. This is the 137-genome scope; do not substitute the earlier 163-genome outputs.
