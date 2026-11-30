# 4D

**Caption:** Figure 4. Expanded reference genome representation improves species-level classification of simulated Aspergillus reads. (A) Distribution of genus- and species-level classification outcomes for simulated fungal reads using RefSeq-only and RefSeq+T2T26 reference databases. Percentages are relative to all input fungal reads. (B) Species-level precision, recall, and F1 score for each of the 15 tested species. (C) Per-source-genome proportions of reads assigned to the correct species, stratified by species; numbers in parentheses give the number of independent test assemblies. Paired comparisons were performed only for species represented by multiple test assemblies; significance markers indicate adjusted tests as shown in the source analysis. (D–G) Read-level classification transitions between the two databases for A. fumigatus, A. lentulus, A. ochraceus, and A. niger, respectively. Outcome categories are correct species, incorrect species, unresolved within Aspergillus, and unclassified. The displayed incorrect-species lists show the leading misassignment destinations.

**Current composite output:** `Figure_PDFs_8figures_20261127/Figure_04_Simulated_species_identification.pdf`

**Candidate code/data source:** `output/Kraken2_primary137/`

**Status:** current 137-genome input tables and standalone rerender located; underlying project lineage is `render_primary137.R` plus the current Sankey scripts.

`output/` contains a separate rerendered panel plus the complete current Figure 4 composite PDF for visual reference.

**Source data:** `input_data/paired_transition_counts.tsv` (read-ID matched RefSeq→RefSeq+T2T26 transitions for the 137-genome cohort) and `input_data/Source_prediction_counts_pooled.csv` (used to derive the three leading wrong-species assignments plus “Others”).

**Runnable code:** `code/plot_figure4_panels_DG_sankey.R`

**Run:** `Rscript code/plot_figure4_panels_DG_sankey.R input_data output D`

**Audit status:** rerun completed with current 137-genome inputs. Species is *A. fumigatus*. Flow totals and wrong-species-node marginals are checked against the input prediction table. PDF/600-dpi PNG and the derived Top3 table are included. This portable panel runner follows the current 137-cohort transformation and display logic from the project’s Sankey scripts.
