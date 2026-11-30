# 2F

**Caption:** Figure 2. Genome assembly metrics, phylogenetic placement, and pangenome composition of clinical Aspergillus isolates. (A) Phylogenetic relationships among the 26 clinical isolates representing 15 Aspergillus species, with symbols denoting anatomical source. (B) Chromosome-level telomere profiles for the nuclear chromosomes of each isolate. Symbols indicate residual assembly gaps or missing telomeric ends; 15 isolates were assembled as gap-free T2T genomes. (C) Mitochondrial genome length and circularization status; complete circular mitochondrial genomes were recovered for 25 isolates. (D) Assembly and annotation metrics, including BUSCO completeness based on fungi_odb10, genome size, contig N50, total predicted protein number, and functionally annotated protein number. (E) Phylogenetic placement of the 26 clinical isolates among 1,182 publicly available Aspergillus genomes. Background shading denotes major taxonomic sections, branch colors indicate source category, and isolates generated in this study are marked. (F) Accumulation curves for total, core, and non-core HOGs across 100 randomized genome-addition orders. Thick lines indicate means and shading indicates 2.5th–97.5th percentile intervals. (G) Frequency distribution of HOGs across the 26 genomes and overall proportions of core, softcore, dispensable, and private HOGs. (H) Per-genome numbers of HOGs in the four frequency classes. (I) Presence–absence landscape of core, softcore, and dispensable HOGs; private HOGs are omitted from the heatmap.

**Current composite output:** `Figure_PDFs_8figures_20261127/Figure_02_Genome_assembly_and_pangenome.pdf`

**Source data:** `input_data/panel_a_accumulation_curves_100_replicates.tsv` and `panel_a_accumulation_curve_summary.tsv` (the other saved plot tables are included because the shared runner reads them before exporting a selected panel).

**Runnable code:** `code/plot_figure2_pangenome_panel.R`

**Run:** `Rscript code/plot_figure2_pangenome_panel.R input_data output F`

**Output:** standalone `Figure2_panel_F.pdf`, `.svg`, and 600-dpi `.png`. The runner uses audited saved tables and does not rerun OrthoFinder or resample the 100 accumulation orders. Required R packages: `data.table`, `ggplot2`, `cowplot`, and `scales`.

**Audit status:** rerun completed with R 4.4.2; the accumulation-curve pattern matches panel F in the current composite. The previous source export used G for this plot; the packaged copy maps it to the current manuscript label F. A full-figure composite PDF is retained in `output/` for visual reference. The standalone render is not claimed to be pixel-identical in layout/typography to the composite.
