# Figure 5C — virulence-homolog density in and outside Starships

**Current panel.** Four groups are shown (*A. fumigatus*, *A. flavus*,
*A. niger* and other species), comparing the density of curated-set homologs
inside and outside Starship regions. The exact current panel is preserved in
`output/Figure05C_current_composite_crop.pdf`.

**Located legacy source.** The handover folder
`2-做图数据与代码/Figure3C` contains the original script, copied here as
`code/source_legacy_figure3C_original.R`, plus its five input tables. The
path-adapted candidate is `code/plot_figure05C_legacy_candidate.R`. This legacy
script calculates genomic ratios (Starship length/genome length and
virulence-gene length ratios) and is not the source for the current four-group
density plot. It also expects `protein_lengths_of_365virulence_genes.tsv`,
which is not present in this local handover folder. Do not use this legacy
script to claim reproduction of Figure 5C.

The current panel's aggregation table, statistical test inputs and exact
plotting script remain to be located. The staged handover inputs document the
older analysis, but do not recreate the current panel. Figure 5C is therefore
**not reproducible from the current folder yet**.
