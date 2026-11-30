# Figure 5D — representative *A. fumigatus* Starship cargo

**Content and output.** Representative cargo maps for *A. fumigatus*. The
current-composite crop is the verified figure appearance; it is not a
standalone rerender.

**Source inputs.** `selected_gene_sets_20250707.tsv`, `Aspergillus.insert.bed`
and the legacy `sub_gff3/` subset are copied from the handover `Figure3D-F`
folder. The staged renderer is filtered to the nine element IDs visible in the
current crop.

**Code and status.** `code/plot_figure05D_cargo_candidates.R` adapts the legacy
R renderer to relative input/output paths and the current panel's element set.
It was syntax-checked but not executed because `genoPlotR` is not installed in
the current R environment. Required packages include `rtracklayer`, `dplyr`,
`genoPlotR`, `stringr` and `tidyr`. Treat this as a source candidate pending a
render comparison.
