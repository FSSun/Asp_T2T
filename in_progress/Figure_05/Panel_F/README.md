# Figure 5F — representative *A. niger* Starship cargo

**Content and output.** Representative cargo maps labeled *A. niger*. The
current-composite crop is the verified figure appearance; it is not a
standalone rerender.

**Source inputs.** `selected_gene_sets_20250707.tsv`, `Aspergillus.insert.bed`
and the legacy `sub_gff3/` subset are copied from the handover `Figure3D-F`
folder. The staged renderer is filtered to the six element IDs visible in the
current crop.

**Taxonomy check required.** The visible element `navis0002-hap0028` maps to
`19AA0847-Ni_s00115` in the selected-gene table. This isolate was subsequently
reassigned from *A. niger* to *A. welwitschiae*. Confirm whether this cargo map
should remain under an *A. niger* heading, be relabeled, or be replaced before
release. No taxonomic changes were made to the source data.

**Code and status.** `code/plot_figure05F_cargo_candidates.R` adapts the legacy
R renderer to relative paths and the six visible element IDs. It was
syntax-checked but not executed because `genoPlotR` is not installed. Required
packages include `rtracklayer`, `dplyr`, `genoPlotR`, `stringr` and `tidyr`.
