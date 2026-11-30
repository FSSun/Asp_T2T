# Figure 5B — Starship family and section distribution

**Content.** Tree/heatmap summary of Starship classes by taxonomic section and
family in the clinical isolate set.

**Inputs found.** The staged files include the legacy sample-ID list and
subtree, 435-genome element/family tables, section metadata and element
annotations. `output/source_legacy_26_starship_type_plot_v0.8.pdf` is the
standalone historical rendering found in the handover folder.

**Code.** `code/plot_figure05B_candidate.R` is a portable-path adaptation of
the historical tree/type script. It retains the full tree/family processing,
but the exact command and code state used to make the final compact 26-isolate
panel were not recovered. Therefore the current composite crop is the verified
visual reference; the legacy PDF and script are source candidates, not a
bit-for-bit reproduction.

**Run requirements.** R packages `ape`, `ggtree`, `dplyr`, `ggplot2`,
`ggnewscale`, `purrr` and `treeio` are required. The candidate was not run in
this staging pass.
