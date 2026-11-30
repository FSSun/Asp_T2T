# Figure 5 — virulence-associated genes and Starship cargo

This folder follows the current eight-main-figure manuscript set in
`Figure_PDFs_8figures_20261127/`. The same analysis was called Figure 3A–G in
the legacy handover folder `2-做图数据与代码/Figure3A`–`Figure3G`; an
intermediate seven-main-figure PDF set labels the composite Figure 4. Staging
uses the current eight-figure number, Figure 5.

| Panel | Current content | Source traceability |
|---|---|---|
| 5A | Copy-number profiles for 364 curated virulence/fitness/resistance/biofilm-associated proteins across 26 study isolates | Matrix, corrected sample metadata and horizontal heatmap R code found; a portable rerender was tested |
| 5B | Starship distribution/classification by taxonomic section and family | Legacy tree, family tables and a 26-isolate PDF candidate found; exact renderer for the final compact panel remains unverified |
| 5C | Virulence-associated homolog density inside versus outside Starship regions across four groups | Original Figure3C handover script and its five input tables located and archived; they reproduce an older ratio analysis, not this density plot; exact current script/data summary remain missing |
| 5D–F | Representative Starship cargo maps for *A. fumigatus*, *A. flavus* and *A. niger* | Selected gene table, insertion BED, GFF subsets and a legacy renderer found; species-targeted portable candidates are staged but not rerun |
| 5G | Growth phenotypes at 37 °C and 48 °C | Both measurement tables and plotting scripts found; portable scripts were run |

`output/Figure05_Virulence_and_Starships_current_composite_reference.pdf` is the
current composite. Each panel folder also contains a vector crop from that PDF
(`*_current_composite_crop.pdf`), which preserves the exact displayed panel but
is a reference crop, not an independently regenerated result. Where separate
rerenders exist, they are labeled `rerender` or `candidate` and are not claimed
to be pixel-identical to the composite.

## Release and verification notes

- The source handover folder is titled `Figure3A`–`Figure3G`; do not use those
  historical numbers to identify panels in the current manuscript.
- Panel 5C is the main unresolved source gap. The handover directory contains
  the original Figure3C R script and inputs, but the script compares genomic
  ratios and does not generate the current four-group `Virulence Gene Density`
  plot. It references a protein-length table that is not in that local folder.
- Panel 5F requires a taxonomy-label check before release: the displayed
  `navis0002-hap0028` cargo record maps in the staged legacy table to
  `19AA0847-Ni_s00115`. That isolate was later reassigned to *A. welwitschiae*.
  No taxonomic relabeling was applied here; confirm whether the representative
  panel heading should remain *A. niger* or whether that record should be
  replaced/relabelled.
- The tree and cargo inputs contain project isolate identifiers. Review data
  sharing permissions and current taxonomy before publishing the staging tree.
