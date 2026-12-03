# Figure 3 — reference-genome comparison and gene-content gains

This directory is organized by the current figure content. Historical filenames
may still contain `Figure2A`–`Figure2D`; those are provenance names from an
earlier manuscript version, not the current figure numbering.

| Current panel | Content | Folder |
|---|---|---|
| 3A | Assembly metrics for 12 species | `Panel_A/` |
| 3B | Whole-genome synteny for the same 12 species | `Panel_B/` |
| 3C | Gene-presence and copy-number gains | `Panel_C/` |
| 3D | Functional composition of gains | `Panel_D/` |

The former read-classification panel is not part of this figure and is not
included here. Outputs copied from the manuscript source are kept separately
from outputs regenerated using the staged scripts.

## Provenance and checks

- A now compares species-matched NCBI/reference values as pairs. The latest
  renderer uses verified Table S4 contig N50 and contig counts, an exact
  two-sided sign-flip test of paired mean differences, and Holm correction
  across all four metrics. The gene-count test uses 10 complete pairs because
  two NCBI reference counts are unavailable; those missing values remain NA.
- A, C and D were originally rendered together by
  `shared_code/source_reformat_figure2_panels_20260914.R`. That file is kept
  for provenance only; use the panel-specific renderers in each panel folder.
- B uses the 12 matched study/reference pairs shown in the current main panel.
  The current publication-style composition is reproducible from the packaged
  V7 individual vector panels and curated manifests in `Panel_B/`; it changes
  presentation and supplement selection, not the underlying alignments. The
  earlier alignment-table renderer and archived composite are retained for
  provenance and comparison.
- Plot-level input tables are included. Large raw assemblies and full public
  GFF annotations are not duplicated; accession and source details are
  documented in the panel input tables/READMEs.
- Figure 3A's original unpaired Welch-test renderer is retained for
  provenance; its current paired statistics and rendering are defined in
  `Panel_A/code/current_paired/` and generated from the packaged pair-level
  input table.
- The other panel-specific statistical tests and plotting definitions follow
  their documented analysis workflows.
