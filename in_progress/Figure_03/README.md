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

- A, C and D were originally rendered together by
  `shared_code/source_reformat_figure2_panels_20260914.R`. That file is kept
  for provenance only; use the panel-specific renderers in each panel folder.
- B uses the 12 matched study/reference pairs selected from the V9
  synteny-plot set. Its staged alignment tables and per-isolate renderings are
  in `Panel_B/`; the archived 4 × 3 composite is retained as the manuscript
  source output. A portable composition script is also provided.
- Plot-level input tables are included. Large raw assemblies and full public
  GFF annotations are not duplicated; accession and source details are
  documented in the panel input tables/READMEs.
- Statistical tests and plotting definitions in the panel scripts follow the
  archived source workflow; the scripts do not reinterpret the analyses.
