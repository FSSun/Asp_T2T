# Figure 2 panels A-D: genome assembly summary

This package contains four standalone subfigure folders, their inputs, the
shared reproduction runner, the archived plotting source, and the regenerated
composite.

Run the shared script from this directory:

```sh
Rscript code/reproduce_current_figure2_AD.R
```

The shared runner recreates panels A-D together to keep sample order and style
consistent, then writes the composite to `output/Figure2_panels_A-D_reproduced.pdf`
and one PDF to each `Panel_X/output/` directory. The small wrapper in any panel's
`code/` folder calls the same shared runner.

## Panel contents

| Panel | Content | Inputs |
|---|---|---|
| A | Study-strain phylogeny and tissue-source symbols | Newick tree, strain metadata, current taxonomy overrides, chromosome reference labels |
| B | Telomeric-repeat tracks by chromosome and strain | Adjusted telomeric-repeat table |
| C | Mitochondrial size and circularity | Mitochondrial identification table |
| D | BUSCO, genome size, N50, total predicted proteins, annotated proteins | 26-row table transcribed from the current Figure 2 PDF |

## Provenance and verification

- The original 2024 R Markdown and helper functions are preserved under
  `source_template/`; the source Rmd is not edited in place.
- Species labels are overlaid for 19AA0610 (*A. aculeatinus*), 19AA0847
  (*A. welwitschiae*), and 19Z08204 (*A. creber*).
- Panel D's five displayed metrics are stored as a reproducible input table.
  BUSCO, genome size and N50 were checked against the archived assembly-stat
  table. The two protein-count columns were transcribed from the embedded text
  layer of the current Figure 2 PDF, because the older annotation tables produce
  different counts.
- The previous total-tRNA metric is omitted from both the input and the figure.
- The output includes 26 study strains and the current Figure 2 D values.

## Known differences from the artwork

- The archived R environment lacks `ggstar`; native ggplot2 point glyphs are
  used for the same tissue-source categories. The symbols are functionally
  equivalent but not pixel-identical to the original glyphs.
- The current Figure 2B artwork displays a tick at 50, while the archived Rmd
  labels the corresponding source scale at 0.5. The runner applies a 100-fold
  display conversion to match the visible artwork. This is inferred from the
  final figure; the exact updated authoring transformation/physical unit has
  not been recovered.
- The source-based output is a reproducible redraw, not a claim of pixel-level
  identity to the final Illustrator/PDF layout.

```text
DATA_STATUS: INFERRED (Figure 2D protein values reverse-extracted from PDF)
STYLE_STATUS: ESTIMATED
REPRODUCIBILITY_STATUS: PARTIAL
EXPORT_STATUS: NEEDS_JOURNAL_CHECK
INTEGRITY_STATUS: PASS_WITH_WARNINGS
```
