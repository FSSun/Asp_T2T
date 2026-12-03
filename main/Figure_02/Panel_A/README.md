# Figure 2A: strain phylogeny and tissue source

Shows the phylogenetic order of the 26 study strains, with a point glyph for
the tissue source. The current labels for 19AA0610, 19AA0847 and 19Z08204 are
applied by the shared reproduction script without changing the archived
metadata.

**Inputs:** Newick tree, `StrainAllMetadata.rds`, taxonomy override table and
chromosome-reference labels in `input_data/`.

**Code:** `code/run_panel_A.R` calls the shared script at
`../../code/reproduce_current_figure2_AD.R`; it rebuilds all four panels as a
consistent set.

**Output:** `output/Figure2_panel_A.pdf`.
