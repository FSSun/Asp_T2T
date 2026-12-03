# Figure 3B publication-restyle inputs

- `individual_panels/*_circos.pdf`: 26 one-page vector panels copied from the
  validated V7 layout. These contain the existing pairwise synteny drawings;
  this package does not rebuild or reinterpret the alignments.
- `main12_manifest.tsv`: the 12 current main-panel pairs, in display order.
- `supplement14_manifest.tsv`: the previous 11-isolate supplement followed by
  19AA0382_Fu, 17Z32715_Fe, and 19AA0419_Fl.
- `contig_summary.tsv`: only the two contig counts needed to identify the outer
  contig bands during restyling; other analysis/QC columns were omitted.

The manifests retain sample IDs, corrected species labels, and reference
accessions only. Absolute server paths and unrelated manifest audit fields were
intentionally excluded. The union of the two manifests contains 26 unique
isolates and corresponds one-to-one with the 26 packaged vector panels.
