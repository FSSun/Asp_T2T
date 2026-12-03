# Figure 3A — paired assembly metrics

**Current renderer:** use `code/current_paired/plot_figure3A_paired.R` for the
current figure. It plots within-species pairs between each NCBI reference and
the corresponding study assembly, with gray lines connecting the same pair.
It uses a two-sided exact sign-flip test based on the absolute paired mean
difference, followed by Holm correction across the four metrics. The plotted
labels show the Holm-adjusted P values.

**Current sample counts and results:**

| Metric | Complete pairs | Holm-adjusted P |
|---|---:|---:|
| Genome size | 12 | 0.183 |
| Contig N50 (Mb) | 12 | 0.00391 |
| Number of contigs | 12 | 0.00391 |
| Number of genes | 10 | 0.908 |

NCBI gene counts for *A. creber* and *A. montevidensis* are unavailable and
remain NA; they are not treated as zero or included in the gene-count paired
test. The study gene counts remain visible for those two isolates in the
distribution plot, while paired lines and the statistical test use the 10
complete gene-count pairs.

**Inputs:** `input_data/current_paired/Figure3A_paired_input.tsv` is the
curated, pair-level source table. It incorporates the verified Table S4 contig
N50/contig counts, the 12-pair genome-size mapping, and available gene counts.
The script validates accession/species consistency, difference values, and
expected complete-pair counts before plotting. No manuscript workbook or
absolute local/server path is required to rerun it.

**Outputs:** `output/current_paired/` contains the vector PDF, editable SVG,
600-dpi PNG preview, source-data TSV, and paired-statistics TSV. Run from this
panel directory with:

```sh
Rscript code/current_paired/plot_figure3A_paired.R
```

Tested with the versions listed in
`code/current_paired/requirements.txt`.

**Historical code/data:** `code/plot_figure3A.R` and the original files in
`input_data/` retain the archived unpaired Welch-test renderer. The intermediate
contig-only Welch-test iteration is superseded by the paired analysis and is
not required to reproduce the current Figure 3A.
