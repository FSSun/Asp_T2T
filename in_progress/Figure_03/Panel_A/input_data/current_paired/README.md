# Figure 3A paired input

`Figure3A_paired_input.tsv` is the complete pair-level plotting table used by
the current renderer. Each row is one study isolate/reference pair and metric;
`NCBI` and `This_study` are the values compared, `difference` is
`This_study - NCBI`, and the species/accession fields document the match.

The table incorporates the verified Table S4 contig N50 and contig-count
metrics, the 12-pair genome-size mapping, and the available NCBI/study gene
counts. Missing NCBI gene counts for *A. creber* and *A. montevidensis* are
stored as NA, not zero. The analysis therefore uses 12 complete pairs for
genome size, contig N50, and contig count, and 10 complete pairs for predicted
gene count. The R script checks pair uniqueness, metadata consistency, stored
difference values, and these complete-pair counts before rendering.
