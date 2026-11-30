# S6A

**Caption:** Fig. S6. Independent isolate-read validation of expanded Aspergillus reference databases. The first 10,000 native-length read pairs per run were streamed sequentially from ENA, filtered against GRCh38.p14, and classified with matched Kraken2 settings. The cohort comprised 66 runs, 65 BioSamples, and 13 species (Supplementary Tables S8 and S9). (A) Unweighted BioSample means for assignment categories relative to all input pairs; technical runs from one BioSample were pooled. Host-filtered pairs are shown separately. (B) RefSeq+T2T26 minus RefSeq-only paired changes in correct-species fraction among post-human-filtering pairs; small points are BioSamples and blue points are species means. The sequential sample is exploratory, without statistical testing or uniform ANI adjudication; two A. creber-cohort runs are labelled A. versicolor by ENA.

**Current composite output:** `submission_package_checked_20261127/Supplementary_Figures/Supplementary_Figure_S06.pdf`

**Source data:** `input_data/summary_by_species_database.tsv`, `input_data/per_biosample_assignment_summary.tsv`, and `input_data/C_paired_tests.csv` (used only to preserve the manuscript species order).

**Runnable code:** `code/plot_s6_66_isolate_validation.R`

**Run:** `Rscript code/plot_s6_66_isolate_validation.R input_data output A`

**Audit status:** rerun from the 66-run/65-BioSample summaries and visually checked against the current Supplementary Figure S6A. Individual PDF/PNG and the derived plotting table are included. The plot uses the summarized public run data; raw reads are not needed to reproduce this panel. Required R packages: `ggplot2`, `dplyr`, `tidyr`, `readr`, `scales`, `patchwork`, `cowplot`, and `ragg`.
