# Aspergillus T2T Genome Resources: Figure Code and Data

## 1. Introduction

This repository accompanies a study of high-quality, telomere-to-telomere (T2T) genome resources across clinical *Aspergillus* isolates. The analyses combine genome assembly and pangenome characterization with an evaluation of how adding T2T assemblies changes species-level read classification. Figure-specific folders provide plotting code, the derived input tables needed by that code, and saved outputs for the panels currently prepared for release.

The repository is being assembled panel by panel. It is therefore a **partial reproducibility package**, not yet a complete archive of every figure or the full upstream analysis pipeline. Each panel README states what was rerun, which data are included, and any remaining limitations.

## 2. Figures, data and code

| Manuscript figure | Panel(s) | Content | Current package status |
| --- | --- | --- | --- |
| Figure 2 | F–I | Pangenome summaries, including per-genome orthogroup classes and presence/absence patterns | Saved plotting tables, R code and standalone rerenders are included; OrthoFinder is not rerun |
| Figure 3 | A–D | Assembly metrics, whole-genome synteny, gene/copy gains and gain-function composition for 12 species | Inputs, panel-specific scripts and archived outputs staged under `in_progress/Figure_03/`; panel reruns tested; B composite PDF conversion remains environment-dependent |
| Figure 4 | A | Overall classification outcomes using the RefSeq-only and RefSeq+T2T26 databases | Rerun from the 137-genome cohort tables |
| Figure 4 | B–C | Species-level precision/recall/F1 and per-genome correct-species assignment | Rerun/reconstructed from audited 137-genome summary tables |
| Figure 4 | D–G | Read-assignment transitions for *A. fumigatus*, *A. lentulus*, *A. ochraceus* and *A. niger* | Rerun from the 137-genome transition and prediction tables |
| Figure 5 | A–G | Virulence-associated copy-number profiles, Starship classification/cargo, homolog density and growth phenotypes | Current composite and per-panel vector crops staged; A and G reruns tested; B and D–F are source candidates; exact C code/data are missing |
| Supplementary Figure S6 | A–B | Independent isolate-read validation using 66 public sequencing runs from 65 BioSamples | Rerun from summarized run/BioSample tables; raw reads are not included |
| Figure 3 | B | Twelve study-assembly/reference synteny comparisons | In progress: individual circles are available; final 4×3 assembly and final source checks remain |

Each panel is organized as `input_data/`, `code/`, and `output/`, with a panel README describing the figure, data, command, software requirements and audit status. The matching directory is named for the manuscript figure and panel, for example [`main/Figure_02/Panel_F`](main/Figure_02/Panel_F).

## 3. Repository structure

```text
main/
  Figure_02/Panel_F–Panel_I/
  Figure_04/Panel_A–Panel_G/
supplementary/
  Figure_S06/Panel_A–Panel_B/
in_progress/
  Figure_03/Panel_A–Panel_D/
  Figure_05/Panel_A–Panel_G/
```

The current layout is **one directory per subfigure panel**, rather than one shared directory for an entire composite figure. The `in_progress/` directory separates work that is not yet ready to treat as a reproducible release.

## 4. Requirements and quick start

R is required for the currently packaged plotting panels. The tested R version and package list are recorded in each panel README; dependencies are not yet consolidated into a single lockfile. To regenerate a panel, follow the command in its README from the repository root or the panel directory. For example:

```sh
cd main/Figure_02/Panel_F
Rscript code/plot_figure2_pangenome_panel.R input_data output F
```

This example uses saved, audited plotting tables. It regenerates the panel visualization but does not repeat upstream genome annotation or orthogroup inference.

## 5. Data and outputs

Panel input folders contain derived plotting tables selected to reproduce the displayed summaries. Output folders contain standalone panel renderings and, where useful for comparison, the current composite figure. Depending on the panel, outputs are provided as PDF, SVG and/or high-resolution PNG. A standalone rerender may reproduce the plotted values without being pixel-identical to the manuscript composite in typography or layout; panel-specific notes describe the level of verification.

Raw sequencing reads, genome assemblies, private cluster manifests and internal server-path catalogs are not included. Public accession information and data-use terms should be checked in the manuscript and its supplementary materials. Before redistribution, confirm that collaborator-created code and project-derived tables are cleared for release.

## 6. Citation and license

Please cite the accompanying manuscript once its final citation details are available. A software/data license has not yet been assigned; reuse and redistribution terms remain to be confirmed by the authors.

## 7. Release status

The current package contains 13 prepared panels (Figure 2F–I, Figure 4A–G and Supplementary Figure S6A–B), plus four in-progress Figure 3 panels and seven in-progress Figure 5 panels. Figure 3 A–D were matched by their content to current manuscript Figure 3; old Figure 2 labels remain only in source filenames. Figure 5A and 5G have tested rerenders; 5B and 5D–F remain source candidates, while 5C lacks its exact current plotting inputs/code. Figure 5F also needs a taxonomy-label check for one representative cargo element. These panels are not marked as release-ready. The root-level `STAGING_STATUS.tsv` summarizes the included panels and outstanding checks.
