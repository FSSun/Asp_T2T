# Reproduce Figure 5A from the filtered DIAMOND hit-count matrix.
# Run from this panel directory or from the repository root:
#   Rscript code/plot_figure05A.R
# Optional first argument: a rebuilt matrix from build_DIAMOND_hit_matrix.py.

script_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
panel_dir <- normalizePath(file.path(dirname(script_arg), ".."), mustWork = TRUE)
input_dir <- file.path(panel_dir, "input_data")
output_dir <- file.path(panel_dir, "output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

args <- commandArgs(trailingOnly = TRUE)
matrix_path <- if (length(args) >= 1L) args[[1L]] else file.path(
  input_dir, "DIAMOND_70identity_70dualcoverage_protein_matrix.tsv"
)
if (!grepl("^(/|[A-Za-z]:)", matrix_path) && !file.exists(matrix_path)) {
  matrix_path <- file.path(panel_dir, matrix_path)
}
matrix_path <- normalizePath(matrix_path, mustWork = TRUE)

suppressPackageStartupMessages({
  library(tidyverse)
  library(ComplexHeatmap)
})

filtered <- read.delim(matrix_path, row.names = 1, check.names = FALSE)
stopifnot(nrow(filtered) == 364L, ncol(filtered) == 26L)
stopifnot(!anyNA(filtered), all(as.matrix(filtered) >= 0))
strain_ids <- colnames(filtered)

# Preserve the sample order of the latest manuscript panel explicitly.
sample_order <- c(
  "19AA0653", "19AA0382", "22Z14730", "19AA0679", "21Z01953",
  "14Z02321", "21Z11876", "17Z32715", "16R08468", "19Z06518",
  "21Z08631", "21R00137", "21Z18711", "19Z10672", "19AA0419",
  "19AA0693", "19AA0854", "18Z12399", "19AA0327", "19AA0847",
  "19AA0888", "20Z22168", "19AA0610", "19AA0161", "20Z14564",
  "19Z08204"
)
stopifnot(length(sample_order) == 26L, setequal(sample_order, strain_ids))
mat <- t(as.matrix(filtered[, sample_order, drop = FALSE]))
storage.mode(mat) <- "numeric"

label_map <- read.delim(
  file.path(input_dir, "Af293_364_protein_label_map.tsv"),
  check.names = FALSE, stringsAsFactors = FALSE
)
stopifnot(all(c("Af293_protein_ID", "Figure5A_label") %in% names(label_map)))
stopifnot(nrow(label_map) == 364L, !anyDuplicated(label_map$Af293_protein_ID))
stopifnot(setequal(rownames(filtered), label_map$Af293_protein_ID))
display_labels <- label_map$Figure5A_label[
  match(rownames(filtered), label_map$Af293_protein_ID)
]
stopifnot(!anyNA(display_labels), !anyDuplicated(display_labels))

# The legacy annotation table is used only for the seven functional-category
# tracks; its historical copy-number columns are deliberately not read.
functional <- read.delim(
  file.path(input_dir, "Figure5A_functional_annotations.tsv"),
  check.names = FALSE, stringsAsFactors = FALSE
)
annotation_columns <- c(
  "Thermotolerance", "Cell wall composition", "Host immune resistance",
  "Toxins", "Nutrient uptake", "Stress response", "Allergens"
)
stopifnot(all(c("Figure5A_label", annotation_columns) %in% names(functional)))
stopifnot(!anyDuplicated(functional$Figure5A_label))
df_gene <- functional[
  match(display_labels, functional$Figure5A_label), annotation_columns,
  drop = FALSE
]
stopifnot(!anyNA(df_gene), all(as.matrix(df_gene) %in% c(0, 1)))

sample_meta <- read.csv(
  file.path(input_dir, "strain_vf_mt.csv"),
  check.names = FALSE, stringsAsFactors = FALSE
)
stopifnot(all(c("Node", "organism_name", "Sections") %in% names(sample_meta)))
df_sample <- sample_meta[match(sample_order, sample_meta$Node), , drop = FALSE]
stopifnot(nrow(df_sample) == 26L, !anyNA(df_sample$Sections))
df_sample$Splab <- stringr::str_extract(df_sample$organism_name, "[^_]+$")
stopifnot(!anyNA(df_sample$Splab))

cn_col <- circlize::colorRamp2(
  breaks = 0:4,
  colors = c("#CECCCC", "#FAE7CA", "#F0B573", "#D35C17", "#A50F15")
)

Sec_col <- c(
  "Fumigati" = "#7789AF", "Nigri" = "#D9D9D9",
  "Circumdati" = "#9A4D2A", "Nidulantes" = "#79AF7E",
  "Flavi" = "#9981B6", "Terrei" = "#E289B9",
  "Clavati" = "#7789AF", "Aspergillus" = "#7789AF",
  "Le" = "#7789AF", "Fe" = "#7789AF"
)
stopifnot(all(df_sample$Sections %in% names(Sec_col)))

sample_ha <- rowAnnotation(
  Species = anno_text(
    df_sample$Splab,
    just = "center",
    location = 0.5,
    width = unit(0.18, "in"),
    gp = gpar(
      fill = Sec_col[df_sample$Sections], col = "black",
      border = "black", fontsize = 5
    )
  ),
  show_annotation_name = FALSE
)

class_col <- c("0" = "white", "1" = "#FB9A99")
gene_ha <- HeatmapAnnotation(
  Thermotolerance = df_gene[["Thermotolerance"]],
  `Cell wall composition` = df_gene[["Cell wall composition"]],
  `Host immune resistance` = df_gene[["Host immune resistance"]],
  Toxins = df_gene[["Toxins"]],
  `Nutrient uptake` = df_gene[["Nutrient uptake"]],
  `Stress response` = df_gene[["Stress response"]],
  Allergens = df_gene[["Allergens"]],
  col = list(
    Thermotolerance = class_col,
    `Cell wall composition` = class_col,
    `Host immune resistance` = class_col,
    Toxins = class_col,
    `Nutrient uptake` = class_col,
    `Stress response` = class_col,
    Allergens = class_col
  ),
  show_legend = FALSE,
  simple_anno_size = unit(0.10, "in"),
  gap = unit(0.8, "mm"),
  annotation_name_side = "left",
  annotation_name_rot = 0,
  annotation_name_gp = gpar(fontsize = 7, fontface = "bold")
)

section_levels <- c(
  "Fumigati", "Nigri", "Nidulantes", "Terrei",
  "Circumdati", "Flavi", "Clavati", "Aspergillus"
)
section_lgd <- Legend(
  title = "Section",
  labels = section_levels,
  legend_gp = gpar(fill = Sec_col[section_levels]),
  grid_width = unit(3.5, "mm"),
  grid_height = unit(3.5, "mm"),
  labels_gp = gpar(fontsize = 7),
  title_gp = gpar(fontsize = 8, fontface = "bold")
)
class_lgd <- Legend(
  labels = "This class",
  legend_gp = gpar(fill = "#FB9A99"),
  grid_width = unit(3.5, "mm"),
  grid_height = unit(3.5, "mm"),
  labels_gp = gpar(fontsize = 7)
)

ht <- Heatmap(
  mat,
  name = "DIAMOND hit count",
  col = cn_col,
  cluster_rows = FALSE,
  cluster_columns = TRUE,
  clustering_distance_columns = "euclidean",
  clustering_method_columns = "complete",
  show_row_names = TRUE,
  show_column_names = FALSE,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 5),
  left_annotation = sample_ha,
  bottom_annotation = gene_ha,
  column_dend_height = unit(0.55, "in"),
  heatmap_legend_param = list(
    title = "DIAMOND hit count",
    at = 0:4,
    labels = c("0", "1", "2", "3", ">=4"),
    title_gp = gpar(fontsize = 8, fontface = "bold"),
    labels_gp = gpar(fontsize = 7),
    grid_width = unit(3.5, "mm"),
    grid_height = unit(3.5, "mm")
  )
)

render <- function() draw(
  ht,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  annotation_legend_list = list(section_lgd, class_lgd),
  merge_legends = TRUE,
  padding = unit(c(3, 3, 3, 3), "mm")
)

stem <- file.path(output_dir, "Figure05A_DIAMOND_hit_count_364_proteins")
grDevices::pdf(paste0(stem, ".pdf"), width = 12, height = 5.2, useDingbats = FALSE)
render()
grDevices::dev.off()
grDevices::png(paste0(stem, ".png"), width = 12, height = 5.2, units = "in", res = 350)
render()
grDevices::dev.off()
message("Wrote: ", stem, ".pdf and .png")
