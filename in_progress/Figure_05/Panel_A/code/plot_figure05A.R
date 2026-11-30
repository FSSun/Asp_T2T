### 基因拷贝数热图（横版）

script_arg <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
panel_dir <- normalizePath(file.path(dirname(script_arg), ".."), mustWork = TRUE)
input_dir <- file.path(panel_dir, "input_data")
output_dir <- file.path(panel_dir, "output")
setwd(input_dir)

library(tidyverse)
library(ComplexHeatmap)

plotdata <- read.csv(
  file = file.path(input_dir, "mat_strain_vf_cn_02_class_to_8_types_20241119.csv"),
  header = TRUE,
  row.names = 1
)

### 把 NA 改成 0
plotdata[is.na(plotdata)] <- 0

plotdata_cp <- plotdata[, -c(27:34)]

### 列名去掉 R 自动添加的首字母 X
colnames(plotdata_cp) <- substring(colnames(plotdata_cp), 2)

sample_order <- colnames(plotdata_cp)[
  c(10, 7, 26, 11, 22, 1, 24, 3, 2, 16, 23, 21, 25,
    18, 8, 12, 14, 4, 6, 13, 15, 20, 9, 5, 19, 17)
]

### 横版：样本放在行，基因放在列
mat_strain_vf_cn <- t(as.matrix(plotdata_cp[, sample_order]))

cn_col <- circlize::colorRamp2(
  breaks = 0:4,
  colors = c("#CECCCC", "#FAE7CA", "#F0B573", "#D35C17", "#A50F15")
)

### 样本物种与 Section 注释
mt <- read.csv(file.path(input_dir, "strain_vf_mt.csv"), header = TRUE)

df_sample <- mt %>%
  select(all_of(c("Node", "organism_name", "Sections")))
df_sample <- df_sample[match(rownames(mat_strain_vf_cn), df_sample$Node), ] %>%
  mutate(Splab = str_extract(organism_name, ".*_(\\w+)", group = 1))

Sec_col <- c(
  "#7789AF", "#D9D9D9", "#9A4D2A", "#79AF7E", "#9981B6",
  "#E289B9", "#7789AF", "#7789AF", "#7789AF", "#7789AF"
)
names(Sec_col) <- c(
  "Fumigati", "Nigri", "Circumdati", "Nidulantes", "Flavi",
  "Terrei", "Clavati", "Aspergillus", "Le", "Fe"
)

sample_ha <- rowAnnotation(
  Species = anno_text(
    df_sample$Splab,
    just = "center",
    location = 0.5,
    width = unit(0.18, "in"),
    gp = gpar(
      fill = Sec_col[df_sample$Sections],
      col = "black",
      border = "black",
      fontsize = 5
    )
  ),
  show_annotation_name = FALSE
)

### 基因功能分类注释
class_8_types <- read.csv(
  file = file.path(input_dir, "mat_strain_vf_cn_02_class_to_8_types_20241119.csv"),
  header = TRUE
)
class_8_types[is.na(class_8_types)] <- 0

df_gene <- class_8_types %>%
  select(
    Gene_name,
    theromotolerance,
    cell_wall,
    host_immuno_resistence,
    toxins,
    nutrient_uptake,
    stress_response,
    allergens,
    unknown
  ) %>%
  column_to_rownames(var = "Gene_name")
df_gene <- df_gene[colnames(mat_strain_vf_cn), , drop = FALSE]

class_col <- c("0" = "white", "1" = "#FB9A99")

gene_ha <- HeatmapAnnotation(
  Thermotolerance = df_gene$theromotolerance,
  `Cell wall composition` = df_gene$cell_wall,
  `Host immune resistance` = df_gene$host_immuno_resistence,
  Toxins = df_gene$toxins,
  `Nutrient uptake` = df_gene$nutrient_uptake,
  `Stress response` = df_gene$stress_response,
  Allergens = df_gene$allergens,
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

ht2 <- Heatmap(
  mat_strain_vf_cn,
  name = "Copy number",
  col = cn_col,
  cluster_rows = FALSE,
  cluster_columns = TRUE,
  show_row_names = TRUE,
  show_column_names = FALSE,
  row_names_side = "left",
  row_names_gp = gpar(fontsize = 5),
  left_annotation = sample_ha,
  bottom_annotation = gene_ha,
  column_dend_height = unit(0.55, "in"),
  heatmap_legend_param = list(
    title = "Copy number",
    at = 0:4,
    labels = c("0", "1", "2", "3", ">=4"),
    title_gp = gpar(fontsize = 8, fontface = "bold"),
    labels_gp = gpar(fontsize = 7),
    grid_width = unit(3.5, "mm"),
    grid_height = unit(3.5, "mm")
  )
)

pdf(file.path(output_dir, "Figure05A_gene_copy_number_heatmap_rerender.pdf"), width = 12, height = 5.2, onefile = TRUE)
draw(
  ht2,
  heatmap_legend_side = "right",
  annotation_legend_side = "right",
  annotation_legend_list = list(section_lgd, class_lgd),
  merge_legends = TRUE,
  padding = unit(c(3, 3, 3, 3), "mm")
)
dev.off()
