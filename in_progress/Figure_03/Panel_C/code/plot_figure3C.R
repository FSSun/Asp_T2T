#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(readr); library(dplyr); library(stringr); library(ggplot2); library(scales)})

panel_dir <- normalizePath(".")
input_dir <- file.path(panel_dir, "input_data")
output_dir <- file.path(panel_dir, "output", "reproduced")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

manifest <- read_tsv(file.path(input_dir, "figure3_12_species_manifest.tsv"), show_col_types = FALSE)
target_species <- manifest$species_label
gain <- read_tsv(file.path(input_dir, "focus26_species_gain_summary_mean.tsv"), show_col_types = FALSE) %>%
  filter(event_type %in% c("gene_gain", "copy_gain"),
         str_replace(species, "Aspergillus ", "A. ") %in% target_species) %>%
  mutate(species_label = str_replace(species, "Aspergillus ", "A. "),
         event_label = recode(event_type, gene_gain = "Gene gain", copy_gain = "Copy gain"))

gain_order <- gain %>% filter(event_type == "gene_gain") %>% arrange(mean_plot_units) %>% pull(species_label)
gain$species_label <- factor(gain$species_label, levels = gain_order)
gain_cols <- c("Gene gain" = "#B66B4E", "Copy gain" = "#8E73A8")

p <- ggplot(gain, aes(mean_plot_units, species_label, fill = event_label)) +
  geom_col(position = position_dodge(width = .72), width = .62,
           colour = "#4A4A4A", linewidth = .16) +
  geom_text(aes(label = sprintf("%.0f", mean_plot_units)),
            position = position_dodge(width = .72), hjust = -.12, size = 2.6, family = "Arial") +
  scale_fill_manual(values = gain_cols, name = NULL) +
  scale_x_continuous(labels = comma, expand = expansion(mult = c(0, .16))) +
  labs(x = "Mean increased gene-copy units per strain", y = NULL) +
  theme_classic(base_size = 8.5, base_family = "Arial") +
  theme(text = element_text(family = "Arial", colour = "#000000"),
        legend.position = "bottom", axis.text.y = element_text(face = "italic", size = 7.5),
        axis.text.x = element_text(size = 7), axis.title.x = element_text(size = 8),
        legend.text = element_text(size = 7),
        panel.border = element_rect(fill = NA, colour = "#333333"),
        plot.margin = margin(3, 5, 3, 3, unit = "mm"))

ggsave(file.path(output_dir, "Figure3C_gene_copy_gain_180x120mm.pdf"), p,
       width = 180, height = 120, units = "mm", device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(output_dir, "Figure3C_gene_copy_gain_180x120mm.png"), p,
       width = 180, height = 120, units = "mm", dpi = 600, limitsize = FALSE)
