#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(readr); library(dplyr); library(stringr); library(ggplot2); library(scales)})

panel_dir <- normalizePath(".")
input_dir <- file.path(panel_dir, "input_data")
output_dir <- file.path(panel_dir, "output", "reproduced")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

manifest <- read_tsv(file.path(input_dir, "figure3_12_species_manifest.tsv"), show_col_types = FALSE)
target_species <- manifest$species_label
gain <- read_tsv(file.path(input_dir, "focus26_species_gain_summary_mean.tsv"), show_col_types = FALSE) %>%
  filter(event_type == "gene_gain", str_replace(species, "Aspergillus ", "A. ") %in% target_species) %>%
  mutate(species_label = str_replace(species, "Aspergillus ", "A. "))
gain_order <- gain %>% arrange(mean_plot_units) %>% pull(species_label)

gene_fun <- read_tsv(file.path(input_dir, "focus26_species_gene_gain_function_summary_mean.tsv"), show_col_types = FALSE) %>%
  transmute(species, function_class, function_units = mean_function_units,
            function_pct = mean_function_pct, event_type = "gene_gain")
copy_fun <- read_tsv(file.path(input_dir, "focus26_species_copy_gain_function_summary_mean.tsv"), show_col_types = FALSE) %>%
  transmute(species, function_class, function_units = mean_function_units,
            function_pct = mean_function_pct, event_type = "copy_gain")
fun <- bind_rows(gene_fun, copy_fun) %>%
  mutate(species_label = str_replace(species, "Aspergillus ", "A. "),
         event_label = factor(recode(event_type, gene_gain = "Gene gain", copy_gain = "Copy gain"),
                              levels = c("Gene gain", "Copy gain"))) %>%
  filter(species_label %in% target_species)
fun$species_label <- factor(fun$species_label, levels = gain_order)
fun_order <- fun %>% group_by(function_class) %>%
  summarise(total = sum(function_units, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(total)) %>% pull(function_class)
fun_labels <- c(transporter = "Transporter", secondary_metabolism = "Secondary metabolism",
                cazyme = "CAZyme", protease = "Protease", secreted = "Secreted",
                membrane = "Membrane", stress_cellwall = "Stress / cell wall")
fun$function_label <- factor(fun$function_class, levels = fun_order, labels = fun_labels[fun_order])

p <- ggplot(fun, aes(function_label, species_label, size = function_units, colour = function_pct)) +
  geom_point(shape = 16, alpha = .92) +
  facet_wrap(~event_label, nrow = 1, scales = "free_x") +
  scale_size_area(max_size = 4.3, name = "Mean gene-copy units") +
  scale_colour_gradient(low = "#D7DDE5", high = "#6D8FBB", limits = c(0, 100),
                        oob = scales::squish, name = "Mean function (%)") +
  labs(x = NULL, y = NULL) + theme_classic(base_size = 7.2, base_family = "Arial") +
  theme(text = element_text(family = "Arial", colour = "#000000"),
        panel.border = element_rect(fill = NA, colour = "#333333", linewidth = .3),
        strip.background = element_blank(), strip.text = element_text(size = 8, face = "bold"),
        axis.text.y = element_text(face = "italic", size = 5.7),
        axis.text.x = element_text(angle = 50, hjust = 1, vjust = 1, size = 4.4),
        legend.position = "bottom", legend.direction = "horizontal",
        legend.text = element_text(size = 5.5), legend.title = element_text(size = 5.8),
        legend.box = "vertical", legend.box.spacing = grid::unit(0, "mm"),
        plot.margin = margin(2, 2, 2, 2, unit = "mm")) +
  guides(size = guide_legend(order = 1, nrow = 1),
         colour = guide_colourbar(order = 2, barwidth = grid::unit(18, "mm"),
                                  barheight = grid::unit(1.8, "mm")))

ggsave(file.path(output_dir, "Figure3D_functional_gain_80x120mm.pdf"), p,
       width = 80, height = 120, units = "mm", device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(output_dir, "Figure3D_functional_gain_80x120mm.png"), p,
       width = 80, height = 120, units = "mm", dpi = 600, limitsize = FALSE)
