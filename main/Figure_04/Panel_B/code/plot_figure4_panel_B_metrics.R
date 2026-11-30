#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1) args[[1]] else "input_data"
output_dir <- if (length(args) >= 2) args[[2]] else "output"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

metrics <- read_csv(file.path(input_dir, "C_PRF1_one_vs_rest_accuracy.csv"), show_col_types = FALSE) %>%
  filter(load == 10000) %>%
  pivot_longer(c(Precision, Recall, F1), names_to = "metric", values_to = "value")
species_order <- unique(metrics$species)
metrics <- metrics %>%
  mutate(
    species = factor(species, levels = rev(species_order)),
    metric = factor(metric, levels = c("Precision", "Recall", "F1")),
    database = factor(database, levels = c("RefSeq-only", "RefSeq+T2T26"))
  )

cols <- c("RefSeq-only" = "#678CA3", "RefSeq+T2T26" = "#CC947E")
p <- ggplot(metrics, aes(100 * value, species, colour = database)) +
  geom_line(aes(group = species), colour = "grey80", linewidth = 0.25, na.rm = TRUE) +
  geom_point(size = 0.85, na.rm = TRUE) +
  facet_wrap(~metric, nrow = 1) +
  scale_colour_manual(values = cols) +
  scale_y_discrete(labels = function(x) sub("Aspergillus ", "A. ", x)) +
  scale_x_continuous(limits = c(0, 100), breaks = c(0, 50, 100)) +
  labs(x = "Performance (%)", y = NULL, colour = NULL) +
  theme_classic(base_family = "Arial", base_size = 6) +
  theme(
    panel.border = element_rect(fill = NA, linewidth = 0.3),
    axis.line = element_blank(),
    axis.text = element_text(colour = "black", size = 5.5),
    axis.text.y = element_text(face = "italic"),
    strip.text = element_text(size = 5.3),
    strip.background = element_rect(fill = "white", linewidth = 0.3),
    legend.position = "bottom",
    legend.text = element_text(size = 5),
    legend.key.size = grid::unit(2.5, "mm"),
    plot.margin = margin(3, 3, 3, 3)
  )

ggsave(file.path(output_dir, "B_per_species_precision_recall_f1.pdf"), p,
       width = 118, height = 85, units = "mm", device = cairo_pdf, bg = "white")
ggsave(file.path(output_dir, "B_per_species_precision_recall_f1.png"), p,
       width = 118, height = 85, units = "mm", dpi = 600, device = ragg::agg_png, bg = "white")
write_csv(metrics, file.path(output_dir, "B_plot_data.csv"))
