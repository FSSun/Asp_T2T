#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1) args[[1]] else "input_data"
output_dir <- if (length(args) >= 2) args[[2]] else "output"
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

data <- read_csv(file.path(input_dir, "C_source_data.csv"), show_col_types = FALSE)
tests <- read_csv(file.path(input_dir, "C_paired_tests.csv"), show_col_types = FALSE)
species_order <- tests$species
db_order <- c("RefSeq-only", "RefSeq+T2T26")
cols <- c("RefSeq-only" = "#678CA3", "RefSeq+T2T26" = "#CC947E")

data <- data %>% mutate(
  target_species = factor(target_species, levels = species_order),
  database = factor(database, levels = db_order)
)
tests <- tests %>% mutate(
  target_species = factor(species, levels = species_order),
  signif = case_when(
    is.na(BH_p) ~ "",
    BH_p < 0.001 ~ "***",
    BH_p < 0.01 ~ "**",
    BH_p < 0.05 ~ "*",
    TRUE ~ "ns"
  )
)
labels <- setNames(
  paste0(sub("Aspergillus ", "A. ", species_order),
         " (", tests$n[match(species_order, tests$species)], ")"),
  species_order
)

p <- ggplot(data, aes(database, correct_pct, fill = database, colour = database)) +
  geom_boxplot(
    data = filter(data, target_species %in% tests$species[tests$n > 1]),
    width = 0.48, outlier.shape = NA, alpha = 0.35, linewidth = 0.25
  ) +
  geom_point(size = 0.45,
             position = position_jitter(width = 0.06, height = 0, seed = 20261124),
             alpha = 0.8) +
  geom_segment(data = filter(tests, !is.na(BH_p)),
               x = 1, xend = 2, y = 105, yend = 105,
               inherit.aes = FALSE, linewidth = 0.2) +
  geom_text(data = tests,
            aes(x = 1.5, y = 111, label = signif),
            inherit.aes = FALSE, size = 1.9) +
  facet_wrap(~target_species, ncol = 5,
             labeller = labeller(target_species = labels)) +
  scale_fill_manual(values = cols) +
  scale_colour_manual(values = cols) +
  scale_x_discrete(labels = c("N", "T")) +
  scale_y_continuous(limits = c(0, 118), breaks = c(0, 50, 100)) +
  labs(x = NULL, y = "Correct-species assignment (%)") +
  theme_classic(base_family = "Arial", base_size = 6) +
  theme(
    panel.border = element_rect(fill = NA, linewidth = 0.3),
    axis.line = element_blank(),
    axis.text = element_text(colour = "black", size = 5.5),
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text = element_text(face = "italic", size = 5.7),
    strip.background = element_rect(fill = "white", linewidth = 0.3),
    legend.position = "none",
    panel.spacing = grid::unit(1.5, "mm"),
    plot.margin = margin(3, 3, 3, 3)
  )

ggsave(file.path(output_dir, "C_correct_species_assignment_by_genome.pdf"), p,
       width = 183, height = 100, units = "mm", device = cairo_pdf, bg = "white")
ggsave(file.path(output_dir, "C_correct_species_assignment_by_genome.png"), p,
       width = 183, height = 100, units = "mm", dpi = 600, device = ragg::agg_png, bg = "white")
write_csv(data, file.path(output_dir, "C_plot_data.csv"))
