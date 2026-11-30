#!/usr/bin/env Rscript

# Native-length streaming pilot (66 completed third-party runs):
# species assignment composition and paired database differences.

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(scales)
  library(patchwork)
  library(cowplot)
})

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1) args[[1]] else "input_data"
out_dir <- if (length(args) >= 2) args[[2]] else "output"
selected_panel <- if (length(args) >= 3) toupper(args[[3]]) else "ALL"
if (!selected_panel %in% c("ALL", "A", "B")) stop("selected_panel must be ALL, A, or B")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
species_path <- file.path(input_dir, "summary_by_species_database.tsv")
biosample_path <- file.path(input_dir, "per_biosample_assignment_summary.tsv")
stopifnot(file.exists(species_path), file.exists(biosample_path))

species_summary <- read_tsv(species_path, show_col_types = FALSE)
biosample <- read_tsv(biosample_path, show_col_types = FALSE)

db_order <- c("RefSeq", "RefSeq_T2T26")
db_labels <- c(RefSeq = "RefSeq", RefSeq_T2T26 = "RefSeq+T2T26")
# Reuse the exact order from the main Figure C / Supplementary Figure S2 in
# “高质量基因组对曲霉物种识别的提升”. The order is defined in that figure's
# paired-test table; this pilot omits any species not represented in its cohort.
canonical_order_path <- file.path(input_dir, "C_paired_tests.csv")
canonical_species_order <- read_csv(canonical_order_path, show_col_types = FALSE) %>%
  pull(species) %>%
  sub("^Aspergillus ", "Aspergillus_", .)
observed_species <- unique(species_summary$Target_species)
species_top_to_bottom <- canonical_species_order[
  canonical_species_order %in% observed_species
]
stopifnot(setequal(observed_species, species_top_to_bottom))
# Discrete y scales draw the first factor level at the bottom, so reverse the
# canonical top-to-bottom order for both panels.
species_levels <- rev(species_top_to_bottom)
species_labels <- setNames(
  paste0("A. ", sub("^Aspergillus_", "", species_levels)),
  species_levels
)

# Panel A: mean composition across BioSamples. Runs from the same BioSample are
# pooled first, so a technical duplicate does not receive extra weight.
panel_a <- biosample %>%
  mutate(
    Host_filtered_fraction_all_input = Host_removed_units / Input_units,
    Database = factor(Database, levels = db_order),
    Target_species = factor(Target_species, levels = species_levels)
  ) %>%
  group_by(Target_species, Database) %>%
  summarise(
    Correct = mean(Correct_species_fraction_all_input),
    Wrong = mean(Wrong_species_fraction_all_input),
    Higher_rank = mean(Higher_rank_unresolved_fraction_all_input),
    Unclassified = mean(Unclassified_fraction_all_input),
    Host_filtered = mean(Host_filtered_fraction_all_input),
    N_biosamples = n(),
    .groups = "drop"
  ) %>%
  pivot_longer(
    c(Correct, Wrong, Higher_rank, Unclassified, Host_filtered),
    names_to = "Assignment", values_to = "Fraction"
  ) %>%
  mutate(
    Assignment = factor(
      Assignment,
      levels = c("Correct", "Wrong", "Higher_rank", "Unclassified", "Host_filtered"),
      labels = c("Correct species", "Wrong species", "Higher-rank unresolved", "Unclassified", "Host-filtered")
    ),
    Database_label = factor(db_labels[as.character(Database)], levels = unname(db_labels))
  )

stopifnot(all(abs(
  panel_a %>% group_by(Target_species, Database) %>% summarise(total = sum(Fraction), .groups = "drop") %>% pull(total) - 1
) < 1e-8))
if (selected_panel %in% c("ALL", "A")) {
  write_tsv(
    panel_a %>% arrange(Target_species, Database_label, Assignment),
    file.path(out_dir, "Figure_streaming_pilot_66_panelA_composition_plot_data.tsv")
  )
}

palette <- c(
  "Correct species" = "#8FB5A0",
  "Wrong species" = "#D19B86",
  "Higher-rank unresolved" = "#A8A0B8",
  "Unclassified" = "#D5D7D8",
  "Host-filtered" = "#575757"
)

p_a <- ggplot(panel_a, aes(x = Fraction, y = Target_species, fill = Assignment)) +
  geom_col(width = 0.72, colour = "white", linewidth = 0.16) +
  facet_grid(. ~ Database_label) +
  scale_fill_manual(values = palette, drop = FALSE) +
  scale_x_continuous(
    limits = c(0, 1), breaks = seq(0, 1, 0.25), labels = percent_format(accuracy = 1),
    expand = c(0, 0)
  ) +
  scale_y_discrete(labels = species_labels) +
  labs(x = "Input read pairs (%)", y = NULL, fill = NULL) +
  theme_classic(base_family = "Arial", base_size = 8) +
  theme(
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.35),
    axis.line = element_blank(),
    axis.text = element_text(colour = "black"),
    axis.text.y = element_text(face = "italic", size = 7.5),
    axis.title.x = element_text(colour = "black", margin = margin(t = 4)),
    strip.background = element_rect(fill = "white", colour = "black", linewidth = 0.35),
    strip.text = element_text(colour = "black", face = "plain", size = 8),
    panel.grid = element_blank(),
    legend.position = "bottom",
    legend.direction = "horizontal",
    legend.box = "horizontal",
    legend.text = element_text(colour = "black", size = 7.5),
    legend.key.size = grid::unit(3.5, "mm"),
    plot.margin = margin(4, 5, 2, 4)
  )

# Panel B: one paired RefSeq-vs-RefSeq+T2T26 delta per BioSample, after pooling
# any multiple technical runs belonging to the same BioSample. No inferential
# tests or confidence intervals are shown for this sequential pilot subset.
panel_b <- biosample %>%
  select(BioSample, Target_species, Database, Correct_species_fraction_post_human) %>%
  pivot_wider(names_from = Database, values_from = Correct_species_fraction_post_human) %>%
  filter(!is.na(RefSeq), !is.na(RefSeq_T2T26)) %>%
  mutate(Delta_pp = 100 * (RefSeq_T2T26 - RefSeq))

delta_summary <- panel_b %>%
  group_by(Target_species) %>%
  summarise(Mean_delta_pp = mean(Delta_pp), N_biosamples = n(), .groups = "drop")
panel_b <- panel_b %>% mutate(Target_species = factor(Target_species, levels = species_levels))
delta_summary <- delta_summary %>% mutate(Target_species = factor(Target_species, levels = species_levels))
if (selected_panel %in% c("ALL", "B")) {
  write_tsv(
    panel_b %>% arrange(Target_species),
    file.path(out_dir, "Figure_streaming_pilot_66_panelB_biosample_deltas_plot_data.tsv")
  )
}

delta_range <- range(panel_b$Delta_pp, na.rm = TRUE)
x_left <- min(-5, floor(delta_range[1] / 5) * 5 - 2)
x_right <- ceiling(delta_range[2] / 5) * 5 + 12
mean_points <- delta_summary %>% mutate(label_x = x_right - 1.5)

p_b <- ggplot(panel_b, aes(x = Delta_pp, y = Target_species)) +
  geom_vline(xintercept = 0, colour = "#909090", linewidth = 0.4, linetype = "dashed") +
  geom_point(
    position = position_jitter(height = 0.12, width = 0, seed = 20261127),
    size = 1.25, alpha = 0.55, colour = "#AAB9C1"
  ) +
  geom_point(
    data = delta_summary,
    aes(x = Mean_delta_pp, y = Target_species),
    inherit.aes = FALSE, size = 2, colour = "#678CA3"
  ) +
  geom_text(
    data = mean_points,
    aes(x = label_x, y = Target_species, label = paste0("n=", N_biosamples)),
    inherit.aes = FALSE, hjust = 1, size = 2.5, family = "Arial", colour = "black"
  ) +
  scale_y_discrete(labels = species_labels, drop = FALSE) +
  scale_x_continuous(limits = c(x_left, x_right), breaks = pretty(c(x_left, x_right), n = 6), expand = c(0, 0)) +
  labs(
    x = expression(Delta * " correct-species assignment (percentage points)"),
    y = NULL
  ) +
  theme_classic(base_family = "Arial", base_size = 8) +
  theme(
    panel.border = element_rect(fill = NA, colour = "black", linewidth = 0.35),
    axis.line = element_blank(),
    axis.text = element_text(colour = "black"),
    axis.text.y = element_text(face = "italic", size = 7.5),
    axis.title.x = element_text(colour = "black", margin = margin(t = 4)),
    panel.grid = element_blank(),
    plot.margin = margin(2, 5, 3, 4)
  )

caption <- paste(
  "A, mean composition per BioSample; technical runs pooled first. Denominator: all input pairs; host-filtered pairs shown separately.",
  "Higher-rank unresolved combines assignments above species rank. B, small points are paired BioSample deltas; large blue point is the species mean.",
  "Delta = RefSeq+T2T26 minus RefSeq. Sequential first-10,000-pair pilot; labels not ANI-adjudicated; no tests or confidence intervals.",
  sep = "\n"
)
figure <- (p_a / p_b) +
  plot_layout(heights = c(1.18, 1)) +
  plot_annotation(tag_levels = "A", caption = caption) &
  theme(plot.tag = element_text(family = "Arial", face = "bold", size = 11, colour = "black"),
        plot.caption = element_text(family = "Arial", size = 6.8, colour = "black", hjust = 0))

if (selected_panel == "ALL") {
  pdf_path <- file.path(out_dir, "Figure_streaming_pilot_66_species_assignment.pdf")
  png_path <- file.path(out_dir, "Figure_streaming_pilot_66_species_assignment.png")
  ggsave(pdf_path, figure, width = 190, height = 220, units = "mm", device = cairo_pdf, bg = "white")
  ggsave(png_path, figure, width = 190, height = 220, units = "mm", dpi = 400, device = ragg::agg_png, bg = "white")
  stopifnot(file.info(pdf_path)$size > 1000, file.info(png_path)$size > 10000)
  message("Wrote ", pdf_path, " and ", png_path)
} else {
  panel_plot <- if (selected_panel == "A") p_a else p_b
  panel_plot <- cowplot::ggdraw(panel_plot) +
    cowplot::draw_label(selected_panel, x = 0.008, y = 0.995, hjust = 0, vjust = 1,
                        fontfamily = "Arial", fontface = "bold", size = 11, colour = "black")
  pdf_path <- file.path(out_dir, paste0("Figure_S6", selected_panel, "_66_isolate_validation.pdf"))
  png_path <- file.path(out_dir, paste0("Figure_S6", selected_panel, "_66_isolate_validation.png"))
  ggsave(pdf_path, panel_plot, width = 190, height = if (selected_panel == "A") 120 else 95,
         units = "mm", device = cairo_pdf, bg = "white")
  ggsave(png_path, panel_plot, width = 190, height = if (selected_panel == "A") 120 else 95,
         units = "mm", dpi = 400, device = ragg::agg_png, bg = "white")
  stopifnot(file.info(pdf_path)$size > 1000, file.info(png_path)$size > 10000)
  message("Wrote ", pdf_path, " and ", png_path)
}
