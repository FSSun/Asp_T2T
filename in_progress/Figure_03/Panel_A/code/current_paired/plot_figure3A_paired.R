#!/usr/bin/env Rscript

# Figure 3A: paired assembly metrics for 12 study/reference species pairs.
# This script uses the curated, pair-level source table and does not depend on
# a manuscript workbook or on the legacy renderer in code/plot_figure3A.R.

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 2) stop("Usage: Rscript plot_figure3A_paired.R [input.tsv] [output_dir]")
script_arg <- grep("^--file=", commandArgs(FALSE), value = TRUE)[1]
script_path <- normalizePath(sub("^--file=", "", script_arg), mustWork = TRUE)
panel_dir <- normalizePath(file.path(dirname(script_path), "../.."), mustWork = TRUE)
input_path <- if (length(args) >= 1) args[1] else file.path(panel_dir, "input_data/current_paired/Figure3A_paired_input.tsv")
output_dir <- if (length(args) >= 2) args[2] else file.path(panel_dir, "output/current_paired")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
output_dir <- normalizePath(output_dir)

metric_order <- c("Genome size", "Contig N50 (Mb)", "Number of contigs", "Number of genes")
expected_n <- c("Genome size" = 12L, "Contig N50 (Mb)" = 12L,
                "Number of contigs" = 12L, "Number of genes" = 10L)
required_columns <- c("sample_id", "metric", "NCBI", "This_study",
                      "reference_accession", "species", "difference")

source_data <- read_tsv(input_path, show_col_types = FALSE, na = c("", "NA"))
missing_columns <- setdiff(required_columns, names(source_data))
if (length(missing_columns)) stop("Missing input columns: ", paste(missing_columns, collapse = ", "))
if (!setequal(unique(source_data$metric), metric_order)) stop("Unexpected metric set in paired input")
if (anyDuplicated(source_data[c("sample_id", "metric")])) stop("Duplicate sample_id/metric rows")
if (anyNA(source_data$sample_id) || anyNA(source_data$reference_accession) || anyNA(source_data$species)) {
  stop("Sample ID, reference accession, and species must be present on every row")
}

metadata_check <- source_data %>%
  group_by(sample_id) %>%
  summarise(n_accessions = n_distinct(reference_accession),
            n_species = n_distinct(species), .groups = "drop")
if (any(metadata_check$n_accessions != 1L | metadata_check$n_species != 1L)) {
  stop("A sample maps to multiple reference accessions or species")
}

complete_pairs <- source_data %>% filter(!is.na(NCBI), !is.na(This_study))
if (any(abs(complete_pairs$difference - (complete_pairs$This_study - complete_pairs$NCBI)) > 1e-8)) {
  stop("Stored differences do not equal This_study - NCBI")
}

exact_signflip_p <- function(difference) {
  difference <- difference[is.finite(difference)]
  n <- length(difference)
  if (n < 1L || n > 20L) stop("Exact sign-flip enumeration supports 1–20 pairs")
  sign_grid <- as.matrix(expand.grid(rep(list(c(-1, 1)), n), KEEP.OUT.ATTRS = FALSE))
  observed_abs_sum <- abs(sum(difference))
  null_abs_sums <- abs(as.vector(sign_grid %*% difference))
  mean(null_abs_sums >= observed_abs_sum - 1e-10)
}

metric_statistics <- complete_pairs %>%
  mutate(metric = factor(metric, levels = metric_order)) %>%
  group_by(metric) %>%
  summarise(
    n = n(),
    mean_difference = mean(difference),
    median_difference = median(difference),
    n_increased = sum(difference > 0),
    n_decreased = sum(difference < 0),
    raw_p = exact_signflip_p(difference),
    y_pos = max(c(NCBI, This_study)),
    .groups = "drop"
  ) %>%
  mutate(
    holm_p = p.adjust(raw_p, method = "holm"),
    label = sprintf("Holm P = %.3g", holm_p)
  )

observed_n <- setNames(metric_statistics$n, as.character(metric_statistics$metric))
if (!identical(observed_n[metric_order], expected_n[metric_order])) {
  stop("Unexpected complete-pair counts: ", paste(names(observed_n), observed_n, collapse = "; "))
}

metric_long <- source_data %>%
  mutate(metric = factor(metric, levels = metric_order)) %>%
  pivot_longer(c(NCBI, This_study), names_to = "source", values_to = "value") %>%
  filter(!is.na(value)) %>%
  mutate(source = factor(source, levels = c("NCBI", "This_study")))

theme_figure <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = "Arial") %+replace% theme(
    text = element_text(family = "Arial", colour = "#000000"),
    axis.text = element_text(colour = "#000000"),
    panel.grid = element_blank(),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA)
  )
}

plot <- ggplot(metric_long, aes(source, value, fill = source)) +
  geom_boxplot(alpha = .75, outlier.shape = NA, width = .62,
               colour = "#333333", linewidth = .22) +
  geom_line(aes(group = sample_id), data = metric_long,
            colour = "#666666", alpha = .45, linewidth = .22) +
  geom_point(alpha = .65, size = 1.25, colour = "#333333") +
  geom_text(data = metric_statistics,
            aes(x = 1.5, y = y_pos, label = label),
            inherit.aes = FALSE, vjust = -.35, size = 2.7, family = "Arial") +
  facet_wrap(~metric, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c(NCBI = "#D3765E", This_study = "#79AF7E"),
                    labels = c(NCBI = "NCBI", This_study = "This study"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(.06, .25))) +
  scale_x_discrete(labels = c(NCBI = "NCBI", This_study = "This study")) +
  labs(x = NULL, y = NULL) + theme_figure(8) +
  theme(legend.position = "bottom", legend.key.width = grid::unit(5, "mm"),
        strip.text = element_text(size = 9, face = "bold"),
        axis.text.x = element_text(size = 7.2), axis.text.y = element_text(size = 7),
        panel.spacing = grid::unit(3.5, "mm"),
        plot.margin = margin(2, 2, 2, 2, unit = "mm"))

write_tsv(source_data, file.path(output_dir, "Figure3A_source_data.tsv"))
write_tsv(metric_statistics, file.path(output_dir, "Figure3A_paired_statistics.tsv"))
ggsave(file.path(output_dir, "Figure3A_assembly_metrics_50x130mm.pdf"), plot,
       width = 50, height = 130, units = "mm", device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(output_dir, "Figure3A_assembly_metrics_50x130mm.svg"), plot,
       width = 50, height = 130, units = "mm", device = svglite::svglite, limitsize = FALSE)
ggsave(file.path(output_dir, "Figure3A_assembly_metrics_50x130mm.png"), plot,
       width = 50, height = 130, units = "mm", dpi = 600, limitsize = FALSE)

message("Complete pairs: ", paste(names(expected_n), expected_n, sep = "=", collapse = "; "))
message("Holm-adjusted P: ", paste(metric_statistics$metric, metric_statistics$label, sep = "=", collapse = "; "))
message("Wrote paired Figure 3A to: ", output_dir)
