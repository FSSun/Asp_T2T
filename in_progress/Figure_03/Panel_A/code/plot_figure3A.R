#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(readr); library(dplyr); library(tidyr); library(ggplot2); library(scales)
})

panel_dir <- normalizePath(".")
input_dir <- file.path(panel_dir, "input_data")
output_dir <- file.path(panel_dir, "output", "reproduced")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

manifest <- read_tsv(file.path(input_dir, "figure3_12_species_manifest.tsv"), show_col_types = FALSE)
metrics <- read_tsv(file.path(input_dir, "figure2b_metrics_sample_labelled.tsv"), show_col_types = FALSE)
gene_counts <- read_tsv(file.path(input_dir, "figure3A_ncbi_gene_counts.tsv"), show_col_types = FALSE)

metrics <- metrics %>%
  filter(sample_id %in% manifest$sample_id) %>%
  left_join(manifest %>% select(sample_id, reference_accession), by = "sample_id") %>%
  left_join(gene_counts %>% select(reference_accession, ncbi_gene_count), by = "reference_accession") %>%
  mutate(Number_of_genes_NCBI = as.numeric(ncbi_gene_count))

metric_map <- tibble::tribble(
  ~metric, ~ncbi, ~study,
  "Genome size", "genome_size_NCBI", "genome_size_This_study",
  "N50", "N50_NCBI", "N50_This_study",
  "Number of contigs", "Number_of_contigs_NCBI", "Number_of_contigs_This_study",
  "Number of genes", "Number_of_genes_NCBI", "Number_of_genes_This_study"
)
metric_long <- bind_rows(lapply(seq_len(nrow(metric_map)), function(i) {
  metrics %>%
    transmute(sample_id, metric = metric_map$metric[i],
              NCBI = as.numeric(.data[[metric_map$ncbi[i]]]),
              This_study = as.numeric(.data[[metric_map$study[i]]])) %>%
    pivot_longer(c(NCBI, This_study), names_to = "source", values_to = "value") %>%
    filter(!is.na(value))
})) %>%
  mutate(metric = factor(metric, levels = c("Genome size", "N50", "Number of contigs", "Number of genes")))

metric_p <- metric_long %>%
  group_by(metric) %>%
  summarise(p_value = tryCatch(t.test(value ~ source)$p.value, error = function(e) NA_real_),
            y_pos = max(value, na.rm = TRUE), .groups = "drop") %>%
  mutate(label = if_else(is.na(p_value), "p = NA", paste0("p = ", format.pval(p_value, digits = 2))))

theme_figure <- function(base_size = 8) {
  theme_classic(base_size = base_size, base_family = "Arial") %+replace% theme(
    text = element_text(family = "Arial", colour = "#000000"),
    axis.text = element_text(colour = "#000000"),
    panel.grid = element_blank(),
    plot.background = element_rect(fill = "white", colour = NA),
    panel.background = element_rect(fill = "white", colour = NA)
  )
}

p <- ggplot(metric_long, aes(source, value, fill = source)) +
  geom_boxplot(alpha = .75, outlier.shape = NA, width = .62, colour = "#333333", linewidth = .22) +
  geom_jitter(width = .13, alpha = .65, size = 1.25, colour = "#333333") +
  geom_text(data = metric_p, aes(x = 1.5, y = y_pos, label = label), inherit.aes = FALSE,
            vjust = -.35, size = 2.7, family = "Arial") +
  facet_wrap(~metric, ncol = 1, scales = "free_y") +
  scale_fill_manual(values = c(NCBI = "#D3765E", This_study = "#79AF7E"),
                    labels = c(NCBI = "NCBI", This_study = "This study"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(.06, .15))) +
  scale_x_discrete(labels = c(NCBI = "NCBI", This_study = "This study")) +
  labs(x = NULL, y = NULL) + theme_figure(8) +
  theme(legend.position = "bottom", legend.key.width = grid::unit(5, "mm"),
        strip.text = element_text(size = 9, face = "bold"),
        axis.text.x = element_text(size = 7.2), axis.text.y = element_text(size = 7),
        panel.spacing = grid::unit(3.5, "mm"), plot.margin = margin(2, 2, 2, 2, unit = "mm"))

ggsave(file.path(output_dir, "Figure3A_assembly_metrics_50x130mm.pdf"), p,
       width = 50, height = 130, units = "mm", device = cairo_pdf, limitsize = FALSE)
ggsave(file.path(output_dir, "Figure3A_assembly_metrics_50x130mm.png"), p,
       width = 50, height = 130, units = "mm", dpi = 600, limitsize = FALSE)
