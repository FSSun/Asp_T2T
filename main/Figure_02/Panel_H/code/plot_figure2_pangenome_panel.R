#!/usr/bin/env Rscript

# Redraw the existing 26-genome Figure 2-style pangenome using the already
# audited source tables. This avoids depending on the temporary server N0.tsv
# path used for the original render and changes typography/layout only.

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(cowplot)
  library(scales)
})

args <- commandArgs(trailingOnly = TRUE)
source_dir <- if (length(args) >= 1) args[[1]] else "output/t2t26_genus_pangenome_figure2"
out_dir <- if (length(args) >= 2) args[[2]] else "output/t2t26_genus_pangenome_figure2_text_enlarged"
panel_to_export <- if (length(args) >= 3) toupper(args[[3]]) else "ALL"
final_280 <- length(args) >= 4 && tolower(args[[4]]) %in% c("final_280", "280x210", "280mm")
if (!panel_to_export %in% c("ALL", "F", "G", "H", "I")) {
  stop("panel_to_export must be ALL or one of F, G, H, I")
}
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

needed <- c(
  "panel_a_accumulation_curves_100_replicates.tsv",
  "panel_a_accumulation_curve_summary.tsv",
  "panel_b_frequency_distribution.tsv",
  "panel_b_global_composition.tsv",
  "panel_c_per_genome_family_counts.tsv",
  "panel_d_heatmap_column_order.tsv",
  "panel_d_presence_absence_long.tsv"
)
missing <- needed[!file.exists(file.path(source_dir, needed))]
if (length(missing)) stop("Missing audited source tables: ", paste(missing, collapse = ", "))

curves <- fread(file.path(source_dir, needed[[1]]))
curves <- melt(curves, id.vars = c("rep", "individuals"),
               measure.vars = c("pan_genome", "core_genome", "dispensable_genome"),
               variable.name = "metric", value.name = "number")
curves[, metric := factor(metric,
                          levels = c("pan_genome", "core_genome", "dispensable_genome"),
                          labels = c("Pan-genome", "Core-genome", "Dispensable genome"))]
curve_summary <- fread(file.path(source_dir, needed[[2]]))
freq_dt <- fread(file.path(source_dir, needed[[3]]))
class_counts <- fread(file.path(source_dir, needed[[4]]))
per_genome <- fread(file.path(source_dir, needed[[5]]))
family_order <- fread(file.path(source_dir, needed[[6]]))
heat_dt <- fread(file.path(source_dir, needed[[7]]))

N <- uniqueN(per_genome$sample_id)
display_order <- unique(per_genome$display_label)
sample_code_order <- per_genome[match(display_order, display_label), species_code]
display_order_panel_c <- if (final_280) {
  sub(":.*", "", display_order)
} else {
  sub(":", ":\n", display_order, fixed = TRUE)
}
display_order_panel_d <- if (final_280) {
  paste0(sub(":.*", "", display_order), " (", sample_code_order, ")")
} else {
  display_order
}
class_levels <- c("Core", "Softcore", "Dispensable", "Private")
class_cols <- c(Core = "#8E73A8", Softcore = "#6D8FBB",
                Dispensable = "#B66B4E", Private = "#6AA372")
curve_cols <- c("Pan-genome" = "#3F5F95", "Core-genome" = "#8E73A8",
                "Dispensable genome" = "#B66B4E")

curves[, metric := factor(metric, levels = names(curve_cols))]
curve_summary[, metric := factor(metric, levels = names(curve_cols))]
freq_dt[, class := factor(class, levels = class_levels)]
class_counts[, class := factor(class, levels = class_levels)]
class_counts[, fraction := N / sum(N)]
per_genome[, class := factor(class, levels = class_levels)]
per_genome[, display_label := factor(display_label, levels = display_order)]
heat_dt[, present_label := factor(present_label, levels = c("Present", "Absent"))]
family_order[, family_idx := seq_len(.N)]

base_theme <- theme_classic(base_size = if (final_280) 16 else 15) +
  theme(
    plot.title = element_text(face = "bold", size = if (final_280) 18 else 17, hjust = 0),
    axis.title = element_text(size = if (final_280) 15 else 15),
    axis.text = element_text(color = "black", size = if (final_280) 12 else 13),
    legend.title = element_blank(),
    legend.position = "none",
    plot.margin = if (final_280) margin(8, 10, 8, 10) else margin(10, 12, 10, 12)
  )

# Panel A: reuse the exact 100-replicate curves and summary intervals.
curve_top <- curves[metric %in% c("Pan-genome", "Core-genome")]
summary_top <- curve_summary[metric %in% c("Pan-genome", "Core-genome")]
curve_bottom <- curves[metric == "Dispensable genome"]
summary_bottom <- curve_summary[metric == "Dispensable genome"]

p_a_top <- ggplot(curve_top, aes(individuals, number,
                                  group = interaction(rep, metric), color = metric)) +
  geom_line(alpha = 0.055, linewidth = 0.35) +
  geom_ribbon(data = summary_top,
              aes(x = individuals, ymin = lower, ymax = upper, group = metric),
              inherit.aes = FALSE, fill = "grey70", alpha = 0.10) +
  geom_line(data = summary_top,
            aes(x = individuals, y = mean, group = metric, color = metric),
            inherit.aes = FALSE, linewidth = 1.05) +
  scale_color_manual(values = curve_cols) +
  scale_x_continuous(breaks = c(1, 5, 10, 15, 20, 25, N), limits = c(1, N)) +
  labs(x = NULL, y = "Number of orthogroups") +
  base_theme + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank())

p_a_bottom <- ggplot(curve_bottom, aes(individuals, number, group = rep, color = metric)) +
  geom_line(alpha = 0.055, linewidth = 0.35) +
  geom_ribbon(data = summary_bottom,
              aes(x = individuals, ymin = lower, ymax = upper),
              inherit.aes = FALSE, fill = "#B66B4E", alpha = 0.12) +
  geom_line(data = summary_bottom, aes(x = individuals, y = mean),
            inherit.aes = FALSE, color = "#B66B4E", linewidth = 1.05) +
  scale_x_continuous(breaks = c(1, 5, 10, 15, 20, 25, N), limits = c(1, N)) +
  labs(x = "Number of individuals", y = "Number of orthogroups") +
  base_theme
panel_a <- plot_grid(p_a_top, p_a_bottom, ncol = 1, align = "v",
                     rel_heights = c(1, 0.82))

# Panel B: the same frequency distribution and composition, with a smaller
# inset footprint so that the pie labels and legend can be enlarged.
pie_labels <- paste0(as.character(class_counts$class), "\n(",
                     percent(class_counts$fraction, accuracy = 0.01), ")")
p_b_pie <- ggplot(class_counts, aes(x = "", y = N, fill = class)) +
  geom_col(width = 1, color = "white", linewidth = 0.35) +
  coord_polar(theta = "y") +
  geom_text(aes(label = pie_labels), position = position_stack(vjust = 0.5),
            size = if (final_280) 3.1 else 4.0, lineheight = 0.82) +
  scale_fill_manual(values = class_cols, drop = FALSE) +
  labs(fill = "Type") +
  theme_void(base_size = if (final_280) 13 else 14) +
  theme(legend.position = "right", legend.text = element_text(size = if (final_280) 11 else 12),
        legend.title = element_text(size = if (final_280) 12 else 13),
        plot.background = element_rect(fill = "white", color = NA),
        panel.background = element_rect(fill = "white", color = NA),
        plot.margin = if (final_280) margin(6, 6, 6, 6) else margin(8, 8, 8, 8))

p_b_freq <- ggplot(freq_dt[frequency >= 2L & !is.na(class)],
                   aes(frequency, N, fill = class)) +
  geom_col(width = 0.82, color = "white", linewidth = 0.12) +
  scale_fill_manual(values = class_cols, drop = FALSE) +
  scale_x_continuous(breaks = seq.int(2L, N),
                     expand = expansion(mult = c(0.01, 0.02))) +
  labs(x = "Frequencies", y = "Family number") +
  base_theme +
  theme(legend.position = "none", axis.text.x = element_text(size = 11))
panel_b <- ggdraw(p_b_freq) +
  draw_plot(p_b_pie,
            x = if (final_280) 0.24 else 0.30,
            y = if (final_280) 0.34 else 0.39,
            width = if (final_280) 0.60 else 0.52,
            height = if (final_280) 0.60 else 0.52)

# Panel C: keep the same counts, but split labels after the sample ID.
p_c <- ggplot(per_genome, aes(display_label, family_number, fill = class)) +
  geom_col(width = 0.88, color = "white", linewidth = 0.12) +
  scale_fill_manual(values = class_cols, drop = FALSE) +
  scale_x_discrete(labels = setNames(display_order_panel_c, display_order)) +
  labs(x = NULL, y = "Family number", fill = "Type") +
  base_theme +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5,
                                   size = if (final_280) 8.0 else 9.5),
        legend.position = "top", legend.text = element_text(size = if (final_280) 11 else 12),
        legend.key.height = grid::unit(0.35, "cm"),
        plot.margin = if (final_280) margin(8, 10, 18, 10) else margin(10, 12, 20, 12))

# Panel D: reconstruct the class headers from the audited column-order table.
nonprivate_order <- family_order[class %in% c("Core", "Softcore", "Dispensable")]
boundary <- nonprivate_order[, .(left = min(family_idx), right = max(family_idx)), by = class]
boundary[, mid := (left + right) / 2]
heat_dt[, family_idx := as.integer(family_idx)]
heat_dt[, row_idx := as.integer(row_idx)]

p_d <- ggplot(heat_dt, aes(family_idx, row_idx, fill = present_label)) +
  geom_raster(interpolate = FALSE) +
  geom_segment(data = boundary,
               aes(x = left - 0.5, xend = right + 0.5,
                   y = N + 1.22, yend = N + 1.22),
               inherit.aes = FALSE, linewidth = 0.35) +
  geom_segment(data = boundary,
               aes(x = left - 0.5, xend = left - 0.5,
                   y = N + 1.22, yend = N + 1.02),
               inherit.aes = FALSE, linewidth = 0.35) +
  geom_segment(data = boundary,
               aes(x = right + 0.5, xend = right + 0.5,
                   y = N + 1.22, yend = N + 1.02),
               inherit.aes = FALSE, linewidth = 0.35) +
  geom_text(data = boundary,
            aes(x = mid, y = N + 1.62, label = class),
            inherit.aes = FALSE, size = if (final_280) 3.6 else 4.0) +
  scale_fill_manual(values = c(Present = "#B66B4E", Absent = "#D7DDE5")) +
  scale_x_continuous(expand = c(0, 0), breaks = NULL) +
  scale_y_continuous(breaks = rev(seq_len(N)), labels = display_order_panel_d,
                     limits = c(0.5, N + 1.95), expand = c(0, 0)) +
  labs(x = NULL, y = NULL, fill = NULL) +
  theme_classic(base_size = if (final_280) 12 else 13) +
  theme(axis.line.x = element_blank(), axis.ticks.x = element_blank(),
        axis.text.y = element_text(size = if (final_280) 9.0 else 9.5), axis.ticks.y = element_blank(),
        legend.position = "bottom", legend.text = element_text(size = if (final_280) 10.5 else 11),
        plot.margin = if (final_280) margin(22, 6, 6, 16) else margin(28, 8, 8, 22))

tag_panel <- function(plot_obj, tag) {
  ggdraw() +
    draw_plot(plot_obj, x = 0, y = 0, width = 1, height = 1) +
    draw_label(tag, x = if (final_280) 0.080 else 0.012, y = 0.988, hjust = 0, vjust = 1,
               fontface = "bold", size = if (final_280) 17 else 18)
}

panel_tags <- c(a = "F", b = "G", c = "H", d = "I")
final_plot <- plot_grid(tag_panel(panel_a, panel_tags[["a"]]),
                        tag_panel(panel_b, panel_tags[["b"]]),
                        tag_panel(p_c, panel_tags[["c"]]),
                        tag_panel(p_d, panel_tags[["d"]]),
                        ncol = 2, align = "hv", axis = "tblr",
                        rel_heights = if (final_280) c(0.96, 1.08) else c(0.96, 1.10))

panel_files <- list(
  a = tag_panel(panel_a, panel_tags[["a"]]),
  b = tag_panel(panel_b, panel_tags[["b"]]),
  c = tag_panel(p_c, panel_tags[["c"]]),
  d = tag_panel(p_d, panel_tags[["d"]])
)
if (panel_to_export != "ALL") {
  selected_name <- names(panel_tags)[panel_tags == panel_to_export]
  panel_files <- panel_files[selected_name]
}
for (panel_name in names(panel_files)) {
  current_tag <- panel_tags[[panel_name]]
  ggsave(file.path(out_dir, paste0("Figure2_panel_", current_tag, ".png")),
         panel_files[[panel_name]], width = 8.5, height = 6.4, units = "in",
         dpi = 600, bg = "white", limitsize = FALSE)
  ggsave(file.path(out_dir, paste0("Figure2_panel_", current_tag, ".pdf")),
         panel_files[[panel_name]], width = 8.5, height = 6.4, units = "in",
         device = cairo_pdf, bg = "white", limitsize = FALSE)
  ggsave(file.path(out_dir, paste0("Figure2_panel_", current_tag, ".svg")),
         panel_files[[panel_name]], width = 8.5, height = 6.4, units = "in",
         device = "svg", bg = "white", limitsize = FALSE)
}

if (panel_to_export == "ALL") {
ggsave(file.path(out_dir, "Figure2_T2T26_genus_pangenome.png"), final_plot,
       width = if (final_280) 280 else 16,
       height = if (final_280) 210 else 12,
       units = if (final_280) "mm" else "in", dpi = 600,
       bg = "white", limitsize = FALSE)
ggsave(file.path(out_dir, "Figure2_T2T26_genus_pangenome.pdf"), final_plot,
       width = if (final_280) 280 else 16,
       height = if (final_280) 210 else 12,
       units = if (final_280) "mm" else "in", device = cairo_pdf,
       bg = "white", limitsize = FALSE)
ggsave(file.path(out_dir, "Figure2_T2T26_genus_pangenome.svg"), final_plot,
       width = if (final_280) 280 else 16,
       height = if (final_280) 210 else 12,
       units = if (final_280) "mm" else "in", device = "svg",
       bg = "white", limitsize = FALSE)
}

writeLines(c(
  "source_dir\tinput_data",
  "out_dir\toutput",
  paste0("n_genomes\t", N),
  "data_mode\taudited existing Figure 2 source tables; no recalculation or resampling",
  paste0("layout_mode\t", if (final_280) "final_280x210mm; plotting areas compressed with larger typography" else "text_enlarged; plotting areas compressed with larger typography"),
  paste0("panel_tags\tF,G,H,I; exported panel = ", panel_to_export),
  "panel_d_note\tprivate families omitted from heatmap to match the original reference layout",
  paste0("R_version\t", R.version.string)
), file.path(out_dir, "RUN_PARAMETERS.tsv"))

message("Finished enlarged redraw from audited source tables: ", out_dir)
