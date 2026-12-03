#!/usr/bin/env Rscript

# Recreate current Figure 2 panels A-D from the preserved 2024 Rmd workflow.
# Current panel-D labels are transcribed from the embedded text layer of the
# submitted Figure_02.pdf; they are not presented as raw annotation outputs.

args <- commandArgs(trailingOnly = TRUE)
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_file <- normalizePath(sub("^--file=", "", script_arg[[1]]), mustWork = TRUE)
code_root <- dirname(script_file)
project_root <- dirname(code_root)
source_template <- file.path(project_root, "source_template")
source_root <- tempfile(pattern = "figure2_AD_source_")
dir.create(file.path(source_root, "Data"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(source_root, "Assets"), recursive = TRUE, showWarnings = FALSE)
output_root <- file.path(project_root, "output")
dir.create(output_root, recursive = TRUE, showWarnings = FALSE)
render_root <- tempfile(pattern = "figure2_AD_render_")
dir.create(render_root, recursive = TRUE, showWarnings = FALSE)

source_files <- c("ManuscriptGraphs.Rmd", file.path("Assets", "HelperFunctions.R"))
for (relative_path in source_files) {
  if (!file.copy(file.path(source_template, relative_path),
                 file.path(source_root, relative_path), overwrite = TRUE)) {
    stop("Could not stage shared source file: ", relative_path)
  }
}
panel_inputs <- c(
  "SpeciesTree_rooted_node_labels.txt" = file.path("Panel_A", "input_data", "SpeciesTree_rooted_node_labels.txt"),
  "StrainAllMetadata.rds" = file.path("Panel_A", "input_data", "StrainAllMetadata.rds"),
  "taxonomy_overrides_20261203.tsv" = file.path("Panel_A", "input_data", "taxonomy_overrides_20261203.tsv"),
  "Ref_chr.txt" = file.path("Panel_A", "input_data", "Ref_chr.txt"),
  "all_strain_telomeric_repeat_adjusted.txt" = file.path("Panel_B", "input_data", "all_strain_telomeric_repeat_adjusted.txt"),
  "MT_identification.txt" = file.path("Panel_C", "input_data", "MT_identification.txt"),
  "figure2_D_current_pdf_reverse_extracted.tsv" = file.path("Panel_D", "input_data", "figure2_D_current_pdf_reverse_extracted.tsv")
)
for (destination_name in names(panel_inputs)) {
  source_path <- file.path(project_root, panel_inputs[[destination_name]])
  if (!file.copy(source_path, file.path(source_root, "Data", destination_name), overwrite = TRUE)) {
    stop("Could not stage panel input: ", panel_inputs[[destination_name]])
  }
}

needed <- c("tidyverse", "here", "ggtree", "ggtreeExtra", "treeio", "patchwork", "ggforce", "knitr")
missing <- needed[!vapply(needed, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Missing required R packages: ", paste(missing, collapse = ", "))

rmd_lines <- readLines(file.path(source_root, "ManuscriptGraphs.Rmd"), warn = FALSE)
end_marker <- grep("^## Pangenome trees$", rmd_lines)
if (length(end_marker) != 1L) stop("Could not uniquely identify the end of the A-D source section.")
rmd_lines <- rmd_lines[seq_len(end_marker - 1L)]
assembler_marker <- grep("^## Assemblers Comparisons$", rmd_lines)
figure_marker <- grep("^## Final assembly evaluation summary graph$", rmd_lines)
if (length(assembler_marker) != 1L || length(figure_marker) != 1L || figure_marker <= assembler_marker) {
  stop("Could not isolate the source chunks required for Figure 2 panels A-D.")
}
# Keep setup/data/legend chunks and the A-D figure chunks only. This avoids
# running unrelated assembly-comparison code that writes supplementary stats.
rmd_lines <- c(rmd_lines[seq_len(assembler_marker - 1L)],
               rmd_lines[figure_marker:length(rmd_lines)])

replace_exact <- function(lines, old, new, label) {
  old_lines <- strsplit(old, "\n", fixed = TRUE)[[1]]
  new_lines <- strsplit(new, "\n", fixed = TRUE)[[1]]
  candidates <- seq_len(length(lines) - length(old_lines) + 1L)
  matches <- candidates[vapply(candidates, function(i) {
    identical(lines[i:(i + length(old_lines) - 1L)], old_lines)
  }, logical(1))]
  if (length(matches) != 1L) stop("Expected exactly one source block for: ", label)
  idx <- matches[[1]]
  after_idx <- idx + length(old_lines)
  trailing <- if (after_idx <= length(lines)) lines[seq.int(after_idx, length(lines))] else character()
  leading <- if (idx > 1L) lines[seq_len(idx - 1L)] else character()
  lines <- c(leading, new_lines, trailing)
  lines
}

here_line <- grep("^library\\(here\\)$", rmd_lines)
if (length(here_line) != 1L) stop("Could not identify the original here package setup line.")
rmd_lines <- append(rmd_lines, 'here::i_am("ManuscriptGraphs.Rmd")', after = here_line)

patchwork_line <- grep("^library\\(patchwork\\)$", rmd_lines)
if (length(patchwork_line) != 1L) stop("Could not identify the patchwork import.")
rmd_lines <- append(rmd_lines, "library(ggforce)", after = patchwork_line)

output_pdf <- file.path(output_root, "Figure2_panels_A-D_reproduced.pdf")
output_pdf_temp <- tempfile(pattern = "Figure2_panels_A-D_", fileext = ".pdf")
panel_pdf_temp <- setNames(
  vapply(LETTERS[1:4], function(panel) tempfile(pattern = paste0("Figure2_panel_", panel, "_"), fileext = ".pdf"), character(1)),
  LETTERS[1:4]
)
save_old <- 'ggsave(here("Results/StrainCompositeAssemblyPred.pdf"), width = 15, height = 7)'
save_new <- sprintf(
  'ggsave(filename = "%s", plot = p_all, width = 15, height = 7, device = grDevices::cairo_pdf, limitsize = FALSE)',
  normalizePath(output_pdf_temp, mustWork = FALSE)
)
rmd_lines <- replace_exact(rmd_lines, save_old, save_new, "figure export")

metadata_read <- 'strain_all <- readRDS(file = here("Data/StrainAllMetadata.rds"))'
metadata_with_current_taxonomy <- paste(
  metadata_read,
  'taxonomy_override <- read.delim(here("Data/taxonomy_overrides_20261203.tsv"), stringsAsFactors = FALSE)',
  'tax_idx <- match(taxonomy_override$strainID, strain_all$Node)',
  'if (anyNA(tax_idx)) stop("Taxonomy override strain is absent from metadata.")',
  'if (!identical(as.character(strain_all$Species[tax_idx]), taxonomy_override$old_species)) stop("Old taxon labels do not match the recorded override source.")',
  'strain_all$Species[tax_idx] <- taxonomy_override$current_species',
  sep = "\n"
)
metadata_matches <- which(rmd_lines == metadata_read)
if (length(metadata_matches) != 2L) stop("Expected the source metadata read in setup and panel A exactly twice.")
metadata_new_lines <- strsplit(metadata_with_current_taxonomy, "\n", fixed = TRUE)[[1]]
metadata_idx <- metadata_matches[[2]]
rmd_lines <- c(rmd_lines[seq_len(metadata_idx - 1L)], metadata_new_lines,
               rmd_lines[seq.int(metadata_idx + 1L, length(rmd_lines))])

# ggstar is not present in the available R environments. Use native ggplot2
# point glyphs with matching visual semantics and preserve the source colors.
rmd_lines <- gsub("library(ggstar)", "# ggstar replaced with native ggplot2 shapes", rmd_lines, fixed = TRUE)
rmd_lines <- gsub("source2_shape = c(11, 25, 4, 26, 29)",
                  "source2_shape = c(24, 21, 8, 25, 3)", rmd_lines, fixed = TRUE)
rmd_lines <- gsub(
  "geom_star(aes(subset = isTip, fill = Source2, starshape = Source2), size = 2)",
  "geom_point(aes(subset = isTip, fill = Source2, color = Source2, shape = Source2), size = 2)",
  rmd_lines, fixed = TRUE
)
rmd_lines <- gsub("scale_starshape_manual(values = source2_shape)",
                  "scale_shape_manual(values = source2_shape)", rmd_lines, fixed = TRUE)
rmd_lines <- gsub('labs(starshape = "IsolationSite", fill = "IsolationSite")',
                  'labs(shape = "Tissue sources", fill = "Tissue sources", color = "Tissue sources", title = "strain ID: species")',
                  rmd_lines, fixed = TRUE)
rmd_lines <- gsub('paste(Node, Species, sep = ":")',
                  "paste0(\"'\", Node, \"'*':'*italic('\", Species, \"')\")",
                  rmd_lines, fixed = TRUE)
rmd_lines <- gsub('ifelse(row_number() %% cc == 0, Species, NA)',
                  "ifelse(row_number() %% cc == 0, paste0(\"italic('\", Species, \"')\"), NA)",
                  rmd_lines, fixed = TRUE)
rmd_lines <- gsub('geom_tiplab(aes(label = Splab), offset = 0.5, size = 8/.pt)',
                  'geom_tiplab(aes(label = Splab), offset = 0.5, size = 8/.pt, parse = TRUE)',
                  rmd_lines, fixed = TRUE)
rmd_lines <- gsub('scale_fill_manual(values = source2_color) +',
                  'scale_fill_manual(values = source2_color) + scale_color_manual(values = source2_color, guide = "none") +',
                  rmd_lines, fixed = TRUE)

# Match the current telomere scale and legend wording (legacy source used Mb).
# The final PDF displays a tick at 50 whereas the archived Rmd labels the same
# plotted scale at 0.5; this factor-of-100 display adjustment is inferred from
# the current artwork and should be revisited if the updated authoring script is found.
rmd_lines <- gsub('length(for_telomeric_repeat)/1000000,',
                  'length(for_telomeric_repeat)/10000,', rmd_lines, fixed = TRUE)
rmd_lines <- gsub('scale_y_continuous(breaks = 0.5)',
                  'scale_y_continuous(breaks = 50)', rmd_lines, fixed = TRUE)
rmd_lines <- gsub('y = "Total number of telomere sequences (mb)"',
                  'y = "Telomere length (bp)"', rmd_lines, fixed = TRUE)
rmd_lines <- gsub('labs(fill = "Circular Mitochondria")',
                  'labs(fill = "Circular", title = "Mitochondria")', rmd_lines, fixed = TRUE)

# Use the five current values printed in Figure 2D for the matching strains.
# Source column names intentionally follow the legacy plotting function.
assembly_old <- paste(
  'assembly_stats <- read.table("Data/T2TAssemblyStats.txt", sep = "\\t",',
  '                             header = T, quote = "", na.strings = "")',
  sep = "\n"
)
assembly_new <- 'assembly_stats <- read.delim(here("Data/figure2_D_current_pdf_reverse_extracted.tsv"), check.names = FALSE, stringsAsFactors = FALSE)'
rmd_lines <- replace_exact(rmd_lines, assembly_old, assembly_new, "current Figure 2D values")

p6_old <- paste(
  'p6 <- assembly_stats %>% select(StrainID, TotalLength) %>% ',
  '  mutate(GenomeSize = round(TotalLength/1000000, 2)) %>%',
  '  plot_assembly_stats(., "GenomeSize", "#08306b", "#c6dbef")',
  sep = "\n"
)
p6_new <- 'p6 <- plot_assembly_stats(assembly_stats, "GenomeSize", "#08306b", "#c6dbef")'
rmd_lines <- replace_exact(rmd_lines, p6_old, p6_new, "genome-size plotting")

p7_old <- paste(
  'p7 <- assembly_stats %>% select(StrainID, N50) %>% ',
  '  mutate(N50 = round(N50/1000000, 2)) %>%',
  '  plot_assembly_stats(., "N50", "#7f2704", "#fdd0a2")',
  sep = "\n"
)
p7_new <- 'p7 <- plot_assembly_stats(assembly_stats, "N50", "#7f2704", "#fdd0a2")'
rmd_lines <- replace_exact(rmd_lines, p7_old, p7_new, "N50 plotting")

annotation_start <- grep('^paths = list.files\\(here\\("Data/annotate_sum_20240307/"\\)', rmd_lines)
annotation_end <- grep('^p10 <- plot_assembly_stats\\(anno_sum_tbl_plt, "TotalPredictedtRNA"', rmd_lines)
if (length(annotation_start) != 1L || length(annotation_end) != 1L || annotation_end < annotation_start) {
  stop("Could not uniquely identify the legacy annotation/tRNA block.")
}
annotation_replacement <- c(
  'anno_sum_tbl_plt <- read.delim(here("Data/figure2_D_current_pdf_reverse_extracted.tsv"), check.names = FALSE, stringsAsFactors = FALSE)',
  'anno_sum_tbl_plt$StrainID <- factor(anno_sum_tbl_plt$StrainID, levels = strainID_levels)',
  'p8 <- plot_assembly_stats(anno_sum_tbl_plt, "TotalPredictedProtein", "#a50f15", "#fcbba1")',
  'p9 <- plot_assembly_stats(anno_sum_tbl_plt, "AnnotatedProtein", "#006d2c", "#c7e9c0")'
)
rmd_lines <- c(rmd_lines[seq_len(annotation_start - 1L)], annotation_replacement,
               rmd_lines[(annotation_end + 1L):length(rmd_lines)])
rmd_lines <- gsub("### panel e functional annotation",
                  "### panel d protein metrics (current Figure 2)", rmd_lines, fixed = TRUE)

p_all_old <- paste(
  'p_all = p1 + p2 + p_mt + p_busco + p6 + p7 + p8 + p9 + p10 + ',
  '  plot_layout(nrow = 1, width = c(1.5, 1.2, rep(0.2, 7)))',
  sep = "\n"
)
p_all_new <- paste(
  'p_D <- p_busco + p6 + p7 + p8 + p9 + plot_layout(nrow = 1, widths = rep(1, 5))',
  sprintf('ggsave(filename = "%s", plot = p1, width = 5.2, height = 7, device = grDevices::cairo_pdf, limitsize = FALSE)', normalizePath(panel_pdf_temp[["A"]], mustWork = FALSE)),
  sprintf('ggsave(filename = "%s", plot = p2, width = 6, height = 7, device = grDevices::cairo_pdf, limitsize = FALSE)', normalizePath(panel_pdf_temp[["B"]], mustWork = FALSE)),
  sprintf('ggsave(filename = "%s", plot = p_mt, width = 2.5, height = 7, device = grDevices::cairo_pdf, limitsize = FALSE)', normalizePath(panel_pdf_temp[["C"]], mustWork = FALSE)),
  sprintf('ggsave(filename = "%s", plot = p_D, width = 8, height = 7, device = grDevices::cairo_pdf, limitsize = FALSE)', normalizePath(panel_pdf_temp[["D"]], mustWork = FALSE)),
  'p_all = p1 + p2 + p_mt + patchwork::wrap_elements(full = p_D) + plot_layout(nrow = 1, width = c(1.5, 1.2, 0.3, 2.0)) + plot_annotation(tag_levels = "A")',
  sep = "\n"
)
rmd_lines <- replace_exact(rmd_lines, p_all_old, p_all_new, "removing the tRNA track and grouping panel D")

# Replace raw variable-name axis labels with the labels shown in current Figure 2.
facet_line_old <- '  facet_label = setNames(as.character(dat[[var]]), dat$StrainID)'
facet_line_new <- paste(
  '  label_map <- c(Busco.fungi_odb10 = "Busco\\nfungi_odb10", GenomeSize = "Genome Size\\n(Mb)", N50 = "N50\\n(Mb)", TotalPredictedProtein = "Total predicted\\nprotein", AnnotatedProtein = "Annotated\\nprotein")',
  facet_line_old,
  '  plot_label <- unname(label_map[[var]])',
  sep = "\n"
)
rmd_lines <- replace_exact(rmd_lines, facet_line_old, facet_line_new, "metric label mapping")
rmd_lines <- gsub('labs(x = var)', 'labs(x = plot_label)', rmd_lines, fixed = TRUE)

render_rmd <- file.path(render_root, "Figure2_panels_A-D_reproduced.Rmd")
writeLines(rmd_lines, render_rmd, useBytes = TRUE)
render_log <- file.path(render_root, "Figure2_panels_A-D_reproduced.log")
writeLines(c(
  "render_mode=source_Rmd_with_current_taxonomy_and_current_D_values",
  paste0("ggstar_available=", requireNamespace("ggstar", quietly = TRUE)),
  paste0("R_version=", getRversion()),
  paste0("source_rmd=", file.path(source_root, "ManuscriptGraphs.Rmd")),
  paste0("reverse_extracted_input=", file.path(source_root, "Data/figure2_D_current_pdf_reverse_extracted.tsv")),
  paste0("output_pdf=", output_pdf),
  "tRNA_track=removed"
), render_log)

old_wd <- getwd()
setwd(source_root)
knitr::opts_chunk$set(error = FALSE)
knitr::opts_knit$set(root.dir = source_root)
render_error <- NULL
tryCatch(
  knitr::knit(input = render_rmd,
              output = file.path(render_root, "Figure2_panels_A-D_reproduced.md"),
              quiet = TRUE,
              envir = new.env(parent = globalenv())),
  error = function(e) render_error <<- conditionMessage(e)
)
setwd(old_wd)

if (!is.null(render_error)) {
  write(paste0("render_error=", render_error), file = render_log, append = TRUE)
  stop(render_error)
}
if (!file.exists(output_pdf_temp) || file.info(output_pdf_temp)$size < 10000) {
  stop("Knit finished but the expected PDF is missing or unexpectedly small; inspect the render log.")
}
if (!file.copy(output_pdf_temp, output_pdf, overwrite = TRUE)) {
  stop("PDF was rendered to a temporary file but could not be copied to the package output directory.")
}
for (panel in LETTERS[1:4]) {
  if (!file.exists(panel_pdf_temp[[panel]]) || file.info(panel_pdf_temp[[panel]])$size < 10000) {
    stop("Missing or unexpectedly small standalone panel PDF: ", panel)
  }
  panel_output_dir <- file.path(project_root, paste0("Panel_", panel), "output")
  dir.create(panel_output_dir, recursive = TRUE, showWarnings = FALSE)
  panel_pdf <- file.path(panel_output_dir, paste0("Figure2_panel_", panel, ".pdf"))
  if (!file.copy(panel_pdf_temp[[panel]], panel_pdf, overwrite = TRUE)) {
    stop("Could not copy standalone panel PDF into output/: ", panel)
  }
}
write("render_status=success", file = render_log, append = TRUE)
message("Rendered: ", output_pdf)
