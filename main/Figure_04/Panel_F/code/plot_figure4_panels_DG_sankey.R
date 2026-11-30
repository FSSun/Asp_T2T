#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(ggplot2)
  library(tibble)
})

args <- commandArgs(trailingOnly = TRUE)
input_dir <- if (length(args) >= 1) args[[1]] else "input_data"
output_dir <- if (length(args) >= 2) args[[2]] else "output"
selected_panel <- if (length(args) >= 3) toupper(args[[3]]) else "ALL"
if (!selected_panel %in% c("ALL", "D", "E", "F", "G")) {
  stop("selected_panel must be ALL, D, E, F, or G")
}
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

flow <- read_tsv(file.path(input_dir, "paired_transition_counts.tsv"), show_col_types = FALSE)
predictions <- read_csv(file.path(input_dir, "Source_prediction_counts_pooled.csv"), show_col_types = FALSE) %>%
  filter(fungal_load_reads == 10000)

types <- c("Correct species", "Incorrect species", "Unresolved within Aspergillus",
           "Unclassified", "Host-filtered")
palette <- c(
  "Correct species" = "#8FB5A0", "Incorrect species" = "#D19B86",
  "Unresolved within Aspergillus" = "#A8A0B8", "Unclassified" = "#D5D7D8",
  "Host-filtered" = "#575757"
)
panel_species <- c(
  D = "Aspergillus fumigatus", E = "Aspergillus lentulus",
  F = "Aspergillus ochraceus", G = "Aspergillus niger"
)

make_panel <- function(species, tag) {
  z <- flow %>%
    filter(target_species == species) %>%
    arrange(match(from, types), match(to, types)) %>%
    mutate(pct = 100 * reads / sum(reads))
  stopifnot(nrow(z) > 0)

  left <- z %>% group_by(from) %>% summarise(pct = sum(pct), .groups = "drop") %>%
    arrange(match(from, types)) %>%
    mutate(top = 100 - c(0, head(cumsum(pct), -1)), bottom = top - pct)
  right <- z %>% group_by(to) %>% summarise(pct = sum(pct), .groups = "drop") %>%
    arrange(match(to, types)) %>%
    mutate(top = 100 - c(0, head(cumsum(pct), -1)), bottom = top - pct)

  z <- z %>%
    left_join(select(left, from, start = top), by = "from") %>%
    group_by(from) %>% mutate(lt = start - c(0, head(cumsum(pct), -1)), lb = lt - pct) %>%
    ungroup() %>% arrange(match(to, types), match(from, types)) %>%
    left_join(select(right, to, rstart = top), by = "to") %>%
    group_by(to) %>% mutate(rt = rstart - c(0, head(cumsum(pct), -1)), rb = rt - pct) %>%
    ungroup()

  polygons <- bind_rows(lapply(seq_len(nrow(z)), function(i) {
    v <- z[i, ]; u <- seq(0, 1, length.out = 80); easing <- 3 * u^2 - 2 * u^3
    tibble(x = c(u, rev(u)),
           y = c(v$lb + (v$rb - v$lb) * easing, rev(v$lt + (v$rt - v$lt) * easing)),
           id = i, to = v$to)
  }))

  label_nodes <- function(nodes) {
    nodes <- nodes %>% filter(pct >= 1) %>% mutate(anchor = (top + bottom) / 2) %>% arrange(anchor)
    y <- nodes$anchor
    if (length(y) > 1) for (i in 2:length(y)) y[i] <- max(y[i], y[i - 1] + 10)
    nodes$y_label <- y
    nodes
  }
  left_labels <- label_nodes(left); right_labels <- label_nodes(right)

  p <- ggplot() +
    geom_polygon(data = polygons, aes(x, y, group = id, fill = to), alpha = 0.6) +
    geom_rect(data = left, aes(xmin = -0.025, xmax = 0.025, ymin = bottom, ymax = top, fill = from)) +
    geom_rect(data = right, aes(xmin = 0.975, xmax = 1.025, ymin = bottom, ymax = top, fill = to)) +
    geom_segment(data = left_labels, aes(x = -0.025, xend = -0.08, y = anchor, yend = y_label), linewidth = 0.2) +
    geom_segment(data = right_labels, aes(x = 1.025, xend = 1.08, y = anchor, yend = y_label), linewidth = 0.2) +
    geom_text(data = left_labels, aes(x = -0.1, y = y_label, label = sprintf("%.1f%%", pct)),
              hjust = 1, size = 2.0) +
    geom_text(data = right_labels, aes(x = 1.1, y = y_label, label = sprintf("%.1f%%", pct)),
              hjust = 0, size = 2.0) +
    annotate("text", x = c(0, 1), y = 110, label = c("Refseq", "Refseq+T2T"), size = 2.3) +
    scale_fill_manual(values = palette, limits = types, drop = FALSE) +
    coord_cartesian(xlim = c(-0.25, 1.25), ylim = c(-69, 116), clip = "off") +
    theme_void(base_family = "Arial") +
    theme(legend.position = "none",
          plot.title = element_text(size = 7.5, face = "italic", hjust = 0.5),
          plot.tag = element_text(size = 9, face = "bold"),
          plot.tag.position = c(0, 1),
          plot.margin = margin(3, 3, 3, 3)) +
    labs(title = sub("Aspergillus ", "A. ", species), tag = tag)

  den <- sum(z$reads)
  top_data <- list()
  for (db in c("RefSeq-only", "RefSeq+T2T26")) {
    v <- predictions %>%
      filter(target_species == species, database == db, predicted != species,
             !predicted %in% c("Above_species_unresolved", "Unclassified", "Host_filtered")) %>%
      group_by(predicted) %>% summarise(reads = sum(reads), .groups = "drop") %>%
      arrange(desc(reads), predicted)
    wrong_node <- sum(z$reads[if (db == "RefSeq-only") z$from == "Incorrect species" else z$to == "Incorrect species"])
    stopifnot(sum(v$reads) == wrong_node)
    top <- head(v, 3); others <- sum(v$reads) - sum(top$reads)
    labels <- bind_rows(top, tibble(predicted = "Others", reads = others)) %>%
      mutate(pct = 100 * reads / den, database = db, rank = row_number())
    top_data[[db]] <- labels %>% mutate(target_species = species)
    x <- if (db == "RefSeq-only") 0 else 1
    totals <- z %>% mutate(category = if (db == "RefSeq-only") from else to) %>%
      group_by(category) %>% summarise(n = sum(reads), .groups = "drop")
    correct <- sum(totals$n[totals$category == "Correct species"])
    anchor <- 100 - 100 * (correct + wrong_node / 2) / den
    labels <- labels %>% mutate(x = x, y = -23 - (rank - 1) * 12,
                                label = paste0(sub("Aspergillus ", "A. ", predicted), "\n",
                                               sprintf("%.2f%%", pct)))
    p <- p +
      annotate("segment", x = x, xend = x, y = anchor, yend = -9,
               linewidth = 0.2, colour = "#A56650") +
      annotate("text", x = x, y = -13,
               label = if (db == "RefSeq-only") "N: incorrect reads" else "T: incorrect reads",
               size = 1.9) +
      geom_text(data = labels, aes(x, y, label = label), inherit.aes = FALSE,
                size = 1.8, lineheight = 0.9)
  }
  list(plot = p, top_data = bind_rows(top_data))
}

panels <- if (selected_panel == "ALL") names(panel_species) else selected_panel
all_top_data <- list()
for (tag in panels) {
  result <- make_panel(panel_species[[tag]], tag)
  all_top_data[[tag]] <- result$top_data
  ggsave(file.path(output_dir, paste0("Figure4", tag, "_classification_transitions.pdf")),
         result$plot, width = 55, height = 100, units = "mm", device = cairo_pdf, bg = "white")
  ggsave(file.path(output_dir, paste0("Figure4", tag, "_classification_transitions.png")),
         result$plot, width = 55, height = 100, units = "mm", dpi = 600,
         device = ragg::agg_png, bg = "white")
}
write_tsv(bind_rows(all_top_data), file.path(output_dir, "Top3_wrong_species_plus_others.tsv"))
