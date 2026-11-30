#!/usr/bin/env Rscript

# Rebuild Figure 2C as 26 independent, display-order-optimised circos plots.
# The visual language follows the original Figure 2C: two coloured genome tracks,
# transparent synteny ribbons, a species title, and the two genome labels below the circle.

suppressPackageStartupMessages({
  library(circlize)
  library(viridisLite)
  library(svglite)
})

parse_args <- function() {
  args <- commandArgs(trailingOnly = TRUE)
  out <- list()
  index <- 1
  while (index <= length(args)) {
    key <- args[[index]]
    if (!startsWith(key, "--") || index == length(args)) {
      stop("Expected arguments in the form --name value")
    }
    out[[sub("^--", "", key)]] <- args[[index + 1]]
    index <- index + 2
  }
  required <- c("manifest", "input-root", "output-root")
  missing <- required[!required %in% names(out)]
  if (length(missing)) stop("Missing required argument(s): ", paste(missing, collapse = ", "))
  out
}

parse_sample_option_overrides <- function(value, known_samples, option_name, allowed_values) {
  if (is.null(value) || !nzchar(value)) return(character())
  entries <- trimws(strsplit(value, ",", fixed = TRUE)[[1]])
  entries <- entries[nzchar(entries)]
  overrides <- character()
  for (entry in entries) {
    parts <- trimws(strsplit(entry, "=", fixed = TRUE)[[1]])
    if (length(parts) != 2L || !nzchar(parts[[1]]) || !nzchar(parts[[2]])) {
      stop(option_name, " overrides must use sample_id=value entries")
    }
    if (!parts[[1]] %in% known_samples) stop("Unknown sample in ", option_name, ": ", parts[[1]])
    if (!parts[[2]] %in% allowed_values) {
      stop("Invalid ", option_name, " value for ", parts[[1]], ": ", parts[[2]])
    }
    overrides[[parts[[1]]]] <- parts[[2]]
  }
  overrides
}

parse_sample_list <- function(value, known_samples, option_name) {
  if (is.null(value) || !nzchar(value)) return(character())
  samples <- trimws(strsplit(value, ",", fixed = TRUE)[[1]])
  samples <- samples[nzchar(samples)]
  missing_samples <- setdiff(samples, known_samples)
  if (length(missing_samples)) stop("Unknown sample in ", option_name, ": ", paste(missing_samples, collapse = ", "))
  unique(samples)
}

read_lengths <- function(path) {
  tab <- read.delim(path, stringsAsFactors = FALSE, check.names = FALSE)
  if (!all(c("contig", "length_bp") %in% names(tab))) stop("Invalid length table: ", path)
  tab$length_bp <- as.numeric(tab$length_bp)
  tab <- tab[is.finite(tab$length_bp) & tab$length_bp > 0 & !duplicated(tab$contig), , drop = FALSE]
  tab
}

weighted_mean_or_na <- function(values, weights) {
  keep <- is.finite(values) & is.finite(weights) & weights > 0
  if (!any(keep)) return(NA_real_)
  weighted.mean(values[keep], weights[keep])
}

alpha_colour <- function(colour, alpha = 0.12) {
  grDevices::adjustcolor(colour, alpha.f = alpha)
}

make_order_against_anchor <- function(blocks, target, anchor, target_column, anchor_column,
                                      anchor_start_column, anchor_end_column) {
  anchor_index <- setNames(anchor$input_order, anchor$contig)
  target_index <- setNames(target$input_order, target$contig)
  block_mid <- (pmin(blocks[[anchor_start_column]], blocks[[anchor_end_column]]) +
                pmax(blocks[[anchor_start_column]], blocks[[anchor_end_column]])) / 2

  detail <- lapply(target$contig, function(target_contig) {
    x <- blocks[blocks[[target_column]] == target_contig, , drop = FALSE]
    if (!nrow(x)) {
      return(data.frame(
        contig = target_contig, aligned_bp = 0, dominant_anchor = "", anchor_index = Inf,
        anchor_midpoint = Inf, forward_bp = 0, reverse_bp = 0, display_reverse = FALSE,
        n_anchor_contigs = 0, input_order = unname(target_index[[target_contig]]),
        stringsAsFactors = FALSE
      ))
    }
    by_anchor <- aggregate(x$ref_aln_bp, by = list(anchor_contig = x[[anchor_column]]), FUN = sum)
    names(by_anchor)[2] <- "aligned_bp"
    by_anchor$anchor_index <- unname(anchor_index[by_anchor$anchor_contig])
    by_anchor <- by_anchor[order(-by_anchor$aligned_bp, by_anchor$anchor_index, by_anchor$anchor_contig), , drop = FALSE]
    dominant <- by_anchor$anchor_contig[[1]]
    x_dom <- x[x[[anchor_column]] == dominant, , drop = FALSE]
    forward_bp <- sum(x$ref_aln_bp[x$orientation == "forward"])
    reverse_bp <- sum(x$ref_aln_bp[x$orientation == "reverse"])
    data.frame(
      contig = target_contig,
      aligned_bp = sum(x$ref_aln_bp),
      dominant_anchor = dominant,
      anchor_index = unname(anchor_index[[dominant]]),
      anchor_midpoint = weighted_mean_or_na(
        block_mid[blocks[[target_column]] == target_contig & blocks[[anchor_column]] == dominant],
        x_dom$ref_aln_bp
      ),
      forward_bp = forward_bp,
      reverse_bp = reverse_bp,
      display_reverse = reverse_bp > forward_bp,
      n_anchor_contigs = nrow(by_anchor),
      input_order = unname(target_index[[target_contig]]),
      stringsAsFactors = FALSE
    )
  })
  detail <- do.call(rbind, detail)
  detail[order(detail$anchor_index, detail$anchor_midpoint, -detail$aligned_bp, detail$input_order,
               na.last = TRUE), , drop = FALSE]
}

preserve_anchor_order <- function(anchor) {
  data.frame(
    contig = anchor$contig,
    aligned_bp = NA_real_,
    dominant_anchor = anchor$contig,
    anchor_index = anchor$input_order,
    anchor_midpoint = NA_real_,
    forward_bp = NA_real_,
    reverse_bp = NA_real_,
    display_reverse = FALSE,
    n_anchor_contigs = 1L,
    input_order = anchor$input_order,
    stringsAsFactors = FALSE
  )
}

apply_display_orientation <- function(blocks, contig_column, lengths, reverse_flags, prefix) {
  start_name <- paste0(prefix, "_start_draw")
  end_name <- paste0(prefix, "_end_draw")
  raw_start <- paste0(prefix, "_start")
  raw_end <- paste0(prefix, "_end")
  blocks[[start_name]] <- pmin(blocks[[raw_start]], blocks[[raw_end]])
  blocks[[end_name]] <- pmax(blocks[[raw_start]], blocks[[raw_end]])
  reverse_rows <- unname(reverse_flags[blocks[[contig_column]]])
  reverse_rows[is.na(reverse_rows)] <- FALSE
  if (any(reverse_rows)) {
    block_lengths <- unname(lengths[blocks[[contig_column]][reverse_rows]])
    lower <- blocks[[start_name]][reverse_rows]
    upper <- blocks[[end_name]][reverse_rows]
    blocks[[start_name]][reverse_rows] <- block_lengths - upper
    blocks[[end_name]][reverse_rows] <- block_lengths - lower
  }
  blocks
}

order_target_by_displayed_anchor <- function(blocks, target, anchor, target_column, anchor_column,
                                             anchor_start_column, anchor_end_column,
                                             anchor_reverse_flags) {
  anchor_lengths <- setNames(anchor$length_bp, anchor$contig)
  anchor_offsets <- setNames(c(0, cumsum(anchor$length_bp)[-nrow(anchor)]), anchor$contig)
  details <- lapply(target$contig, function(target_contig) {
    x <- blocks[blocks[[target_column]] == target_contig, , drop = FALSE]
    if (!nrow(x)) {
      return(data.frame(contig = target_contig, displayed_anchor_position = -Inf,
                        stringsAsFactors = FALSE))
    }
    midpoint <- (pmin(x[[anchor_start_column]], x[[anchor_end_column]]) +
                 pmax(x[[anchor_start_column]], x[[anchor_end_column]])) / 2
    reverse_rows <- unname(anchor_reverse_flags[x[[anchor_column]]])
    reverse_rows[is.na(reverse_rows)] <- FALSE
    if (any(reverse_rows)) {
      midpoint[reverse_rows] <- unname(anchor_lengths[x[[anchor_column]][reverse_rows]]) - midpoint[reverse_rows]
    }
    displayed_position <- unname(anchor_offsets[x[[anchor_column]]]) + midpoint
    data.frame(
      contig = target_contig,
      displayed_anchor_position = weighted_mean_or_na(displayed_position, x$ref_aln_bp),
      stringsAsFactors = FALSE
    )
  })
  details <- do.call(rbind, details)
  target <- merge(target, details, by = "contig", all.x = TRUE, sort = FALSE)
  target[order(-target$displayed_anchor_position, -target$aligned_bp, target$input_order,
               na.last = TRUE), , drop = FALSE]
}

prepare_panel <- function(row, input_root, min_contig_bp = 10000, min_block_bp = 10000, max_links = 500,
                          reverse_reference_order = FALSE, study_orientation = "auto",
                          reference_orientation = "auto", order_by_displayed_anchor = FALSE) {
  sample_id <- row[["sample_id"]]
  table_dir <- file.path(input_root, sample_id, "03_tables")
  reference <- read_lengths(file.path(table_dir, "reference_contig_lengths.tsv"))
  query <- read_lengths(file.path(table_dir, "query_contig_lengths.tsv"))
  blocks <- read.delim(file.path(table_dir, "synteny_blocks_q90_l1000.tsv"), stringsAsFactors = FALSE, check.names = FALSE)

  required <- c("ref_start", "ref_end", "query_start", "query_end", "ref_aln_bp", "query_aln_bp", "identity_pct", "ref_contig", "query_contig")
  if (!all(required %in% names(blocks))) stop("Invalid synteny block table for ", sample_id)
  for (field in c("ref_start", "ref_end", "query_start", "query_end", "ref_aln_bp", "query_aln_bp", "identity_pct")) blocks[[field]] <- as.numeric(blocks[[field]])

  reference <- reference[reference$length_bp >= min_contig_bp, , drop = FALSE]
  query <- query[query$length_bp >= min_contig_bp, , drop = FALSE]
  blocks <- blocks[
    blocks$ref_contig %in% reference$contig & blocks$query_contig %in% query$contig &
      is.finite(blocks$ref_aln_bp) & blocks$ref_aln_bp >= min_block_bp,
    , drop = FALSE
  ]
  if (!nrow(reference) || !nrow(query) || !nrow(blocks)) stop("No drawable contigs or blocks for ", sample_id)

  reference$input_order <- seq_len(nrow(reference))
  query$input_order <- seq_len(nrow(query))
  blocks$orientation <- ifelse((blocks$ref_end - blocks$ref_start) * (blocks$query_end - blocks$query_start) < 0,
                               "reverse", "forward")

  # Preserve the contig order of the less fragmented assembly.  The other assembly
  # is ordered by its dominant syntenic anchor and, if supported by its total aligned
  # span, reversed as a whole contig for display.  This minimizes artificial ribbon
  # crossings while retaining a reproducible, assembly-aware ordering rule.
  anchor_side <- if (nrow(reference) <= nrow(query)) "reference" else "study"
  if (anchor_side == "reference") {
    ref_detail <- preserve_anchor_order(reference)
    query_detail <- make_order_against_anchor(blocks, query, reference,
                                               "query_contig", "ref_contig", "ref_start", "ref_end")
  } else {
    query_detail <- preserve_anchor_order(query)
    ref_detail <- make_order_against_anchor(blocks, reference, query,
                                             "ref_contig", "query_contig", "query_start", "query_end")
  }
  reference <- merge(reference, ref_detail[, setdiff(names(ref_detail), "input_order"), drop = FALSE],
                     by = "contig", all.x = TRUE, sort = FALSE)
  query <- merge(query, query_detail[, setdiff(names(query_detail), "input_order"), drop = FALSE],
                 by = "contig", all.x = TRUE, sort = FALSE)
  # circlize places the two consecutive genome arcs on opposite sides of the circle.
  # Reversing the full reference list makes homologous contigs face each other rather
  # than connect diagonally across the centre; this removes the artificial "orange-slice"
  # appearance while preserving the underlying coordinates.
  reference <- reference[order(reference$anchor_index, reference$anchor_midpoint, -reference$aligned_bp,
                               reference$input_order, na.last = TRUE), , drop = FALSE]
  if (reverse_reference_order) reference <- reference[rev(seq_len(nrow(reference))), , drop = FALSE]
  query <- query[order(query$anchor_index, query$anchor_midpoint, -query$aligned_bp,
                       query$input_order, na.last = TRUE), , drop = FALSE]
  if (study_orientation == "anchor-aware") {
    # In the opposed two-arc layout, coordinates on the study side run in the
    # opposite physical direction when the reference is the ordering anchor.
    # Therefore forward study-reference matches need a display flip, while true
    # reverse matches do not.  When the study assembly is the anchor, the existing
    # reference-side orientation transform already encodes this relationship.
    if (anchor_side == "reference") {
      mapped_query <- is.finite(query$aligned_bp) & query$aligned_bp > 0
      query$display_reverse[mapped_query] <- !query$display_reverse[mapped_query]
    }
  } else if (study_orientation == "none") {
    query$display_reverse <- FALSE
  } else if (study_orientation == "invert") {
    query$display_reverse <- !query$display_reverse
  } else if (study_orientation != "auto") {
    stop("Invalid study_orientation: ", study_orientation)
  }
  if (reference_orientation == "none") {
    reference$display_reverse <- FALSE
  } else if (reference_orientation == "invert") {
    reference$display_reverse <- !reference$display_reverse
  } else if (reference_orientation != "auto") {
    stop("Invalid reference_orientation: ", reference_orientation)
  }
  if (order_by_displayed_anchor) {
    if (anchor_side != "study") {
      stop("--order-by-displayed-anchor is only supported when the study genome is the ordering anchor")
    }
    reference <- order_target_by_displayed_anchor(
      blocks, reference, query, "ref_contig", "query_contig", "query_start", "query_end",
      setNames(query$display_reverse, query$contig)
    )
  }
  reference$display_order <- seq_len(nrow(reference))
  query$display_order <- seq_len(nrow(query))

  blocks <- apply_display_orientation(blocks, "ref_contig", setNames(reference$length_bp, reference$contig),
                                      setNames(reference$display_reverse, reference$contig), "ref")
  blocks <- apply_display_orientation(blocks, "query_contig", setNames(query$length_bp, query$contig),
                                      setNames(query$display_reverse, query$contig), "query")
  blocks$ref_sector <- paste0("Reference::", blocks$ref_contig)
  blocks$query_sector <- paste0("Study::", blocks$query_contig)
  blocks$pair <- paste(blocks$ref_contig, blocks$query_contig, sep = " || ")
  blocks <- blocks[order(-blocks$ref_aln_bp, -blocks$identity_pct), , drop = FALSE]
  blocks_draw <- head(blocks, max_links)

  list(reference = reference, query = query, blocks_all = blocks, blocks_draw = blocks_draw, anchor_side = anchor_side)
}

plot_panel <- function(prepared, row, file, device = c("pdf", "png", "svg"), sector_layout = "study-reference",
                       text_scale = 1) {
  device <- match.arg(device)
  reference <- prepared$reference
  query <- prepared$query
  blocks <- prepared$blocks_draw
  if (device == "pdf") {
    pdf(file, width = 10, height = 10, useDingbats = FALSE)
  } else if (device == "png") {
    png(file, width = 3000, height = 3000, res = 300)
  } else {
    svglite::svglite(file, width = 10, height = 10, system_fonts = list(sans = "Arial"))
  }
  on.exit({ try(circos.clear(), silent = TRUE); dev.off() }, add = TRUE)

  query_sectors <- paste0("Study::", query$contig)
  ref_sectors <- paste0("Reference::", reference$contig)
  if (sector_layout == "study-reference") {
    sectors <- c(query_sectors, ref_sectors)
    lengths <- c(query$length_bp, reference$length_bp)
  } else if (sector_layout == "reference-study") {
    sectors <- c(ref_sectors, query_sectors)
    lengths <- c(reference$length_bp, query$length_bp)
  } else {
    stop("Invalid sector_layout: ", sector_layout)
  }
  genome <- data.frame(chr = sectors, start = 0, end = lengths, stringsAsFactors = FALSE)
  gap <- max(0.25, 360 / (length(sectors) * 10))

  circos.clear()
  circos.par(
    start.degree = 90, gap.degree = gap, track.margin = c(0.01, 0.01), cell.padding = c(0, 0, 0, 0),
    canvas.xlim = c(-1.22, 1.22), canvas.ylim = c(-1.22, 1.16)
  )
  circos.genomicInitialize(genome, plotType = NULL)
  circos.track(
    ylim = c(0, 1), bg.border = NA, track.height = 0.055,
    panel.fun = function(x, y) {
      sector <- get.cell.meta.data("sector.index")
      xlim <- get.cell.meta.data("xlim")
      fill <- if (startsWith(sector, "Reference::")) "#8FCB8C" else "#82B9D3"
      circos.rect(xlim[1], 0, xlim[2], 1, col = fill, border = fill, lwd = 0.45)
    }
  )
  circos.track(
    ylim = c(0, 1), bg.border = NA, track.height = 0.018,
    panel.fun = function(x, y) {
      sector <- get.cell.meta.data("sector.index")
      xlim <- get.cell.meta.data("xlim")
      fill <- if (startsWith(sector, "Reference::")) "#E8F3E8" else "#EAF5FA"
      circos.rect(xlim[1], 0, xlim[2], 1, col = fill, border = NA)
    }
  )

  pairs <- unique(blocks$pair)
  if (length(pairs) <= 8) {
    palette <- c("#7789AF", "#79AF7E", "#D3765E", "#E289B9", "#66B096", "#9A4D2A", "#E5C494", "#D9D9D9")[seq_along(pairs)]
  } else {
    palette <- viridis(length(pairs), option = "D", begin = 0.08, end = 0.92)
  }
  names(palette) <- pairs
  for (i in seq_len(nrow(blocks))) {
    block <- blocks[i, , drop = FALSE]
    circos.link(
      block$ref_sector,
      c(block$ref_start_draw, block$ref_end_draw),
      block$query_sector,
      c(block$query_start_draw, block$query_end_draw),
      col = alpha_colour(palette[[block$pair]], 0.08), border = NA
    )
  }

  par(xpd = NA)
  # Keep only the species name above the circle and the two assembly labels below.
  # No additional corner legend or subtitle is drawn.
  text(0, 1.10, labels = row[["species_label"]], cex = 1.18 * text_scale, font = 3)
  if (sector_layout == "reference-study") {
    text(-0.62, -1.10, labels = row[["sample_id"]], cex = 0.95 * text_scale)
    text(0.62, -1.10, labels = row[["reference_accession"]], cex = 0.95 * text_scale)
  } else {
    text(-0.62, -1.10, labels = row[["reference_accession"]], cex = 0.95 * text_scale)
    text(0.62, -1.10, labels = row[["sample_id"]], cex = 0.95 * text_scale)
  }
}

args <- parse_args()
manifest <- read.delim(args[["manifest"]], stringsAsFactors = FALSE, check.names = FALSE)
sample_ids <- args[["sample-ids"]]
if (!is.null(sample_ids)) {
  requested_ids <- trimws(strsplit(sample_ids, ",", fixed = TRUE)[[1]])
  requested_ids <- requested_ids[nzchar(requested_ids)]
  missing_ids <- setdiff(requested_ids, manifest$sample_id)
  if (length(missing_ids)) stop("Unknown --sample-ids value(s): ", paste(missing_ids, collapse = ", "))
  manifest <- manifest[manifest$sample_id %in% requested_ids, , drop = FALSE]
}
input_root <- args[["input-root"]]
output_root <- args[["output-root"]]
reference_order_direction <- if (is.null(args[["reference-order"]])) "reverse" else args[["reference-order"]]
if (!reference_order_direction %in% c("forward", "reverse")) stop("--reference-order must be forward or reverse")
sector_layout <- if (is.null(args[["sector-layout"]])) "reference-study" else args[["sector-layout"]]
if (!sector_layout %in% c("study-reference", "reference-study")) {
  stop("--sector-layout must be study-reference or reference-study")
}
study_orientation <- if (is.null(args[["study-orientation"]])) "anchor-aware" else args[["study-orientation"]]
if (!study_orientation %in% c("anchor-aware", "auto", "none", "invert")) {
  stop("--study-orientation must be anchor-aware, auto, none, or invert")
}
reference_orientation <- if (is.null(args[["reference-orientation"]])) "auto" else args[["reference-orientation"]]
if (!reference_orientation %in% c("auto", "none", "invert")) {
  stop("--reference-orientation must be auto, none, or invert")
}
order_by_displayed_anchor <- if (is.null(args[["order-by-displayed-anchor"]])) FALSE else {
  value <- tolower(args[["order-by-displayed-anchor"]])
  if (!value %in% c("true", "false")) stop("--order-by-displayed-anchor must be true or false")
  value == "true"
}
study_orientation_overrides <- parse_sample_option_overrides(
  args[["study-orientation-overrides"]], manifest$sample_id, "--study-orientation-overrides",
  c("anchor-aware", "auto", "none", "invert")
)
reference_orientation_overrides <- parse_sample_option_overrides(
  args[["reference-orientation-overrides"]], manifest$sample_id, "--reference-orientation-overrides",
  c("auto", "none", "invert")
)
displayed_anchor_order_samples <- parse_sample_list(
  args[["order-by-displayed-anchor-samples"]], manifest$sample_id,
  "--order-by-displayed-anchor-samples"
)
text_scale <- if (is.null(args[["text-scale"]])) 1 else suppressWarnings(as.numeric(args[["text-scale"]]))
if (!is.finite(text_scale) || text_scale <= 0) stop("--text-scale must be a positive number")
figure_dir <- file.path(output_root, "figures", "individual")
order_dir <- file.path(output_root, "contig_order")
qa_dir <- file.path(output_root, "qa")
dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(order_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(qa_dir, recursive = TRUE, showWarnings = FALSE)

summary_rows <- list()
for (i in seq_len(nrow(manifest))) {
  row <- manifest[i, , drop = FALSE]
  sample_id <- row$sample_id
  message("Plotting ", sample_id)
  sample_study_orientation <- study_orientation
  if (sample_id %in% names(study_orientation_overrides)) {
    sample_study_orientation <- study_orientation_overrides[[sample_id]]
  }
  sample_reference_orientation <- reference_orientation
  if (sample_id %in% names(reference_orientation_overrides)) {
    sample_reference_orientation <- reference_orientation_overrides[[sample_id]]
  }
  sample_order_by_displayed_anchor <- order_by_displayed_anchor || sample_id %in% displayed_anchor_order_samples
  prepared <- prepare_panel(
    row, input_root,
    reverse_reference_order = reference_order_direction == "reverse",
    study_orientation = sample_study_orientation,
    reference_orientation = sample_reference_orientation,
    order_by_displayed_anchor = sample_order_by_displayed_anchor
  )
  plot_panel(prepared, row, file.path(figure_dir, paste0(sample_id, "_circos.pdf")), "pdf", sector_layout, text_scale)
  plot_panel(prepared, row, file.path(figure_dir, paste0(sample_id, "_circos.png")), "png", sector_layout, text_scale)
  plot_panel(prepared, row, file.path(figure_dir, paste0(sample_id, "_circos.svg")), "svg", sector_layout, text_scale)

  reference_order <- prepared$reference[, c("display_order", "contig", "length_bp", "dominant_anchor", "anchor_index", "anchor_midpoint", "aligned_bp", "forward_bp", "reverse_bp", "display_reverse", "n_anchor_contigs", "input_order")]
  names(reference_order)[names(reference_order) == "contig"] <- "reference_contig"
  reference_order$sample_id <- sample_id
  write.table(reference_order, file.path(order_dir, paste0(sample_id, "_reference_display_order.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  query_order <- prepared$query[, c("display_order", "contig", "length_bp", "dominant_anchor", "anchor_index", "anchor_midpoint", "aligned_bp", "forward_bp", "reverse_bp", "display_reverse", "n_anchor_contigs", "input_order")]
  names(query_order)[names(query_order) == "contig"] <- "study_contig"
  query_order$sample_id <- sample_id
  write.table(query_order, file.path(order_dir, paste0(sample_id, "_study_display_order.tsv")),
              sep = "\t", quote = FALSE, row.names = FALSE)
  summary_rows[[length(summary_rows) + 1]] <- data.frame(
    sample_id = sample_id,
    species_name = row$species_name,
    reference_accession = row$reference_accession,
    reference_contigs_displayed = nrow(prepared$reference),
    query_contigs_displayed = nrow(prepared$query),
    blocks_q90_l1000_ge10kb = nrow(prepared$blocks_all),
    blocks_drawn = nrow(prepared$blocks_draw),
    ordering_anchor = prepared$anchor_side,
    reference_order = reference_order_direction,
    reference_orientation = sample_reference_orientation,
    reference_order_by_displayed_anchor = sample_order_by_displayed_anchor,
    sector_layout = sector_layout,
    study_orientation = sample_study_orientation,
    text_scale = text_scale,
    reference_contigs_reversed_for_display = sum(prepared$reference$display_reverse),
    study_contigs_reversed_for_display = sum(prepared$query$display_reverse),
    stringsAsFactors = FALSE
  )
}
summary_table <- do.call(rbind, summary_rows)
write.table(summary_table, file.path(qa_dir, "figure2c_26strain_plot_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
