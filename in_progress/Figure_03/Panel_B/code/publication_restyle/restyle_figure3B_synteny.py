#!/usr/bin/env python3
"""Recompose and restyle the current Figure 3B synteny panels.

This script changes only the presentation of the packaged V7 vector panels.
It does not rerun pairwise genome alignments or alter their underlying blocks.
"""

from __future__ import annotations

import colorsys
import csv
import io
from pathlib import Path

import pymupdf as fitz
from pypdf import PdfReader, PdfWriter
from pypdf.generic import ContentStream, FloatObject, NameObject


PANEL_DIR = Path(__file__).resolve().parents[2]
INPUT_DIR = PANEL_DIR / "input_data" / "publication_restyle"
OUTPUT_DIR = PANEL_DIR / "output" / "publication_restyle"
INDIVIDUAL_DIR = INPUT_DIR / "individual_panels"
SUMMARY_FILE = INPUT_DIR / "contig_summary.tsv"

MAIN_NAME = "Figure3B_synteny_12species_publication-restyle_150x117mm"
SUPP_NAME = "Figure3B_synteny_supp14_publication-restyle_150x156mm"


def read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def read_inputs() -> tuple[list[dict[str, str]], list[dict[str, str]], dict[str, dict[str, str]]]:
    main = read_tsv(INPUT_DIR / "main12_manifest.tsv")
    supplement = read_tsv(INPUT_DIR / "supplement14_manifest.tsv")
    summary_rows = read_tsv(SUMMARY_FILE)
    counts = {row["sample_id"]: row for row in summary_rows}

    if len(main) != 12 or len(supplement) != 14:
        raise ValueError(f"Expected 12 main and 14 supplement rows; got {len(main)} and {len(supplement)}")
    for label, rows in (("main", main), ("supplement", supplement)):
        ids = [row["sample_id"] for row in rows]
        if len(ids) != len(set(ids)):
            raise ValueError(f"Duplicate sample IDs in {label} manifest")
    for row in main + supplement:
        sample = row["sample_id"]
        if sample not in counts:
            raise ValueError(f"No contig-count metadata for {sample}")
        if not (INDIVIDUAL_DIR / f"{sample}_circos.pdf").is_file():
            raise FileNotFoundError(INDIVIDUAL_DIR / f"{sample}_circos.pdf")
    return main, supplement, counts


def restyle_panel(sample_id: str, counts: dict[str, dict[str, str]]) -> fitz.Document:
    source_pdf = INDIVIDUAL_DIR / f"{sample_id}_circos.pdf"
    writer = PdfWriter(clone_from=source_pdf)
    page = writer.pages[0]

    # Raise the ribbon opacity while retaining the original vector paths.
    resources = page.get("/Resources").get_object()
    ext_gstate = resources.get("/ExtGState", {}).get_object()
    for graphics_state in ext_gstate.values():
        state = graphics_state.get_object()
        for key in ("/ca", "/CA"):
            if key in state and float(state[key]) < 0.9:
                state[NameObject(key)] = FloatObject(0.55)

    # Increase saturation/contrast of existing colored ribbons without
    # changing their geometry or assigning new colors by biological class.
    content = ContentStream(page.get_contents(), writer)
    for operands, operator in content.operations:
        if operator in (b"rg", b"RG", b"scn", b"SCN") and len(operands) == 3:
            rgb = [float(value) for value in operands]
            hue, lightness, saturation = colorsys.rgb_to_hls(*rgb)
            if saturation > 0.08:
                rgb = colorsys.hls_to_rgb(hue, 0.40, max(0.55, saturation))
                operands[:] = [FloatObject(value) for value in rgb]
    page.replace_contents(content)

    buffer = io.BytesIO()
    writer.write(buffer)
    document = fitz.open(stream=buffer.getvalue(), filetype="pdf")
    page = document[0]

    # Dark outlines and alternating band lightness improve contig separation.
    row = counts[sample_id]
    band_count = int(row["reference_contigs_displayed"]) + int(row["query_contigs_displayed"])
    for index, drawing in enumerate(page.get_drawings()[:band_count]):
        shape = page.new_shape()
        for item in drawing["items"]:
            if item[0] == "l":
                shape.draw_line(item[1], item[2])
            elif item[0] == "c":
                shape.draw_bezier(*item[1:])
        fill = drawing["fill"]
        if fill:
            factor = 1.0 if index % 2 == 0 else 0.70
            adjusted = tuple(channel * factor for channel in fill)
            shape.finish(color=(0.12, 0.18, 0.22), fill=adjusted, width=0.9, closePath=True)
            shape.commit()
    return document


def compose(
    rows: list[dict[str, str]],
    counts: dict[str, dict[str, str]],
    name: str,
    columns: int,
    width_mm: float,
    height_mm: float,
) -> None:
    document = fitz.open()
    page = document.new_page(width=width_mm * 72 / 25.4, height=height_mm * 72 / 25.4)
    row_count = (len(rows) + columns - 1) // columns
    cell_width = page.rect.width / columns
    cell_height = page.rect.height / row_count

    for index, row in enumerate(rows):
        x = (index % columns) * cell_width
        y = (index // columns) * cell_height
        panel = restyle_panel(row["sample_id"], counts)
        page.show_pdf_page(
            fitz.Rect(x + 3, y + 15, x + cell_width - 3, y + cell_height - 23),
            panel,
            0,
            clip=fitz.Rect(55, 85, 665, 615),
        )
        labels = (
            (row["species_label"], 8.0, "heit", y + 10),
            (row["sample_id"], 6.0, "helv", y + cell_height - 13),
            (row["reference_accession"], 5.7, "helv", y + cell_height - 4),
        )
        for label, size, font, baseline in labels:
            text_width = fitz.get_text_length(label, fontname=font, fontsize=size)
            page.insert_text(
                (x + (cell_width - text_width) / 2, baseline),
                label,
                fontsize=size,
                fontname=font,
            )

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    pdf_path = OUTPUT_DIR / f"{name}.pdf"
    document.save(pdf_path, garbage=4, deflate=True)
    (OUTPUT_DIR / f"{name}.svg").write_text(
        page.get_svg_image(text_as_path=False), encoding="utf-8"
    )
    page.get_pixmap(matrix=fitz.Matrix(3, 3), alpha=False).save(
        OUTPUT_DIR / f"{name}_preview.png"
    )

    expected = fitz.Rect(0, 0, width_mm * 72 / 25.4, height_mm * 72 / 25.4)
    if abs(page.rect.width - expected.width) > 0.02 or abs(page.rect.height - expected.height) > 0.02:
        raise RuntimeError(f"Unexpected page dimensions for {pdf_path}: {page.rect}")
    print(f"Wrote {pdf_path.name}: {width_mm:g} x {height_mm:g} mm")


def main() -> None:
    main_rows, supplement_rows, counts = read_inputs()
    compose(main_rows, counts, MAIN_NAME, columns=4, width_mm=150, height_mm=117)
    compose(supplement_rows, counts, SUPP_NAME, columns=4, width_mm=150, height_mm=156)


if __name__ == "__main__":
    main()
