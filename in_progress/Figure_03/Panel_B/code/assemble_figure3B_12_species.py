#!/usr/bin/env python3
"""Compose the staged 12 per-isolate synteny SVGs into a 4 x 3 vector panel."""

from pathlib import Path
import csv
import re

PANEL_DIR = Path(__file__).resolve().parents[1]
MANIFEST = PANEL_DIR / "input_data" / "figure3B_12_sample_manifest.tsv"
SVG_DIR = PANEL_DIR / "output" / "current_panel_12_rerender" / "figures" / "individual"
OUT_DIR = PANEL_DIR / "output" / "reproduced"
WIDTH_MM, HEIGHT_MM = 150, 117
COLS, ROWS = 4, 3
CELL_W, CELL_H = WIDTH_MM / COLS, HEIGHT_MM / ROWS


def read_samples():
    with MANIFEST.open(encoding="utf-8", newline="") as handle:
        return [row["sample_id"] for row in csv.DictReader(handle, delimiter="\t")]


def svg_body(path: Path) -> str:
    match = re.search(r"<svg\b[^>]*>(.*)</svg>\s*$", path.read_text(encoding="utf-8"), flags=re.S)
    if not match:
        raise ValueError(f"Could not parse SVG root in {path}")
    return match.group(1)


def main():
    samples = read_samples()
    if len(samples) != 12:
        raise RuntimeError(f"Expected 12 samples in manifest, found {len(samples)}")

    panels = []
    for index, sample in enumerate(samples):
        source = SVG_DIR / f"{sample}_circos.svg"
        if not source.is_file():
            raise FileNotFoundError(source)
        col, row = index % COLS, index // COLS
        panels.append(
            f'<svg x="{col * CELL_W:.4f}mm" y="{row * CELL_H:.4f}mm" '
            f'width="{CELL_W:.4f}mm" height="{CELL_H:.4f}mm" '
            f'viewBox="0 0 720 720" preserveAspectRatio="xMidYMid meet">{svg_body(source)}</svg>'
        )

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    composite = (
        '<?xml version="1.0" encoding="UTF-8"?>\n'
        f'<svg xmlns="http://www.w3.org/2000/svg" xmlns:xlink="http://www.w3.org/1999/xlink" '
        f'width="{WIDTH_MM}mm" height="{HEIGHT_MM}mm" viewBox="0 0 {WIDTH_MM} {HEIGHT_MM}">\n'
        '<rect width="100%" height="100%" fill="white"/>\n'
        + "\n".join(panels)
        + "\n</svg>\n"
    )
    svg_path = OUT_DIR / "Figure3B_synteny_12species_reconstructed_150x117mm.svg"
    svg_path.write_text(composite, encoding="utf-8")
    print(f"Wrote {svg_path}")

    try:
        import cairosvg
    except ImportError:
        print("CairoSVG is not installed; the editable SVG was written, PDF conversion skipped.")
        return
    pdf_path = OUT_DIR / "Figure3B_synteny_12species_reconstructed_150x117mm.pdf"
    cairosvg.svg2pdf(bytestring=composite.encode("utf-8"), write_to=str(pdf_path))
    print(f"Wrote {pdf_path}")


if __name__ == "__main__":
    main()
