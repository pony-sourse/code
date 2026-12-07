"""Assemble verified vector panels as the composite Figure 6."""

import argparse
from io import BytesIO
from pathlib import Path

from pypdf import PdfReader, PdfWriter, Transformation
from reportlab.pdfgen.canvas import Canvas


def compose(folder):
    page_width = 1008
    page_height = 1120
    column_width = 328
    panels = []
    for column, pathway in enumerate(("KEGG", "GO_BP", "Reactome")):
        left = 12 + column * column_width
        panels.append((f"{pathway}_enrichment.pdf", chr(65 + column), left, 798, column_width, 306))
        panels.append((f"{pathway}_chord.pdf", chr(68 + column), left, 386, column_width, 406))
    panels.extend([
        ("Figure_6g_core_network.pdf", "G", 10, 10, 358, 374),
        ("Figure_6h_upset.pdf", "H", 380, 10, 615, 374),
    ])

    labels = BytesIO()
    canvas = Canvas(labels, pagesize=(page_width, page_height))
    canvas.setFont("Helvetica-Bold", 16)
    writer = PdfWriter()
    page = writer.add_blank_page(page_width, page_height)
    for filename, letter, left, bottom, width, height in panels:
        source = PdfReader(folder / filename)
        panel, = source.pages
        w, h = float(panel.mediabox.width), float(panel.mediabox.height)
        scale = min((width - 14) / w, (height - 17) / h)
        x = left + (width - scale * w) / 2
        y = bottom + (height - scale * h) / 2 - 5
        page.merge_transformed_page(panel, Transformation().scale(scale).translate(x, y))
        canvas.drawString(left + 3, bottom + height - 15, letter)
    canvas.save()
    labels.seek(0)
    page.merge_page(PdfReader(labels).pages[0])
    writer.write(folder / "Figure_6.pdf")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("panel_folder", type=Path)
    compose(parser.parse_args().panel_folder)
