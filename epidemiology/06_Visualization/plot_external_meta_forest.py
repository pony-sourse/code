"""Render Supplementary Figure 5 from the four-cohort analysis outputs."""

import argparse
import csv
import math
import os
from pathlib import Path

from reportlab.lib.colors import HexColor
from reportlab.pdfbase import pdfmetrics
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfgen import canvas


MM = 72 / 25.4
WIDTH = 190 * MM
HEIGHT = 184.6 * MM
BURGUNDY, PINK, WHITE, BLACK = "#861322", "#FDF1F3", "#FFFFFF", "#000000"
LEFT, RIGHT = 29, WIDTH - 6
FOREST_LEFT, FOREST_RIGHT = 275, 380
COL = {"study": 33, "exposed": 179, "reference": 263, "estimate": 390, "weight": RIGHT - 4}


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def load_results(root):
    rows = {}
    external = root / "External"
    studies = [row for row in read_csv(external / "four_cohort_first_stage.csv") if row["Model"] == "3"]

    def selected(rows):
        return [row for row in rows if row["Analysis"] == "Leave_out_UKB" and
                row["Model"] == "3" and row["Selected"].upper() == "TRUE"]

    meta = selected(read_csv(external / "four_cohort_meta.csv"))
    weights = selected(read_csv(external / "four_cohort_weights.csv"))
    lookup = {(int(row["Comparison"]), row["Cohort"]): float(row["Weight_pct"]) for row in weights}
    for row in studies:
        block, cohort = int(row["Comparison"]), row["Cohort"]
        if cohort == "UKB":
            rows["B", block, cohort] = dict(row, Panel="B")
        else:
            rows["A", block, cohort] = dict(row, Panel="A", Weight=lookup[block, cohort])
    for row in meta:
        rows["A", int(row["Comparison"]), "Pooled"] = dict(row, Panel="A", Cohort="Pooled", Weight=100)
    expected = {(panel, block, cohort)
                for panel, cohorts in (("A", ("NHANES", "KNHANES", "CHARLS", "Pooled")), ("B", ("UKB",)))
                for block in (1, 2, 3) for cohort in cohorts}
    if set(rows) != expected:
        raise ValueError("Expected nine surveys, three pooled estimates and three UK Biobank contrasts.")
    for row in rows.values():
        lo, point, hi = (float(row[key]) for key in ("L", "OR", "U"))
        if not (math.isfinite(hi) and 0 < lo <= point <= hi):
            raise ValueError(f"Invalid OR interval for {row['Cohort']}.")
    return rows


def register_fonts():
    windows_fonts = Path(os.environ["WINDIR"]) / "Fonts" if "WINDIR" in os.environ else Path(".")
    fonts = [
        (windows_fonts / "arial.ttf", windows_fonts / "arialbd.ttf"),
        (Path("/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf"),
         Path("/usr/share/fonts/truetype/liberation2/LiberationSans-Bold.ttf")),
        (Path("/usr/share/fonts/truetype/liberation/LiberationSans-Regular.ttf"),
         Path("/usr/share/fonts/truetype/liberation/LiberationSans-Bold.ttf")),
    ]
    for regular, bold in fonts:
        if regular.is_file() and bold.is_file():
            pdfmetrics.registerFont(TTFont("Body", str(regular)))
            pdfmetrics.registerFont(TTFont("Bold", str(bold)))
            return
    raise RuntimeError("Install Arial or Liberation Sans to render this figure.")


class ForestPDF:
    def __init__(self, target):
        self.width = 178 * MM
        self.height = 161 * MM
        self.x_scale = self.width / WIDTH
        self.y_scale = self.height / HEIGHT
        self.pdf = canvas.Canvas(str(target), pagesize=(self.width, self.height), initialFontName="Body")
        self.pdf.setTitle("TWFC and MASLD forest plot")
        self.rect(0, 0, WIDTH, HEIGHT, WHITE)

    def text(self, x, y, label, size=9.5, bold=False, align="left", color=BLACK):
        x, y = x * self.x_scale, y * self.y_scale
        size *= 0.89
        font = "Bold" if bold else "Body"
        # Position the middle of an Arial-height uppercase glyph at y.
        baseline = y + size * 0.358
        self.pdf.setFillColor(HexColor(color))
        self.pdf.setFont(font, size)
        draw = {"left": self.pdf.drawString, "right": self.pdf.drawRightString,
                "center": self.pdf.drawCentredString}[align]
        draw(x, self.height - baseline, label)

    def rect(self, x, y, w, h, fill):
        x, y = x * self.x_scale, y * self.y_scale
        w, h = w * self.x_scale, h * self.y_scale
        self.pdf.setFillColor(HexColor(fill))
        self.pdf.rect(x, self.height - y - h, w, h, stroke=0, fill=1)

    def line(self, x1, y1, x2, y2, linewidth, dash=()):
        x1, x2 = x1 * self.x_scale, x2 * self.x_scale
        y1, y2 = y1 * self.y_scale, y2 * self.y_scale
        linewidth *= self.y_scale
        self.pdf.setStrokeColor(HexColor(BLACK))
        self.pdf.setLineWidth(linewidth)
        self.pdf.setLineCap(0)
        self.pdf.setDash(dash)
        self.pdf.line(x1, self.height - y1, x2, self.height - y2)

    def circle(self, x, y):
        x, y = x * self.x_scale, y * self.y_scale
        radius = 3 * self.y_scale
        self.pdf.setFillColor(HexColor(BURGUNDY))
        self.pdf.circle(x, self.height - y, radius, stroke=0, fill=1)

    def diamond(self, lower, point, upper, y):
        xy = [(lower, y), (point, y - 4.35), (upper, y), (point, y + 4.35)]
        xy = [(x * self.x_scale, y0 * self.y_scale) for x, y0 in xy]
        path = self.pdf.beginPath()
        path.moveTo(xy[0][0], self.height - xy[0][1])
        for x, y0 in xy[1:]:
            path.lineTo(x, self.height - y0)
        path.close()
        self.pdf.setFillColor(HexColor(BURGUNDY))
        self.pdf.drawPath(path, stroke=0, fill=1)

    def save(self):
        self.pdf.showPage()
        self.pdf.save()


def forest_x(value):
    return FOREST_LEFT + (FOREST_RIGHT - FOREST_LEFT) * math.log2(value / 0.5) / 3


def header(fig, letter, title, top, study, show_weight):
    fig.text(LEFT, top - 12, title, size=12, bold=True)
    fig.rect(LEFT, top, RIGHT - LEFT, 21, BURGUNDY)
    mid = top + 10.5
    fig.text(8, top - 12, letter, size=16, bold=True)
    for key, label in [("study", study), ("exposed", "Exposed"),
                       ("reference", "Reference"), ("estimate", "OR (95% CI)")]:
        align = "right" if key in ("exposed", "reference") else "left"
        fig.text(COL[key] - (3 if align == "right" else 0), mid, label,
                 size=10.5, bold=True, color=WHITE, align=align)
    if show_weight:
        fig.text(COL["weight"], mid, "Weight, %", size=10.5, bold=True, color=WHITE, align="right")


def scale(fig, start, base):
    fig.line(forest_x(1), start, forest_x(1), base, 1.5, dash=(8, 3))
    fig.line(FOREST_LEFT, base, FOREST_RIGHT, base, 1.6)
    for val in (0.5, 1, 2, 4):
        x = forest_x(val)
        fig.line(x, base, x, base + 4, 1.6)
        fig.text(x, base + 11.6, f"{val:g}", size=9.5, bold=True, align="center")


def study_row(fig, row, label, y):
    point, lo, hi = (float(row[k]) for k in ("OR", "L", "U"))
    pooled = row["Cohort"] == "Pooled"
    px, lx, ux = map(forest_x, (point, lo, hi))
    if pooled:
        fig.diamond(lx, px, ux, y)
    else:
        fig.line(lx, y, ux, y, 1.5)
        if row["Panel"] == "A":
            side = 6.3 * math.sqrt(float(row["Weight"]) / (100 / 3))
            fig.rect(px - side / 2, y - side / 2, side, side, BURGUNDY)
        else:
            fig.circle(px, y)
        for column, suffix in [("exposed", "exp"), ("reference", "ref")]:
            cases = int(row["Cases." + suffix])
            n = int(row["N." + suffix])
            fig.text(COL[column], y, f"{cases:,}/{n:,}", align="right")
    fig.text(COL["study"] + (0 if pooled else 8), y, label, bold=pooled)
    fig.text(COL["estimate"], y, f"{point:.2f} ({lo:.2f}–{hi:.2f})", bold=pooled)
    if row["Panel"] == "A":
        fig.text(COL["weight"], y, f"{float(row['Weight']):.1f}", bold=pooled, align="right")


def render(fig, rows):
    header(fig, "A", "External meta-analysis at 5 min", 25, "Study", show_weight=True)
    for idx, fill in enumerate((PINK, WHITE, PINK)):
        fig.rect(LEFT, 46 + idx * 91, RIGHT - LEFT, 91, fill)
    scale(fig, 64, 326)
    for block, label in enumerate(("≤5 min vs reference", ">5 min vs reference", "≤5 min vs >5 min"), 1):
        top = 46 + (block - 1) * 91
        fig.text(COL["study"], top + 9.7, label, size=10, bold=True)
        for idx, cohort in enumerate(("NHANES", "KNHANES", "CHARLS", "Pooled")):
            row = rows["A", block, cohort]
            caption = f"Pooled · I² {float(row['I2']):.1f}%" if cohort == "Pooled" else cohort
            study_row(fig, row, caption, top + 27 + 17 * idx)

    header(fig, "B", "UK Biobank", 376, "TWFC contrast", show_weight=False)
    fig.rect(LEFT, 397, RIGHT - LEFT, 96, PINK)
    fig.text(COL["study"], 406.7, "Shortest category", size=10, bold=True)
    scale(fig, 415, 499)
    for block, label in enumerate(("<5 min vs never", "Other vs never", "<5 min vs other"), 1):
        study_row(fig, rows["B", block, "UKB"], label, 428 + (block - 1) * 24)
    fig.save()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("epidemiology_output", type=Path)
    args = parser.parse_args()
    output = args.epidemiology_output / "Figures"
    output.mkdir(parents=True, exist_ok=True)
    rows = load_results(args.epidemiology_output)
    register_fonts()
    render(ForestPDF(output / "Supplementary_Figure_5_external.pdf"), rows)


if __name__ == "__main__":
    main()
