#!/usr/bin/env python3
from __future__ import annotations
from pathlib import Path
import textwrap
import pandas as pd
from PIL import Image
from reportlab.lib.pagesizes import A4
from reportlab.pdfgen import canvas
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.pdfbase import pdfmetrics
from reportlab.lib.utils import ImageReader
from reportlab.lib.colors import HexColor

ROOT = Path(__file__).resolve().parent
MANIFEST = ROOT / "tables" / "figure_manifest_integrated.csv"
OUT = ROOT / "integrated_figure_atlas.pdf"
STAGE2 = ROOT / "figures_atlas_stage2"
STAGE3 = ROOT / "figures_atlas_stage3"

PAGE_W, PAGE_H = A4
MARGIN_X = 34
TOP = 38
BOTTOM = 30
NAVY = HexColor("#234E70")
STEEL = HexColor("#4B7896")
GRAY = HexColor("#555555")
LIGHT = HexColor("#E8F0F5")

for name, path in [
    ("NotoSerif", "/usr/share/fonts/truetype/noto/NotoSerif-Regular.ttf"),
    ("NotoSerif-Bold", "/usr/share/fonts/truetype/noto/NotoSerif-Bold.ttf"),
    ("Lato", "/usr/share/fonts/truetype/lato/Lato-Regular.ttf"),
    ("Lato-Bold", "/usr/share/fonts/truetype/lato/Lato-Bold.ttf"),
]:
    if Path(path).exists():
        pdfmetrics.registerFont(TTFont(name, path))

FONT = "NotoSerif" if "NotoSerif" in pdfmetrics.getRegisteredFontNames() else "Times-Roman"
FONT_B = "NotoSerif-Bold" if "NotoSerif-Bold" in pdfmetrics.getRegisteredFontNames() else "Times-Bold"
SANS = "Lato" if "Lato" in pdfmetrics.getRegisteredFontNames() else "Helvetica"
SANS_B = "Lato-Bold" if "Lato-Bold" in pdfmetrics.getRegisteredFontNames() else "Helvetica-Bold"

CATEGORY_NAMES = {
    "experimental": "Retained Stage-2 experimental traces, features and regional statistics",
    "acceptance": "Retained Stage-2 covariance acceptance",
    "structural": "Retained Stage-2 structural robustness, NESS and mechanism coordinates",
    "stimulation": "Retained Stage-2 stimulation-vector validation",
    "parameter priors": "Retained Stage-2 parameter-prior summaries",
    "corrected replacement validation": "Retained corrected cross-current summaries",
    "postprocess diagnostics": "Retained Stage-2 postprocessing diagnostics",
    "corrected pairwise degeneracy": "Retained corrected pairwise degeneracy",
    "corrected selected-pair trajectories": "Retained selected-pair trajectories",
    "01_stage3_identifiability": "Stage 3 multibasis identifiability and mechanistic sensitivity",
    "02_stage3_degeneracy_parameter_distance": "Stage 3 effective-parameter distance and degeneracy",
    "03_stage3_hierarchical_panel_and_operator_baseline": "Stage 3 hierarchical source-panel and initial operator stress test",
    "04_stage31_source_phenotype_completion": "Stage 3.1 baseline phenotype audit and source completion",
    "05_stage32_shared_regional_operators": "Stage 3.2 shared regional operators",
}

def wrap_lines(text: str, width: int) -> list[str]:
    text = "" if pd.isna(text) else str(text)
    return textwrap.wrap(text, width=width, break_long_words=True, break_on_hyphens=False) or [""]

def image_path(row) -> Path:
    root = STAGE2 if row["stage"] == "Stage 2 retained" else STAGE3
    return root / str(row["figure"])

def draw_header(c: canvas.Canvas, category: str, page_no: int):
    c.setFillColor(NAVY)
    c.setFont(SANS_B, 9)
    c.drawString(MARGIN_X, PAGE_H - 23, "Integrated astrocyte validation pipeline — figure atlas")
    c.setFont(SANS, 8)
    c.drawRightString(PAGE_W - MARGIN_X, PAGE_H - 23, f"{category}   |   {page_no}")
    c.setStrokeColor(STEEL)
    c.setLineWidth(0.6)
    c.line(MARGIN_X, PAGE_H - 29, PAGE_W - MARGIN_X, PAGE_H - 29)

def draw_category_page(c: canvas.Canvas, category: str, count: int, page_no: int):
    draw_header(c, "category", page_no)
    c.setFillColor(NAVY)
    c.setFont(SANS_B, 20)
    title = CATEGORY_NAMES.get(category, category.replace("_", " ").title())
    y = PAGE_H - 150
    for line in wrap_lines(title, 48):
        c.drawString(MARGIN_X, y, line)
        y -= 26
    c.setFillColor(STEEL)
    c.setFont(SANS, 12)
    c.drawString(MARGIN_X, y - 8, f"{count} retained plot{'s' if count != 1 else ''}")
    c.setFillColor(GRAY)
    c.setFont(FONT, 10)
    paragraph = (
        "Each panel is reproduced from the final saved pipeline products. The title, source table(s), "
        "and analytical note are printed below the plot. Earlier Stage-2 panels that were directly "
        "superseded by later analyses are not reproduced; their omission is declared in the report registry."
    )
    ty = y - 50
    for line in wrap_lines(paragraph, 88):
        c.drawString(MARGIN_X, ty, line)
        ty -= 14
    c.showPage()

def draw_plot_block(c: canvas.Canvas, row, x: float, y_top: float, w: float, h: float):
    p = image_path(row)
    if not p.exists():
        raise FileNotFoundError(p)
    title_h = 22
    cap_h = 70
    img_h = h - title_h - cap_h
    c.setFillColor(NAVY)
    c.setFont(SANS_B, 10)
    title_lines = wrap_lines(str(row["title"]), 58)
    ty = y_top
    for line in title_lines[:2]:
        c.drawString(x, ty, line)
        ty -= 12
    img_top = y_top - title_h
    with Image.open(p) as im:
        iw, ih = im.size
    scale = min(w / iw, img_h / ih)
    dw, dh = iw * scale, ih * scale
    ix = x + (w - dw) / 2
    iy = img_top - dh
    c.drawImage(ImageReader(str(p)), ix, iy, width=dw, height=dh, preserveAspectRatio=True, mask='auto')
    cap_y = y_top - title_h - img_h - 4
    c.setFillColor(GRAY)
    c.setFont(FONT, 7.2)
    source = f"Source: {row['source_tables']}"
    note = "" if pd.isna(row["note"]) else str(row["note"])
    lines = wrap_lines(source, 100)
    if note and note.lower() != "nan":
        lines += wrap_lines(f"Note: {note}", 100)
    for line in lines[:6]:
        c.drawString(x, cap_y, line)
        cap_y -= 8.7


def main():
    df = pd.read_csv(MANIFEST)
    c = canvas.Canvas(str(OUT), pagesize=A4, pageCompression=1)
    c.setTitle("Integrated figure atlas: astrocyte cell-level validation through Stage 3.2")
    page_no = 1
    # Atlas title page
    c.setFillColor(NAVY)
    c.setFont(SANS_B, 23)
    c.drawString(MARGIN_X, PAGE_H - 130, "Integrated figure atlas")
    c.setFont(SANS, 14)
    c.setFillColor(STEEL)
    c.drawString(MARGIN_X, PAGE_H - 160, "Cell-level validation through Stage 3.2")
    c.setFillColor(GRAY)
    c.setFont(FONT, 10)
    intro = (
        f"This atlas contains {len(df)} non-superseded single-panel figures: "
        f"{(df.stage == 'Stage 2 retained').sum()} retained Stage-2 panels and "
        f"{(df.stage == 'Stages 3-3.2').sum()} Stage-3 through Stage-3.2 panels. "
        "The atlas is a provenance and drafting resource; primary claims should be based on the "
        "composite figures and numerical tables in the main report."
    )
    y = PAGE_H - 210
    for line in wrap_lines(intro, 90):
        c.drawString(MARGIN_X, y, line)
        y -= 14
    c.setFont(SANS_B, 10)
    c.setFillColor(NAVY)
    c.drawString(MARGIN_X, y - 20, "Manifest")
    c.setFont(FONT, 8)
    c.setFillColor(GRAY)
    c.drawString(MARGIN_X, y - 36, "tables/figure_manifest_integrated.csv")
    c.showPage(); page_no += 1

    # Preserve manifest order and category order
    for category, group in df.groupby("category", sort=False):
        draw_category_page(c, category, len(group), page_no); page_no += 1
        rows = list(group.to_dict("records"))
        for i in range(0, len(rows), 2):
            draw_header(c, CATEGORY_NAMES.get(category, category), page_no)
            usable_top = PAGE_H - TOP - 15
            usable_bottom = BOTTOM + 8
            block_h = (usable_top - usable_bottom - 14) / 2
            draw_plot_block(c, rows[i], MARGIN_X, usable_top, PAGE_W - 2*MARGIN_X, block_h)
            if i + 1 < len(rows):
                draw_plot_block(c, rows[i+1], MARGIN_X, usable_top - block_h - 14, PAGE_W - 2*MARGIN_X, block_h)
            c.showPage(); page_no += 1
    c.save()
    print(f"Saved {OUT} with {page_no-1} pages")

if __name__ == "__main__":
    main()
