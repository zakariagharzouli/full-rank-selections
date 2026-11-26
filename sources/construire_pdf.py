"""Compose the French and English manuscripts from their Markdown sources."""
import os
import re
import sys
from html import escape
from pathlib import Path

from reportlab.lib import colors
from reportlab.lib.enums import TA_CENTER
from reportlab.lib.pagesizes import A4
from reportlab.lib.styles import ParagraphStyle
from reportlab.pdfbase import pdfmetrics, ttfonts
from reportlab.pdfbase.ttfonts import TTFont
from reportlab.platypus import (
    PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle,
)

HERE = Path(__file__).resolve().parent
INK = colors.HexColor("#171e29")
BLUE = colors.HexColor("#24486a")
MUTED = colors.HexColor("#526376")
RULE = colors.HexColor("#ced8e2")
PALE = colors.HexColor("#edf3f8")
MARGIN = 62


def register_fonts(fonts):
    original_cmap = ttfonts.makeToUnicodeCMap

    def unicode_cmap(fontname, subset):
        # ReportLab's subset map must encode non-BMP symbols as UTF-16 pairs.
        cmap = original_cmap(fontname, subset)
        for index, codepoint in enumerate(subset):
            if codepoint > 0xFFFF:
                encoded = chr(codepoint).encode("utf-16-be").hex().upper()
                cmap = cmap.replace(f"<{index:02X}> <{codepoint:X}>",
                                    f"<{index:02X}> <{encoded}>")
        return cmap

    ttfonts.makeToUnicodeCMap = unicode_cmap
    for name, file in (
        ("Cambria", "cambria.ttc"), ("Cambria-Bold", "cambriab.ttf"),
        ("Cambria-Italic", "cambriai.ttf"), ("Cambria-BoldItalic", "cambriaz.ttf"),
    ):
        pdfmetrics.registerFont(TTFont(name, str(fonts / file)))
    pdfmetrics.registerFontFamily("Cambria", normal="Cambria", bold="Cambria-Bold",
                                  italic="Cambria-Italic", boldItalic="Cambria-BoldItalic")


def styles():
    body = ParagraphStyle("body", fontName="Cambria", fontSize=11.4,
                          leading=15.3, textColor=INK, spaceAfter=9)
    return {
        "body": body,
        "reference": ParagraphStyle("reference", parent=body, fontSize=10.6,
                                    leading=13.0, spaceAfter=6, splitLongWords=False),
        "title": ParagraphStyle("title", parent=body, fontName="Cambria-Bold",
                                fontSize=29, leading=31.5, spaceAfter=8),
        "subtitle": ParagraphStyle("subtitle", parent=body, fontSize=17, leading=21,
                                   textColor=BLUE, spaceAfter=20),
        "author": ParagraphStyle("author", parent=body, fontSize=11.3, leading=15,
                                 textColor=MUTED, spaceAfter=22),
        "heading": ParagraphStyle("heading", parent=body, fontName="Cambria-Bold",
                                  fontSize=16, leading=19, textColor=BLUE,
                                  spaceBefore=9, spaceAfter=9, keepWithNext=True),
        "equation": ParagraphStyle("equation", parent=body, fontSize=11.4, leading=22,
                                   alignment=TA_CENTER, backColor=PALE, borderPadding=4,
                                   spaceBefore=4, spaceAfter=12, textColor=INK),
        "table": ParagraphStyle("table", parent=body, fontSize=10.4, leading=13,
                                alignment=TA_CENTER, spaceAfter=0),
    }


def inline(source):
    safe = escape(source, quote=False)
    for tag in ("sup", "sub"):
        safe = safe.replace(f"&lt;{tag}&gt;", f"<{tag}>")
        safe = safe.replace(f"&lt;/{tag}&gt;", f"</{tag}>")
    safe = re.sub(r"\*\*(.*?)\*\*", r"<b>\1</b>", safe)
    safe = re.sub(r"\*([^*]+)\*", r"<i>\1</i>", safe)
    safe = re.sub(r"`([^`]+)`", r'<font color="#24486a">\1</font>', safe)
    return re.sub(r"\[([^\]]+)\]\(((?:https://|mailto:).+?)\)(?=\s|$|[.,])",
                  r'<link href="\2" color="#24486a"><u>\1</u></link>', safe)


def format_table(block, style):
    rows = [line.strip().strip("|").split("|") for line in block.splitlines()]
    values = [[Paragraph(inline(cell.strip()), style) for cell in row]
              for index, row in enumerate(rows) if index != 1]
    widths = [117, 61, 49, 45, 54, 64, 69]
    table = Table(values, colWidths=widths, hAlign="CENTER", repeatRows=1)
    table.setStyle(TableStyle([
        ("BACKGROUND", (0, 0), (-1, 0), PALE),
        ("LINEABOVE", (0, 0), (-1, 0), .7, BLUE),
        ("LINEBELOW", (0, 0), (-1, 0), .6, RULE),
        ("LINEBELOW", (0, -1), (-1, -1), .6, RULE),
        ("TOPPADDING", (0, 0), (-1, -1), 6),
        ("BOTTOMPADDING", (0, 0), (-1, -1), 6),
        ("VALIGN", (0, 0), (-1, -1), "MIDDLE"),
    ]))
    return [table, Spacer(1, 11)]


def compile_manuscript(language):
    source = (HERE / f"preprint-{language}.md").read_text(encoding="utf-8")
    style = styles()
    story = []
    title = source.splitlines()[0][2:]
    subtitle = source.splitlines()[2][3:]
    for block in source.strip().split("\n\n"):
        if block == "<!-- page -->":
            story.append(PageBreak())
            continue
        if block.startswith("|"):
            story.extend(format_table(block, style["table"]))
            continue
        kind = "body"
        for prefix, candidate in (
            ("### ", "heading"), ("## ", "subtitle"), ("# ", "title"), ("> ", "equation"),
        ):
            if block.startswith(prefix):
                block, kind = block[len(prefix):], candidate
                break
        if block.startswith("Zakaria Gharzouli"):
            kind = "author"
            block = "**Zakaria Gharzouli**" + block[len("Zakaria Gharzouli"):]
        if re.match(r"^\[\d+\] ", block):
            kind = "reference"
        lines = [inline(line.strip()) for line in block.splitlines()]
        markup = ("<br/>" if kind == "author" else " ").join(lines)
        if kind == "title":
            left, right = ("sélections", "de rang") if language == "fr" else ("Full-Rank", "Selections")
            markup = markup.replace(f"{left} {right}", f"{left}<br/>{right}")
            markup = markup.replace("𝔽₂", '<font name="Cambria">𝔽₂</font>')
        story.append(Paragraph(markup, style[kind]))

    def decorate(canvas, doc):
        canvas.setTitle(f"{title} - {subtitle}")
        canvas.setAuthor("Zakaria Gharzouli")
        canvas.setSubject("Modular counting of full-rank selections over the binary field")
        canvas.setCreator("Residual Labs")
        width, _ = A4
        canvas.setStrokeColor(RULE)
        canvas.line(MARGIN, 47, width - MARGIN, 47)
        canvas.setFont("Cambria", 9)
        canvas.setFillColor(MUTED)
        canvas.drawString(MARGIN, 30, "Zakaria Gharzouli  /  Residual Labs")
        label = "Prépublication v1.1" if language == "fr" else "Preprint v1.1"
        canvas.drawRightString(width - MARGIN, 30, f"{label}   /   {doc.page}")

    destination = HERE.parent / f"preprint-{language}.pdf"
    doc = SimpleDocTemplate(str(destination), pagesize=A4, leftMargin=MARGIN,
                            rightMargin=MARGIN, topMargin=53, bottomMargin=63,
                            initialFontName="Cambria", invariant=True)
    doc.build(story, onFirstPage=decorate, onLaterPages=decorate)
    print(destination)


if __name__ == "__main__":
    default_fonts = Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"
    register_fonts(Path(sys.argv[1]) if len(sys.argv) > 1 else default_fonts)
    for lang in ("fr", "en"):
        compile_manuscript(lang)
