"""Assemble Supplementary Fig. S1 (replicon frequencies and co-detection).

Former Supplementary Fig. S2; its panel a (author-supplied co-detection network) was
withdrawn in v1.45 and is archived under ../../历史归档/.
"""
from pathlib import Path
import pymupdf as fitz

BASE = Path(__file__).resolve().parents[1]
SRC = OUT = BASE / 'output'


def label(page, x, y, value, size=17):
    page.insert_text((x, y), value, fontname='hebo', fontsize=size, color=(.10, .15, .19))


def place(page, name, rect):
    with fitz.open(SRC / name) as pdf:
        page.show_pdf_page(fitz.Rect(rect), pdf, 0)


doc = fitz.open()
page = doc.new_page(width=565, height=929)
label(page, 20, 27, 'a')
place(page, 'FigureS2B.pdf', (20, 39, 545, 294))
label(page, 20, 322, 'b')
place(page, 'FigureS2C.pdf', (82.5, 334, 482.5, 905))
doc.set_metadata({'title': 'Supplementary Figure S1. Replicon frequencies and '
                           'within-isolate co-detection'})
doc.save(OUT / 'FigureS1.pdf', garbage=4, deflate=True)
doc.close()
print('wrote FigureS1.pdf')
