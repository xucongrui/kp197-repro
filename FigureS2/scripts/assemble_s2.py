"""Assemble Supplementary Fig. S2.

Merges the two panels of former Supplementary Fig. S3 with the three retained panels of
former Supplementary Fig. S4. Former S4 panel a (VF flow diagram) was withdrawn in v1.45
and is archived under ../../历史归档/. Panels are placed at the size they are rendered at,
so none loses legibility relative to v1.44.2.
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
page = doc.new_page(width=1128, height=1150)
for lab, name, lx, ly, rect in [
        ('a', 'Figure3A_ARG_per_element_revised.pdf', 16, 23, (16, 34, 550, 309)),
        ('b', 'Figure4A_VF_per_element_revised.pdf', 578, 23, (578, 34, 1112, 309)),
        ('c', 'Figure4C_VF_source_PCA_revised.pdf', 16, 345, (16, 356, 548, 702)),
        ('d', 'Figure4D_mobile_VF_category_per_isolate_revised.pdf', 578, 345,
         (578, 356, 1103, 692)),
        ('e', 'Figure4E_VF_category_source_revised.pdf', 298, 738, (298, 749, 829, 1136))]:
    label(page, lx, ly, lab)
    place(page, name, rect)
doc.set_metadata({'title': 'Supplementary Figure S2. Annotations in candidate mobile '
                           'regions and their functional composition'})
doc.save(OUT / 'FigureS2.pdf', garbage=4, deflate=True)
doc.close()
print('wrote FigureS2.pdf')
