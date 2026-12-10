"""Reassemble Figure 1 with panel a unchanged and panels b, c re-authored at print size.

Panel a is placed at exactly the position and scale it occupies in the v1.44.2 composite
(175.46 x 167.19 mm at the same margins); its PDF is used verbatim, so no internal
element of panel a is altered.

Panels b and c are the natively re-authored versions:
  b  ST - K - O - string test - clinical unit sankey, 110 x 86 mm, 8 pt labels
  c  tree / ST / RGI models / selected genes, 65 x 86 mm, 8 pt labels
"""
from pathlib import Path
BASE = Path(__file__).resolve().parents[1]
REPRO = BASE.parent
import pymupdf as fitz

ASSETS = BASE / 'author_assets'
BUILD = BASE / 'output'

MM = 72 / 25.4          # points per millimetre
PAGE_W = 183.0

# panel a: identical placement to the v1.44.2 composite
A_BOX = (3.770, 4.159, 179.230, 171.349)        # mm, left top right bottom

# bottom band
BAND_TOP = 177.5
BAND_H = 86.0
B_BOX = (3.5, BAND_TOP, 113.5, BAND_TOP + BAND_H)
C_BOX = (117.5, BAND_TOP, 182.5, BAND_TOP + BAND_H)
PAGE_H = BAND_TOP + BAND_H + 3.0

LETTERS = [('a', 1.00, 4.57, 9.82),
           ('b', 1.00, BAND_TOP - 1.6, 8.77),
           ('c', 115.0, BAND_TOP - 1.6, 8.77)]


def rect(box):
    return fitz.Rect(*(v * MM for v in box))


def main():
    doc = fitz.open()
    page = doc.new_page(width=PAGE_W * MM, height=PAGE_H * MM)
    for src, box in ((ASSETS / 'Figure1A_tree.pdf', A_BOX),
                     (BUILD / 'Figure1B_sankey.pdf', B_BOX),
                     (BUILD / 'Figure1C.pdf', C_BOX)):
        with fitz.open(src) as panel:
            page.show_pdf_page(rect(box), panel, 0)
    for label, x, y, size in LETTERS:
        page.insert_text((x * MM, y * MM), label, fontname='hebo', fontsize=size)
    text = page.get_text()
    assert 'RGI models (113)' in text, 'panel c content missing'
    assert 'String Negative' in text and 'IMCTCM' in text, 'panel b content missing'
    doc.set_metadata({'title': 'KP197 Figure 1 at 183 mm width (v1.45 draft)'})
    doc.save(BUILD / 'Figure1.pdf', garbage=4, deflate=True)
    doc.close()
    print(f'wrote Figure1.pdf  {PAGE_W:.1f} x {PAGE_H:.1f} mm')


if __name__ == '__main__':
    main()
