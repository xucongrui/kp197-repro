"""Rebuild the Day-10 endpoint PCR gel plate for Supplementary Figure S5."""
from io import BytesIO
from pathlib import Path
from zipfile import ZipFile

import matplotlib as mpl
import numpy as np
from matplotlib.figure import Figure
from openpyxl import load_workbook
from PIL import Image

HERE = Path(__file__).resolve().parents[1]
INPUT = HERE / "input"
OUTPUT = HERE / "output"
OUTPUT.mkdir(parents=True, exist_ok=True)
WORKBOOK = INPUT / "Source_Data_Figure4_S11_S12.xlsx"
IMAGE_ARCHIVE = INPUT / "Source_Data_S5_Uncropped_Gels.zip"

wb = load_workbook(WORKBOOK, read_only=True, data_only=True)
sheet = wb["Fig4c S12 PCR calls"]
values = sheet.iter_rows(values_only=True)
headers = next(values)
records = [dict(zip(headers, row)) for row in values]
if len(records) != 12 or any(r["Sample lanes examined"] != 10 for r in records):
    raise ValueError("Expected 12 endpoint assays with 10 sample lanes per assay.")

with ZipFile(IMAGE_ARCHIVE) as archive:
    image_bytes = {Path(name).name: archive.read(name) for name in archive.namelist()}

panels = []
for record in records:
    source = image_bytes[record["Embedded TIFF"]]
    image = Image.open(BytesIO(source))
    crop_box = tuple(int(v.strip()) for v in record["Crop box (pixels)"].split(","))
    crop = image.crop(crop_box)
    host = record["Recipient"]
    plasmid = record["Plasmid"]
    target = record["Assay target"]
    assay_index = 0 if "fragment" in target else 1
    label = f"{plasmid} fragment" if assay_index == 0 else f"{plasmid} {target}"
    panels.append({
        "panel": record["S12 panel"],
        "host": host,
        "host_index": ("J53", "NTUH-K2044").index(host),
        "plasmid": plasmid,
        "block": ("KP-415.p2", "KP-177.p2", "KP-411.p2").index(plasmid),
        "assay_index": assay_index,
        "label": label,
        "pixels": np.asarray(crop),
    })

if {p["panel"] for p in panels} != set("abcdefghijkl"):
    raise ValueError("Endpoint gel panel identifiers are incomplete.")

mpl.rcParams.update({
    "font.family": "Arial", "font.size": 7.5, "pdf.fonttype": 42,
    "figure.facecolor": "white", "text.color": "#20252C",
})
page_width = 180.0
gel_width = 70.0
row_heights = [
    max(gel_width * p["pixels"].shape[0] / p["pixels"].shape[1] for p in panels[i:i + 2])
    for i in range(0, len(panels), 2)
]
row_start = [13.0]
for height in row_heights:
    row_start.append(row_start[-1] + height + 6.0)
page_height = row_start[-1] + 14.6
figure = Figure(figsize=(page_width / 25.4, page_height / 25.4), facecolor="white")


def add_text(x, y, value, **kwargs):
    figure.text(x / page_width, 1 - y / page_height, value, va="center", **kwargs)


for x, host in zip((46.0, 134.0), ("J53", "NTUH-K2044")):
    add_text(x, 8.0, host, ha="center", weight="bold", fontsize=9)
add_text(11, page_height - 10.7, "Lane order from left: M, samples 1–10, R−, P+, NTC.", fontsize=7)
add_text(11, page_height - 6.7, "M, size marker. R−, recipient control. P+, positive control. NTC, no-template control.", fontsize=7)

for panel in panels:
    row = panel["block"] * 2 + panel["assay_index"]
    x = 11.0 + 88.0 * panel["host_index"]
    y = row_start[row]
    add_text(x, y + 2.0, panel["panel"], weight="bold", fontsize=8.7)
    add_text(x + 4.4, y + 2.0, panel["label"], fontsize=7.5)
    gel_height = gel_width * panel["pixels"].shape[0] / panel["pixels"].shape[1]
    ax = figure.add_axes([
        x / page_width,
        1 - (y + 4.8 + gel_height) / page_height,
        gel_width / page_width,
        gel_height / page_height,
    ])
    ax.imshow(panel["pixels"], cmap="gray", vmin=0, vmax=65535,
              interpolation="nearest", aspect="equal")
    ax.set_axis_off()

for suffix in ("pdf", "png"):
    path = OUTPUT / f"FigureS5.{suffix}"
    if suffix == "pdf":
        figure.savefig(path, dpi=400, metadata={"Title": "Supplementary Figure S5: Day-10 endpoint PCR"})
    else:
        figure.savefig(path, dpi=400)
