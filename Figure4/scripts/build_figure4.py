from io import BytesIO
from pathlib import Path
from statistics import mean

import fitz
import matplotlib as mpl
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from openpyxl import load_workbook

HERE = Path(__file__).resolve().parents[1]
INPUT = HERE / "input"
OUTPUT = HERE / "output"
OUTPUT.mkdir(parents=True, exist_ok=True)
previous = INPUT / "Figure4_Conjugation_and_Day10.pdf"
data = load_workbook(INPUT / "Source_Data_Figure4_S11_S12.xlsx", data_only=True)
counts = list(data["Fig4b S11a Colony counts"].iter_rows(min_row=2, values_only=True))
growth = list(data["S11b Growth"].iter_rows(min_row=2, values_only=True))
pcr = list(data["Fig4c S12 PCR calls"].iter_rows(min_row=2, values_only=True))

hosts = ("J53", "NTUH-K2044")
plasmids = ("KP-415.p2", "KP-177.p2", "KP-411.p2")
styles = {
    "KP-415.p2": ("#B36824", "s"),
    "KP-177.p2": ("#236B96", "o"),
    "KP-411.p2": ("#2B7A6D", "^"),
    "Recipient only": ("#576273", "D"),
}
assert len(counts) == 60 and len(growth) == 88 and len(pcr) == 12
assert all(item[15:17] == (10, 10) for item in pcr)
assert round(next(item[13] for item in counts if item[:3] == (10, "NTUH-K2044", "KP-411.p2")) * 100, 2) == 96.61

mpl.rcParams.update({
    "font.family": "Arial", "font.size": 7.2, "pdf.fonttype": 42,
    "text.color": "#20252C", "axes.edgecolor": "#535E69",
    "xtick.color": "#343B44", "ytick.color": "#343B44",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.linewidth": 0.55, "xtick.major.width": 0.55, "ytick.major.width": 0.55,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5,
})

w, h = 180, 213.2
mm_pt = 72 / 25.4
figure = Figure(figsize=(w / 25.4, h / 25.4), facecolor="white")


def text(x, y, value, **options):
    return figure.text(x / w, 1 - y / h, value, va="center", **options)


def plot_axes(x, y, width, height):
    return figure.add_axes([x / w, 1 - (y + height) / h, width / w, height / h])


def plot_legend():
    handles = [Line2D([], [], color=color, marker=marker, lw=1.1, ms=3, label=label)
               for label, (color, marker) in styles.items()]
    figure.legend(handles=handles, loc="center", bbox_to_anchor=(95 / w, 1 - 86.1 / h),
                  ncol=4, frameon=False, handlelength=1.55, columnspacing=2.6, fontsize=7.2)


for label, y in (("b", 86.1), ("c", 138.6), ("d", 169.5)):
    text(4.7, y, label, weight="bold", fontsize=9)
plot_legend()

# Panels b and d share recipient positions and the group encoding.
for x, host in zip((18.5, 105.0), hosts):
    cnt_ax = plot_axes(x, 96.1, 68.1, 26.2)
    cnt_ax.set_title(host, weight="bold", fontsize=8.5, pad=4)
    cnt_ax.axhline(100, ls=(0, (3, 3)), lw=0.7, color="#98A3AD", zorder=0)
    for plasmid in plasmids:
        trace = [item for item in counts if item[1:3] == (host, plasmid)]
        assert [item[0] for item in trace] == list(range(1, 11))
        color, marker = styles[plasmid]
        cnt_ax.plot([item[0] for item in trace], [100 * item[13] for item in trace],
                    color=color, marker=marker, ms=3.1, lw=1.1)
    cnt_ax.set(xlim=(0.83, 10.17), ylim=(77, 110), xticks=range(1, 11), yticks=(80, 90, 100, 110))
    cnt_ax.tick_params(labelsize=7)

    growth_ax = plot_axes(x, 175.3, 68.1, 27.0)
    growth_ax.set_title(host, weight="bold", fontsize=8.5, pad=4)
    for plasmid in ("Recipient only", *plasmids):
        trace = [item for item in growth if item[1:3] == (host, plasmid)]
        hours = [item[0] for item in trace]
        assert hours == list(range(11))
        color, marker = styles[plasmid]
        for source_column in (3, 4, 5):
            growth_ax.plot(hours, [item[source_column] for item in trace], color=color, alpha=0.18, lw=0.65)
        growth_ax.plot(hours, [item[6] for item in trace], color=color, marker=marker, ms=2.9, lw=1.1)
    growth_ax.set(xlim=(-0.12, 10.15), ylim=(0, 1.10), xticks=range(0, 11, 2),
                  yticks=(0, 0.25, 0.5, 0.75, 1.00))
    growth_ax.tick_params(labelsize=7)
    if host == hosts[0]:
        cnt_ax.set_ylabel("Selective / non-selective\ncounts (%)", fontsize=7.3, labelpad=5)
        growth_ax.set_ylabel(r"OD$_{600}$", fontsize=7.3, labelpad=5)
text(95.8, 130.0, "Passage day", fontsize=7.5, ha="center")
text(95.8, 210.0, "Time (h)", fontsize=7.5, ha="center")

# Panel c: per-assay sample lane calls.
pcr_centers = (71.0, 100.0, 129.0, 158.0)
for host, columns in zip(hosts, (pcr_centers[:2], pcr_centers[2:])):
    text(mean(columns), 138.6, host, ha="center", weight="bold", fontsize=8.0)
text(18.5, 144.4, "Plasmid", weight="bold", fontsize=7.1)
text(44.6, 144.4, "ARG", weight="bold", fontsize=7.1)
for x, heading in zip(pcr_centers, ("p2 fragment", "ARG marker", "p2 fragment", "ARG marker")):
    text(x, 144.4, heading, ha="center", fontsize=7.1)
for row, plasmid in enumerate(plasmids):
    y = 149.9 + 5.25 * row
    arg = "tet(A)" if row == 0 else "blaTEM"
    text(18.5, y, plasmid, fontsize=7.0)
    text(44.6, y, arg, fontsize=7.0, style="italic")
    j_frag, j_arg, k_frag, k_arg = (
        next(item[15:17] for item in pcr if item[2:5] == (host, plasmid, assay))
        for host in hosts for assay in (f"{plasmid} fragment", arg)
    )
    for x, (n_positive, n_tested) in zip(pcr_centers, (j_frag, j_arg, k_frag, k_arg)):
        cell = Rectangle(((x - 14.0) / w, 1 - (y + 2.42) / h), 28.0 / w, 4.84 / h,
                         facecolor="#E9F3EE", edgecolor="none", transform=figure.transFigure)
        figure.add_artist(cell)
        text(x, y, f"{n_positive}/{n_tested}", ha="center", fontsize=7.1, zorder=4)

# Keep panel a in the exact vector layout of the preceding composite.
original = fitz.open(previous)
old_page = original[0]
top_height = (1.2 + 180 * 752 / 1700) * mm_pt + 0.48
panel_a_clip = fitz.Rect(0, 0, old_page.rect.width, top_height)
old_page.add_redact_annot(fitz.Rect(0, top_height, old_page.rect.width, old_page.rect.height), fill=False)
old_page.apply_redactions(images=0, graphics=1, text=0)
base_pdf = BytesIO()
figure.savefig(base_pdf, format="pdf", transparent=True)
result = fitz.open(stream=base_pdf.getvalue(), filetype="pdf")
page = result[0]
page.show_pdf_page(fitz.Rect(0, 0, page.rect.width, top_height), original, 0, clip=panel_a_clip, overlay=False)
result.set_metadata({"title": "Figure 4 | Conjugation, serial passage and growth"})
stem = "Figure4"
page_text = page.get_text()
assert {"a", "b", "c", "d"}.issubset(page_text.splitlines())
assert page_text.count("10/10") == 12
assert "Passage day" in page_text and "Time (h)" in page_text and "Round 2" in page_text
assert "Inconclusive" not in page_text and "99.04" not in page_text
assert not page.get_images()
result.save(OUTPUT / f"{stem}.pdf", garbage=4, deflate=True)
page.get_pixmap(dpi=400, alpha=False).save(OUTPUT / f"{stem}.png")
