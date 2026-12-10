"""Native re-authoring of former Figure 1b (ST - K - O - string test - clinical unit sankey).

Data are rebuilt from Supplementary Table S1 (per-isolate ST label, K locus, O locus,
string test, clinical unit) for the five lineages shown in the original panel
(ST11, ST23, ST37, ST412, ST60; n = 84). Node colours are taken verbatim from the
author's ST-K-O-location_sankey.py colour map.

The panel is drawn at its final print size so that label font size is set directly
rather than inherited from a large canvas that is then scaled down.
"""
import csv, collections
import numpy as np
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch, Rectangle

BASE = Path(__file__).resolve().parents[1]
CSV_IN = BASE / 'input' / 'Figure1B_sankey_input.csv'
OUT = BASE / 'output'
STS = ['ST11', 'ST23', 'ST37', 'ST412', 'ST60']

COLOR = {
    'ST11': '#FFFF00', 'ST23': '#0000FF', 'ST37': '#00FFFF', 'ST412': '#00FF00',
    'ST60': '#808000',
    'K1': '#E41A1C', 'K25': '#008B8B', 'K57': '#377EB8', 'K64': '#7FFF00',
    'K5': '#D2691E', 'K46': '#006400', 'K38': '#6495ED', 'Capsule null': '#FFFFFF',
    'K12': '#E9967A', 'K47': '#4169E1', 'K81': '#F08080', 'K15': '#C0C0C0',
    'O1ab': '#4682B4', 'O2a': '#800080', 'O3b': '#FFA500', 'O13': '#FFD700',
    'unknown (OL103)': '#FFF0F5', 'O2afg': '#DC143C', 'O4': '#FF69B4',
    'TCM': '#1F77B4', 'TB2': '#FF7F0E', 'RICM': '#2CA02C', 'TB1': '#D62728',
    'DRTB': '#9467BD', 'ICU': '#8C564B', 'RICM2': '#E377C2', 'IDW1': '#7F7F7F',
    'OS': '#BCBD22', 'RI': '#17BECF', 'IMCTCM': '#393B79', 'TS': '#8C6D31',
    'GS': '#D6616B', 'GI': '#637939', 'TBSC': '#CE6DBD', 'ONC': '#843C39',
    'String test Negative': '#DCDCDC', 'String test Positive': '#A9A9A9',
}
DEFAULT = '#bdbdbd'

# TB / respiratory grouping as used in Table 1, for the compact variant
TB_RESP = {'TB1', 'TB2', 'DRTB', 'TBSC', 'RI', 'RICM', 'RICM2', 'TCM', 'IMCTCM'}
GROUP_COLOR = {'TB and respiratory': '#D62728', 'Intensive care': '#8C564B',
               'Other units': '#7F7F7F'}


def load():
    """Expand the frozen five-level count table into one record per isolate."""
    out = []
    with CSV_IN.open(newline='', encoding='utf-8-sig') as fh:
        for row in csv.DictReader(fh):
            rec = {'ST label': row['ST'], 'K locus': row['K_locus'],
                   'O locus': row['O_locus'], 'String test': row['String_test'],
                   'Clinical unit': row['Clinical_unit']}
            out.extend([rec] * int(row['isolates']))
    return out


def unit_group(u):
    if u in TB_RESP:
        return 'TB and respiratory'
    if u == 'ICU':
        return 'Intensive care'
    return 'Other units'


def build_levels(recs, compact):
    if compact:
        return [[r['ST label'] for r in recs],
                [str(r['K locus']) for r in recs],
                [str(r['O locus']) for r in recs],
                [unit_group(str(r['Clinical unit'])) for r in recs]]
    return [[r['ST label'] for r in recs],
            [str(r['K locus']) for r in recs],
            [str(r['O locus']) for r in recs],
            ['String test ' + str(r['String test']) for r in recs],
            [str(r['Clinical unit']) for r in recs]]


def layout(levels, gap_frac=0.030):
    """Return per-level ordered node lists and their vertical spans in [0, 1]."""
    n = len(levels[0])
    cols = []
    for depth, col in enumerate(levels):
        counts = collections.Counter(col)
        if depth == 0:
            order = [s for s in STS if s in counts]
        else:
            # order children by the position of their dominant parent, then by size
            order = sorted(counts, key=lambda k: (-counts[k], k))
        cols.append((order, counts))
    # vertical placement
    spans = []
    for order, counts in cols:
        gap = gap_frac
        total_gap = gap * (len(order) - 1)
        scale = (1.0 - total_gap) / n
        y = 1.0
        s = {}
        for name in order:
            h = counts[name] * scale
            s[name] = (y - h, y)
            y -= h + gap
        spans.append(s)
    return [c[0] for c in cols], spans


def ribbon(ax, x0, x1, y0a, y0b, y1a, y1b, color):
    verts = [(x0, y0a), (x0 + (x1 - x0) * .5, y0a), (x0 + (x1 - x0) * .5, y1a), (x1, y1a),
             (x1, y1b), (x0 + (x1 - x0) * .5, y1b), (x0 + (x1 - x0) * .5, y0b), (x0, y0b),
             (x0, y0a)]
    codes = [MplPath.MOVETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
             MplPath.LINETO, MplPath.CURVE4, MplPath.CURVE4, MplPath.CURVE4,
             MplPath.CLOSEPOLY]
    ax.add_patch(PathPatch(MplPath(verts, codes), facecolor=color, alpha=.55,
                           edgecolor='none', zorder=1))


def draw(recs, compact, width_mm, height_mm, fontsize, out):
    levels = build_levels(recs, compact)
    orders, spans = layout(levels)
    ndepth = len(levels)
    mm = 1 / 25.4
    plt.rcParams.update({'font.family': 'DejaVu Sans', 'pdf.fonttype': 42})
    fig = plt.figure(figsize=(width_mm * mm, height_mm * mm))
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_xlim(0, 1); ax.set_ylim(-0.02, 1.02); ax.axis('off')

    # horizontal geometry: node bar + label text to its right
    label_w = 0.135 if not compact else 0.165
    bar_w = 0.012
    step = (1.0 - label_w) / (ndepth - 1)
    xs = [i * step for i in range(ndepth)]

    # flows
    cursor_out = {d: collections.defaultdict(float) for d in range(ndepth)}
    cursor_in = {d: collections.defaultdict(float) for d in range(ndepth)}
    for d in range(ndepth - 1):
        pairs = collections.Counter(zip(levels[d], levels[d + 1]))
        n = len(levels[0])
        gapf = 0.030
        for src in orders[d]:
            for dst in orders[d + 1]:
                v = pairs.get((src, dst), 0)
                if not v:
                    continue
                s0, s1 = spans[d][src]; t0, t1 = spans[d + 1][dst]
                hs = (s1 - s0) * v / sum(c for (a, b), c in pairs.items() if a == src)
                ht = (t1 - t0) * v / sum(c for (a, b), c in pairs.items() if b == dst)
                ya = s1 - cursor_out[d][src]; yb = ya - hs
                yc = t1 - cursor_in[d + 1][dst]; yd = yc - ht
                cursor_out[d][src] += hs; cursor_in[d + 1][dst] += ht
                ribbon(ax, xs[d] + bar_w, xs[d + 1], ya, yb, yc, yd,
                       COLOR.get(src, GROUP_COLOR.get(src, DEFAULT)))

    # nodes + labels
    for d, order in enumerate(orders):
        for name in order:
            y0, y1 = spans[d][name]
            col = COLOR.get(name, GROUP_COLOR.get(name, DEFAULT))
            ax.add_patch(Rectangle((xs[d], y0), bar_w, y1 - y0, facecolor=col,
                                   edgecolor='black', linewidth=.4, zorder=3))
            label = name.replace('String test ', 'String ')
            ax.text(xs[d] + bar_w + 0.006, (y0 + y1) / 2, label, fontsize=fontsize,
                    va='center', ha='left', zorder=4)
    fig.savefig(out, transparent=False)
    fig.savefig(str(out).replace('.pdf', '.png'), dpi=400)
    plt.close(fig)
    print('wrote', out)


if __name__ == '__main__':
    recs = load()
    assert len(recs) == 84, len(recs)
    draw(recs, compact=False, width_mm=110, height_mm=86, fontsize=8.0,
         out=OUT / 'Figure1B_sankey.pdf')
