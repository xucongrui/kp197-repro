"""Panel c of Figure 1, re-authored natively at 65 x 86 mm.

Identical data, row order, colours and assertions to the v1.44.2 script
(Figure1/scripts/plot_figure1c.py). The only changes are layout: the panel is drawn at
its final print size with font sizes set directly, instead of being drawn on a
218 x 155 mm canvas and scaled down to 91 mm in the composite (which reduced 9 pt type
to about 3.3 pt).
"""
from pathlib import Path
BASE = Path(__file__).resolve().parents[1]
REPRO = BASE.parent
import csv

from Bio import Phylo
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch
import numpy as np

DATA = BASE / 'input'
OUT = BASE / 'output'
OUT.mkdir(parents=True, exist_ok=True)

tree = Phylo.read(DATA / 'KP2024_197_coregene.newick', 'newick')
order = [node.name for node in tree.get_terminals()]


def read_csv(name):
    with (DATA / name).open(newline='', encoding='utf-8-sig') as stream:
        return list(csv.DictReader(stream))


rgi = read_csv('Figure1C_RGI_model_presence.csv')
genes = read_csv('Figure1C_key_gene_presence.csv')
arg_names = list(rgi[0])[1:]
arg = {row['Isolate']: [int(row[name]) for name in arg_names] for row in rgi}
gene = {row['Isolate']: row for row in genes}
frozen_order = read_csv('Figure1C_row_order.csv')
assert len(order) == 197 and len(set(order)) == 197 and len(arg_names) == 113
assert order == [row['Isolate'] for row in frozen_order]
assert set(order) == arg.keys() == gene.keys()
st = [gene[k]['ST label'] for k in order]
assert [row['ST label'] for row in frozen_order] == st
kpc = arg_names.index('KPC-2')
target = np.array([[arg[k][kpc], *(int(gene[k][name]) for name in ('iucA', 'iroB', 'clbA'))]
                   for k in order])
assert target[np.array(st) == 'ST11', 0].sum() == 23
assert (target[np.array(st) == 'ST23', 1:].sum(axis=0) == 30).all()

mm = 1 / 25.4
W_MM, H_MM = 65.0, 86.0
mpl.rcParams.update({'font.family': 'sans-serif',
                     'font.sans-serif': ['DejaVu Sans', 'Arial', 'Helvetica'],
                     'pdf.fonttype': 42, 'svg.fonttype': 'none', 'font.size': 8,
                     'savefig.facecolor': 'white'})

fig = plt.figure(figsize=(W_MM * mm, H_MM * mm))
layout = fig.add_gridspec(1, 4, left=.035, right=.985, top=.935, bottom=.285,
                          width_ratios=[.20, .035, .56, .205], wspace=.10)
axes = [fig.add_subplot(layout[0, i]) for i in range(4)]
sty = {'ST11': '#d5a12f', 'ST23': '#3774b5', 'ST37': '#53b7b7', 'Other STs': '#abb1ba'}
present = '#28577e'
absent = '#edf1f5'
binary = ListedColormap([absent, present])


def hide(ax):
    for spine in ax.spines.values():
        spine.set_visible(False)
    ax.set_yticks([]); ax.set_xticks([])


def plot_matrix(ax, matrix, cmap, hi):
    ax.pcolormesh(matrix, cmap=cmap, vmin=0, vmax=hi, shading='flat')
    ax.set_xlim(0, matrix.shape[1]); ax.set_ylim(len(order), 0)
    hide(ax)


def title(ax, label):
    ax.set_title(label, loc='center', fontweight='bold', fontsize=8, pad=4)


y = {name: i + .5 for i, name in enumerate(order)}
x = tree.depths()
max_x = max(x.values())
segments = []


def walk(clade):
    xc = x[clade]
    if clade.is_terminal():
        yc = y[clade.name]
        segments.append([(xc, yc), (max_x, yc)])
        return yc
    ys = []
    for child in clade.clades:
        yy = walk(child)
        ys.append(yy)
        segments.append([(xc, yy), (x[child], yy)])
    segments.append([(xc, min(ys)), (xc, max(ys))])
    return (min(ys) + max(ys)) / 2


walk(tree.root)
ax = axes[0]
ax.add_collection(LineCollection(segments, color='#30343b', linewidth=.22))
ax.set_xlim(-.004 * max_x, 1.006 * max_x); ax.set_ylim(len(order), 0); hide(ax)
title(ax, 'Tree')

st_keys = list(sty)
st_index = {name: i for i, name in enumerate(st_keys)}
plot_matrix(axes[1], np.array([[st_index.get(g, 3)] for g in st]),
            ListedColormap(list(sty.values())), 3)
title(axes[1], 'ST')
plot_matrix(axes[2], np.array([arg[k] for k in order], dtype=int), binary, 1)
title(axes[2], 'RGI models (113)')
plot_matrix(axes[3], target, binary, 1)
axes[3].vlines(np.arange(1, 4), 0, len(order), color='white', linewidth=.6)
title(axes[3], 'Genes')
axes[3].set_xticks(np.arange(4) + .5,
                   labels=['KPC-2', r'$\it{iucA}$', r'$\it{iroB}$', r'$\it{clbA}$'],
                   rotation=60, ha='right')
axes[3].tick_params(axis='x', length=0, pad=1.5, labelsize=8)

fig.legend(handles=[*[Patch(facecolor=c, label=g) for g, c in sty.items()],
                    Patch(facecolor=present, label='Hit detected'),
                    Patch(facecolor=absent, edgecolor='#c1c9d2', label='No hit detected')],
           loc='lower center', bbox_to_anchor=(.50, .055), ncol=2, frameon=False,
           fontsize=8, handlelength=1.0, handletextpad=.4, columnspacing=.9,
           labelspacing=.35)
fig.text(.50, .012, 'One row per isolate (n = 197)', ha='center', fontsize=8)

fig.savefig(OUT / 'Figure1C.pdf')
fig.savefig(OUT / 'Figure1C.png', dpi=400)
plt.close(fig)
print('wrote Figure1C (65 x 86 mm)')
