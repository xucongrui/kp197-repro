"""Figure 5 (v1.45 draft): panels a-e as in v1.44.2 plus former Supplementary Fig. S6 as f, g.

Panels a-e reproduce Figure5/scripts/make_figure5.py without change to their content.
Panels f and g are the defence-system component count and unique-gene diversity
comparisons previously delivered as Supplementary Fig. S6a, b
(FigureS6/scripts/make_figure_s6.py).

The two panel groups use different Benjamini-Hochberg correction families: a-e belong to
the 15 isolate-level comparisons for candidate mobile genetic feature counts; f and g
belong to the six pairwise comparisons of component counts and UGD. This distinction is
not drawn inside the figure and must be stated in the figure legend.
"""
from pathlib import Path
BASE = Path(__file__).resolve().parents[1]
REPRO = BASE.parent
from statistics import median
from collections import Counter
import csv

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np

IN = BASE / 'input'
OUT = BASE / 'output'
OUT.mkdir(parents=True, exist_ok=True)

groups = ('ST23', 'ST11', 'ST37')
colors = dict(zip(groups, ('#2c6fbb', '#d1495b', '#7a9e3f')))
mm = 1 / 25.4
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8, 'axes.linewidth': .6,
                     'axes.spines.top': False, 'axes.spines.right': False, 'pdf.fonttype': 42,
                     'xtick.major.width': .6, 'ytick.major.width': .6})

# ----------------------------------------------------------------- data (a-e)
with (IN / 'mge_counts_71.csv').open(newline='') as source:
    rows = []
    for r in csv.DictReader(source):
        rows.append((r['isolate'], r['ST'], '',
                     *(int(r[c]) for c in ('Other_iMGE', 'ICE', 'Prophage', 'Replicon', 'Total'))))
assert len(rows) == 71
assert [sum(row[1] == st for row in rows) for st in groups] == [30, 24, 17]
assert [median([int(row[7]) for row in rows if row[1] == st]) for st in groups] == [21, 30, 25]

# ----------------------------------------------------------------- data (f, g)
with (IN / 'figure6_three_lineages_primary_71.csv').open() as file:
    entries = list(csv.DictReader(file))
with (IN / 'Figure5fg_lineage_pairwise_BH6.csv').open() as file:
    comparisons = list(csv.DictReader(file))
assert len(entries) == 71 and len(comparisons) == 6
assert [median([float(r['Defense_Element_Hits']) for r in entries if r['ST'] == st])
        for st in groups] == [34, 32, 29]

fig = plt.figure(figsize=(183 * mm, 163 * mm))
gs = fig.add_gridspec(3, 6, height_ratios=[1.0, 1.0, 1.42],
                      left=.085, right=.965, bottom=.055, top=.955,
                      wspace=1.35, hspace=.58)

# ----------------------------------------------------------------- a-e
fields = [('a', 'Combined features', 7, (0, slice(0, 2))),
          ('b', 'Other iMGE regions', 3, (0, slice(2, 4))),
          ('c', 'ICE regions', 4, (0, slice(4, 6))),
          ('d', 'Prophage regions', 5, (1, slice(0, 2))),
          ('e', 'Replicon hits', 6, (1, slice(2, 4)))]
for letter, title, index, cell in fields:
    ax = fig.add_subplot(gs[cell])
    for pos, st in enumerate(groups, 1):
        values = [int(row[index]) for row in rows if row[1] == st]
        for value, n in Counter(values).items():
            offsets = np.linspace(-.22, .22, n) if n > 1 else np.array([0.])
            ax.scatter(pos + offsets, [value] * n, s=7, color=colors[st], alpha=.75,
                       edgecolor='none', zorder=3)
        ax.hlines(median(values), pos - .29, pos + .29, colors='#252525', linewidth=1, zorder=4)
    ax.set_xlim(.51, 3.49)
    ax.set_ylim(bottom=-.4)
    ax.set_xticks([1, 2, 3], groups)
    ax.yaxis.get_major_locator().set_params(integer=True)
    if letter in ('a', 'd'):
        ax.set_ylabel('Count per isolate')
    ax.set_title(title, loc='left', fontsize=8)
    ax.text(-.19, 1.12, letter, transform=ax.transAxes, weight='bold', fontsize=9, va='bottom')

# ----------------------------------------------------------------- f, g  (former S6a, b)
rng = np.random.default_rng(197)
for letter, var, title, label, cell in [
        ('f', 'Defense_Element_Hits', 'Defence system component counts',
         'Component hits per isolate', (2, slice(0, 3))),
        ('g', 'Mean_UGD_primary', 'Unique-gene diversity',
         'Mean pairwise UGD', (2, slice(3, 6)))]:
    ax = fig.add_subplot(gs[cell])
    values = [[float(row[var]) for row in entries if row['ST'] == st] for st in groups]
    boxes = ax.boxplot(values, positions=[1, 2, 3], patch_artist=True, widths=.36,
                       showfliers=False,
                       medianprops={'color': '#303030', 'linewidth': 1.0},
                       boxprops={'linewidth': .65}, whiskerprops={'linewidth': .65},
                       capprops={'linewidth': .65})
    for pos, (patch, st, v) in enumerate(zip(boxes['boxes'], groups, values), 1):
        patch.set_facecolor(colors[st])
        patch.set_alpha(.25)
        ax.scatter(pos + rng.uniform(-.125, .125, len(v)), v, s=12, color=colors[st], alpha=.76,
                   edgecolor='white', linewidth=.22, zorder=3)
    ax.set_xticks([1, 2, 3], [f'{st}\n(n = {len(v)})' for st, v in zip(groups, values)])
    ax.set_xlim(.55, 3.45)
    ax.set_ylabel(label)
    ax.set_title(title, loc='left', fontsize=8)
    ax.text(-.115, 1.09, letter, transform=ax.transAxes, weight='bold', fontsize=9, va='bottom')
    ymin, ymax = min(min(v) for v in values), max(max(v) for v in values)
    span = ymax - ymin
    matches = [r for r in comparisons if r['variable'] == var]
    pairs = sorted([(sorted([groups.index(r['group_A']) + 1, groups.index(r['group_B']) + 1]),
                     float(r['p_BH6'])) for r in matches],
                   key=lambda row: (row[0][1] - row[0][0], row[0][0]))
    for layer, ((left, right), q) in enumerate(pairs):
        y = ymax + (.15 + layer * .15) * span
        if q < .001:
            coefficient, power = f'{q:.2e}'.split('e')
            number = coefficient + ' × 10' + str(int(power)).translate(
                str.maketrans('-0123456789', '⁻⁰¹²³⁴⁵⁶⁷⁸⁹'))
        else:
            number = f'{q:.3g}'
        ax.plot([left, left, right, right], [y - .033 * span, y, y, y - .033 * span],
                color='#303030', lw=.6)
        ax.text((left + right) / 2, y + .012 * span, f'q = {number}', ha='center', va='bottom',
                fontsize=6.8)
    ax.set_ylim(ymin - .09 * span, ymax + .57 * span)

fig.savefig(OUT / 'Figure5.pdf')
fig.savefig(OUT / 'Figure5.png', dpi=400)
plt.close(fig)
print('wrote Figure5')
