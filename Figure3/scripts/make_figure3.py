"""Figure 3 (v1.45 draft): panels a-c as in v1.44.2 plus former Supplementary Fig. S1 as panel d.

Panels a-c are reproduced from Figure3/scripts/make_figure3.py without change to their
content; panel d is the virulence-factor category comparison previously delivered as
Supplementary Fig. S1 (FigureS1/scripts/make_figure_s1.py), re-laid out to the full
double-column width.
"""
import os, csv, collections
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
BASE = Path(__file__).resolve().parents[1]
REPRO = BASE.parent
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

DATA = str(BASE / 'input')
FIG = str(BASE / 'output')
os.makedirs(FIG, exist_ok=True)

LIN = ['ST23', 'ST11', 'ST37']
CM = 1 / 2.54
W = 18.0 * CM                      # 180 mm double column
plt.rcParams.update({'font.size': 8, 'axes.titlesize': 8, 'axes.labelsize': 8,
                     'xtick.labelsize': 8, 'ytick.labelsize': 8, 'legend.fontsize': 8,
                     'font.family': 'DejaVu Sans', 'axes.linewidth': 0.6,
                     'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
                     'pdf.fonttype': 42, 'savefig.dpi': 400})
GREY = '#595959'
PAL = {'ST23': '#2c6fbb', 'ST11': '#d1495b', 'ST37': '#7a9e3f'}


def read(f):
    with open(os.path.join(DATA, f)) as fh:
        return list(csv.DictReader(fh))


def panel(ax, letter, title, sub=None, dx=-0.16, dy=1.16):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=9, fontweight='bold',
            va='top', ha='left')
    ax.set_title(title, loc='left', pad=11 if sub else 4)
    if sub:
        ax.text(0, 1.012, sub, transform=ax.transAxes, fontsize=7, color=GREY,
                va='bottom', ha='left', clip_on=False, wrap=False)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)


def jitter(n, w=0.16, seed=0):
    rng = np.random.default_rng(seed)
    return rng.uniform(-w, w, n)


m = read('markers_scores_per_isolate.csv')
v = read('vf_categories_id80_per_isolate.csv')
assert len(m) == 197 and len(v) == 197

fig = plt.figure(figsize=(W, 14.6 * CM))
gs = fig.add_gridspec(2, 3, height_ratios=[1.0, 1.12], width_ratios=[1, 1.5, 1],
                      wspace=0.45, hspace=0.62)

# ---------------------------------------------------------------- a  score + string test
ax = fig.add_subplot(gs[0, 0])
NCOL = 6
for k, L in enumerate(LIN):
    g = [r for r in m if r['ST'] == L]
    by = collections.defaultdict(list)
    for r in g:
        by[int(r['virulence_score'])].append(r['string_test'] == 'Positive')
    for sc, flags in by.items():
        flags = sorted(flags, reverse=True)
        for idx, pos in enumerate(flags):
            col = idx % NCOL; row = idx // NCOL
            ax.scatter(k + (col - (NCOL - 1) / 2) * 0.105, sc + row * 0.085 - 0.05, s=13,
                       facecolor=PAL[L] if pos else 'white', edgecolor=PAL[L],
                       linewidths=0.7, zorder=3)
ax.set_xticks(range(3)); ax.set_xticklabels(LIN); ax.set_xlim(-0.6, 2.6)
ax.set_yticks(range(6)); ax.set_ylabel('Kleborate virulence score')
ax.legend(handles=[Line2D([], [], marker='o', ls='', color=GREY, ms=4, label='string test +'),
                   Line2D([], [], marker='o', ls='', mfc='white', mec=GREY, ms=4,
                          label='string test −')], frameon=False, loc='center right',
          handletextpad=0.3, borderpad=0.1)
panel(ax, 'a', 'Score and string test', 'one point per isolate')

# ---------------------------------------------------------------- b  marker call status
ax = fig.add_subplot(gs[0, 1])
MARKS = [('yersiniabactin', 'ybt'), ('aerobactin', 'iuc'), ('salmochelin', 'iro'),
         ('colibactin', 'clb'), ('rmpadc', 'rmpADC'), ('rmpA_call', 'rmpA'),
         ('rmpA2_call', 'rmpA2'), ('peg344', 'peg-344')]
STATE = {'unflagged': 0, 'truncation': 1, 'inexact': 2, 'no call': 3}
COLS = ['#1f4e79', '#e8a33d', '#8fb8de', '#f2f2f2']
grid = np.zeros((len(MARKS), 3))
for j, L in enumerate(LIN):
    g = [r for r in m if r['ST'] == L]
    for i, (key, _) in enumerate(MARKS):
        if key == 'peg344':
            frac = sum(1 for r in g if r['peg344'] == '1') / len(g)
            grid[i, j] = 0 if frac > 0.5 else 3
        else:
            c = collections.Counter(r[key] for r in g)
            grid[i, j] = STATE[c.most_common(1)[0][0]]
ax.imshow(grid, aspect='auto', cmap=matplotlib.colors.ListedColormap(COLS), vmin=0, vmax=3)
for j, L in enumerate(LIN):
    g = [r for r in m if r['ST'] == L]
    for i, (key, _) in enumerate(MARKS):
        if key == 'peg344':
            n = sum(1 for r in g if r['peg344'] == '1')
        else:
            n = sum(1 for r in g if r[key] != 'no call')
        ax.text(j, i, f'{n}/{len(g)}', ha='center', va='center', fontsize=7,
                color='white' if grid[i, j] in (0,) else '#262626')
ax.set_xticks(range(3)); ax.set_xticklabels(LIN)
ax.set_yticks(range(len(MARKS))); ax.set_yticklabels([lab for _, lab in MARKS], style='italic')
ax.set_xticks(np.arange(-0.5, 3, 1), minor=True)
ax.set_yticks(np.arange(-0.5, len(MARKS), 1), minor=True)
ax.grid(which='minor', color='white', lw=1.1); ax.tick_params(which='minor', length=0)
for s in ax.spines.values(): s.set_visible(False)
ax.legend(handles=[Patch(fc=COLS[0], label='Unflagged call'),
                   Patch(fc=COLS[1], label='Truncated call'),
                   Patch(fc=COLS[2], label='Inexact match'),
                   Patch(fc=COLS[3], ec='#bfbfbf', label='No call')],
          frameon=False, loc='upper center', bbox_to_anchor=(0.5, -0.09), ncol=2,
          handlelength=1.0, borderpad=0.1, columnspacing=1.0)
panel(ax, 'b', 'Marker call status', 'Colour indicates the most frequent call status')

# ---------------------------------------------------------------- c  resistome + score
ax = fig.add_subplot(gs[0, 2])
RS = {'0': 'white', '1': '#b6c9e0', '2': '#1f4e79'}
for k, L in enumerate(LIN):
    g = [r for r in m if r['ST'] == L]
    for rs in ('0', '1', '2'):
        vals = [int(r['acquired_resistance_genes']) for r in g if r['resistance_score'] == rs]
        ax.scatter(np.full(len(vals), k) + jitter(len(vals), 0.2, k + int(rs) * 7), vals, s=16,
                   facecolor=RS[rs], edgecolor=GREY, linewidths=0.6, zorder=3)
ax.set_xticks(range(3)); ax.set_xticklabels(LIN); ax.set_xlim(-0.6, 2.6)
ax.set_ylabel('acquired resistance genes')
ax.legend(handles=[Line2D([], [], marker='o', ls='', mfc=RS[k], mec=GREY, ms=4,
                          label=k) for k in ('0', '1', '2')],
          frameon=False, loc='upper center', ncol=3, handletextpad=0.2,
          columnspacing=0.55, borderpad=0.1, title='Resistance score', title_fontsize=7)
ax.set_ylim(-0.75, 23.5)
ax.set_yticks([0, 5, 10, 15, 20])
panel(ax, 'c', 'Resistome and score', 'One point per isolate')

# ---------------------------------------------------------------- d  VF categories (former S1)
ax = fig.add_subplot(gs[1, :])
CATS = [c for c in v[0] if c not in ('isolate', 'ST')]
keep = [c for c in CATS if c != 'Exoenzyme']
assert len(keep) == 9
xs = np.arange(len(keep))
for k, L in enumerate(LIN):
    g = [r for r in v if r['ST'] == L]
    off = (k - 1) * 0.26
    for i, c in enumerate(keep):
        vals = [int(r[c]) for r in g]
        ax.scatter(np.full(len(vals), i + off) + jitter(len(vals), 0.07, k + i), vals, s=6,
                   color=PAL[L], alpha=0.5, linewidths=0, zorder=2)
        med = float(np.median(vals))
        ax.plot([i + off - 0.11, i + off + 0.11], [med, med], color='#262626', lw=1.1, zorder=4)
SHORT = {'Nutritional/Metabolic factor': 'Nutritional / metabolic',
         'Immune modulation': 'Immune modulation',
         'Effector delivery system': 'Effector delivery',
         'Antimicrobial activity/Competitive advantage': 'Antimicrobial / competitive'}
ax.set_xticks(xs)
ax.set_xticklabels([SHORT.get(c, c) for c in keep], fontsize=8, rotation=24, ha='right',
                   rotation_mode='anchor')
ax.set_ylabel('virulence factor hits per isolate')
ax.legend(handles=[Line2D([], [], marker='o', ls='', color=PAL[L], ms=4, label=L) for L in LIN],
          frameon=False, loc='upper right', handletextpad=0.3, borderpad=0.1, ncol=3)
panel(ax, 'd', 'Virulence factor categories',
      'Hits retained at ≥80% sequence identity and ≥80% reference coverage; '
      'bar = median; nine of ten categories shown', dx=-0.054, dy=1.17)

fig.savefig(os.path.join(FIG, 'Figure3.pdf'), bbox_inches='tight')
fig.savefig(os.path.join(FIG, 'Figure3.png'), bbox_inches='tight')
plt.close(fig)
print('wrote Figure3')
