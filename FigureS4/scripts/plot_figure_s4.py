"""New Supplementary Fig. S4 (v1.45) = former Supplementary Fig. S7 panel a only.

Panel b of the former S7 (LASSO and random-forest rankings) is withdrawn. The panel-a
code, data and styling are reproduced unchanged from
FigureS7/scripts/plot_figure_s7.py; only the figure becomes single-panel, so the panel
letter is dropped from the title.
"""
from pathlib import Path
BASE = Path(__file__).resolve().parents[1]
REPRO = BASE.parent
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

T = BASE / 'input'
OUT = BASE / 'output'
OUT.mkdir(parents=True, exist_ok=True)

tests = pd.read_csv(T / 'figure6_single_factor_primary_22166.csv')
plt.rcParams.update({'font.family': 'DejaVu Sans', 'font.size': 8,
                     'pdf.fonttype': 42, 'ps.fonttype': 42, 'svg.fonttype': 'none',
                     'axes.spines.top': False, 'axes.spines.right': False})

fig, ax = plt.subplots(1, 1, figsize=(364.2 / 72, 293.3 / 72))
fig.subplots_adjust(left=.155, right=.97, bottom=.15, top=.89)

tests = tests[tests.P_value_MWU.notna()].copy()
assert len(tests) == 138, len(tests)
tests['neglogP'] = -np.log10(tests.P_value_MWU.clip(lower=np.finfo(float).tiny))
levels = [
    (tests.P_value_MWU >= .05, '#b6bec4', 'p ≥ 0.05'),
    ((tests.P_value_MWU < .05) & (tests.P_BH >= .05), '#8aa4bc', 'nominal p < 0.05'),
    ((tests.P_BH < .05) & (tests.P_Bonferroni >= .05), '#d8a650', 'BH q < 0.05'),
    (tests.P_Bonferroni < .05, '#c7524a', 'Bonferroni p < 0.05')]
for mask, color, label in levels:
    d = tests.loc[mask]
    ax.scatter(d.Mean_Difference, d.neglogP, s=21, color=color, alpha=.83,
               edgecolor='white', linewidth=.25, label=label)
ax.axhline(-np.log10(.05), color='#8d979f', linestyle='--', linewidth=.7)
ax.axvline(0, color='#b5bcc2', linewidth=.7)
for name in ('3HP', 'dXTPase', 'PDC-S21', 'kiwa'):
    row = tests.set_index('Defense_Feature').loc[name]
    offsets = {'3HP': (-26, -14), 'PDC-S21': (3, 7), 'kiwa': (2, -12)}
    ax.annotate(name, (row.Mean_Difference, row.neglogP), xytext=offsets.get(name, (2, 3)),
                textcoords='offset points', fontsize=6)
ax.set_xlabel('Mean UGD difference (present − absent)')
ax.set_ylabel('−log10 nominal p')
ax.set_title('Unadjusted defense-system screen', loc='left', weight='bold')
ax.legend(frameon=False, fontsize=6, loc='upper right')
ax.grid(alpha=.12)

for ext in ('pdf', 'png'):
    fig.savefig(OUT / f'FigureS4.{ext}', dpi=300)
plt.close(fig)
print('wrote FigureS4 (former S7a), single panel')
