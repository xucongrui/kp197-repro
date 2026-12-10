"""Plot corrected VF source panels with the historical Python analysis backend."""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({"pdf.use14corefonts": False,"pdf.fonttype":42,"font.family":"Arial","font.size":10, "axes.unicode_minus": False, "svg.fonttype": "none"})

ROOT=Path(__file__).resolve().parents[1]
TABLES=ROOT/'input'
FINAL=ROOT/'output'
FINAL.mkdir(parents=True, exist_ok=True)
SUMMARY = json.loads((TABLES / 'pca_summary.json').read_text())
COLORS = {'ST11': '#D5A12F', 'ST23': '#3774B5', 'ST37': '#53B7B7'}

def save(fig, stem):
    for ext in ('pdf', 'svg'):
        kwargs = {'dpi': 600} if ext == 'tiff' else {'dpi': 300} if ext == 'png' else {}
        fig.savefig(FINAL / f'{stem}.{ext}', bbox_inches='tight', **kwargs)
    plt.close(fig)

plt.rcParams.update({'font.family':'Arial','font.size':10,
                     'pdf.fonttype': 42, 'ps.fonttype': 42,
                     'axes.spines.top': False, 'axes.spines.right': False})
fig, axes = plt.subplots(1, 3, figsize=(10.8, 3.55), constrained_layout=True)
for ax, source in zip(axes, ('no-iMGE', 'ICE', 'Other_iMGE')):
    stem = f'{source.replace("-", "_")}_ICE_priority_scores.csv'
    d = pd.read_csv(TABLES / stem)
    info = SUMMARY['primary'][source]
    other = ~d.ST.isin(COLORS)
    ax.scatter(d.loc[other, 'PC1'], d.loc[other, 'PC2'], s=13,
               color='#aab2b9', alpha=.62, linewidths=0, label='Other STs')
    for st, color in COLORS.items():
        sub = d[d.ST.eq(st)]
        ax.scatter(sub.PC1, sub.PC2, s=21, color=color, alpha=.84,
                   edgecolors='white', linewidths=.25,
                   label=st)
    ax.axhline(0, color='#d3d8dc', linewidth=.6, zorder=0)
    ax.axvline(0, color='#d3d8dc', linewidth=.6, zorder=0)
    label = {'no-iMGE':'Outside retained*','ICE':'ICE regions','Other_iMGE':'Other iMGE regions'}[source]
    ax.set_title(f'{label}  |  n={info["n_isolates"]}',
                 loc='left', fontsize=9.4, weight='bold')
    ax.set_xlabel(f'PC1 ({info["PC1_percent"]:.1f}%)')
    ax.set_ylabel(f'PC2 ({info["PC2_percent"]:.1f}%)')
    ax.grid(alpha=.12, linewidth=.5)
handles, labels = axes[0].get_legend_handles_labels()
fig.legend(handles, labels, loc='lower center', ncol=4,
           bbox_to_anchor=(.5, -.085), frameon=False, fontsize=8.4)
fig.text(.5,-.14,'* Outside retained ICE and other predicted iMGE regions; prophage regions are not excluded.',
         ha='center',fontsize=7.9)
save(fig, 'Figure4C_VF_source_PCA_revised')

data = pd.read_csv(TABLES / 'vf_master_exclusive_sources.csv')
counts = data.groupby(['VF_category', 'source']).size().unstack(fill_value=0)
counts = counts.reindex(columns=['no-iMGE', 'ICE', 'Other_iMGE'], fill_value=0)
counts['total'] = counts.sum(axis=1)
counts['mobile_fraction'] = (counts.ICE + counts.Other_iMGE) / counts.total
counts = counts.sort_values('mobile_fraction')
counts.to_csv(ROOT/'output/vf_category_source_counts_and_fraction.csv')

fig, ax = plt.subplots(figsize=(7.25, 4.55), constrained_layout=True)
y = np.arange(len(counts))
ax.barh(y, counts.ICE / counts.total * 100, height=.67,
        color='#e5916f', label='ICE overlap')
ax.barh(y, counts.Other_iMGE / counts.total * 100,
        left=counts.ICE / counts.total * 100, height=.67,
        color='#7f9fc6', label='Other predicted iMGE-region overlap')
ax.set_yticks(y, counts.index)
ax.set_xlabel('VF hits overlapping candidate elements (% of category)')
ax.set_xlim(0, max(1, float(counts.mobile_fraction.max() * 100 * 1.14)))
ax.grid(axis='x', alpha=.18, linewidth=.5)
ax.set_axisbelow(True)
ax.legend(loc='lower right', frameon=False, fontsize=8.4)
fig.text(.01, -.025, 'Each whole-genome VF hit is counted once; ICE has priority for dual overlaps.',
         fontsize=8.4)
save(fig, 'Figure4E_VF_category_source_revised')
print('Wrote revised Figure 4C/E panels and source-count table')
