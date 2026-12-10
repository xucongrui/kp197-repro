from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({"pdf.use14corefonts": True, "axes.unicode_minus": False, "svg.fonttype": "none"})
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch, Circle

ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'output';OUT.mkdir(exist_ok=True)
top=pd.read_csv(ROOT/'input/top5_replicons.csv')
edges=pd.read_csv(ROOT/'input/top5_ARG_edges.csv')
pairs=pd.read_csv(ROOT/'input/replicon_ARG_pairs_35x73.csv')
names=top.replicon.tolist()
assert len(names)==5 and names[0]=='IncR'
assert set(edges.replicon)==set(names)
plt.rcParams.update({'font.family':'sans-serif','font.sans-serif':['Arial','Helvetica','DejaVu Sans'],
                     'font.size':7,'pdf.fonttype':42,'svg.fonttype':'none',
                     'axes.spines.top':False,'axes.spines.right':False})

def save(fig,stem):
    for ext in ('pdf','svg','png','tiff'):
        kw={'dpi':600,'pil_kwargs':{'compression':'tiff_lzw'}} if ext=='tiff' else {'dpi':300} if ext=='png' else {}
        fig.savefig(OUT/f'{stem}.{ext}',bbox_inches='tight',facecolor='white',**kw)
    plt.close(fig)

class_order=['Beta-lactam','Aminoglycoside','Fluoroquinolone','Sulfonamide',
             'Trimethoprim','Tetracycline','Phenicol','Macrolide','Fosfomycin',
             'Disinfectant','Rifamycin']

# D: every gene in the displayed top-five network, grouped by curated class.
union=set(edges.ARG)
geneclass=edges[['ARG','display_class']].drop_duplicates().set_index('ARG').display_class
gene_order=[]
for c in class_order:
    subset=sorted([g for g in union if geneclass[g]==c],
                  key=lambda g:(-int(edges.loc[edges.ARG.eq(g),'both'].max()),g))
    gene_order.extend(subset)
assert len(gene_order)==len(union)==44
sub=pairs[pairs.replicon.isin(names)&pairs.ARG.isin(union)].copy()
sub['percent']=100*sub.both/sub.n_replicon
heat=sub.pivot(index='ARG',columns='replicon',values='percent').reindex(index=gene_order,columns=names)
assert heat.notna().all().all()
fig,ax=plt.subplots(figsize=(9.1,12.2))
fig.subplots_adjust(left=.27,right=.82,top=.94,bottom=.19)
im=ax.imshow(heat.to_numpy(),aspect='auto',cmap='Blues',vmin=0,vmax=100,
             interpolation='nearest')
ax.set_yticks(np.arange(len(gene_order)),gene_order,fontsize=6.5)
ax.set_xticks(np.arange(5),[f'{r}\n(n={int(top.loc[top.replicon.eq(r),"n_isolates"].iloc[0])})'
                            for r in names],rotation=40,ha='right',fontsize=7)
bound=0
for c in class_order:
    n=sum(geneclass[g]==c for g in gene_order)
    if n:
        if bound>0:ax.axhline(bound-.5,color='#778A99',lw=.7)
        ax.text(5.14,bound+(n-1)/2,c,va='center',fontsize=6.6,color='#4E5B66')
        bound+=n
ax.set_xlim(-.5,6.1)
ax.tick_params(length=0)
for sp in ax.spines.values():sp.set_visible(False)
cb=fig.colorbar(im,ax=ax,fraction=.025,pad=.02,shrink=.45)
cb.set_label('Isolates with ARG (%)',fontsize=7)
fig.text(.02,.035,'Rows are the 44 ARG names with at least one top-five network edge (>=2 isolates). '
         'Each cell uses all observed co-detections, including a single isolate.',fontsize=7,color='#4A5661')
save(fig,'FigureS2C')
print('Python figures complete: 5 replicons, 11 classes, 44 ARG names')
