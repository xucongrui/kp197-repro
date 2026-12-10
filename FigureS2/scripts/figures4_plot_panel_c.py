"""Plot per-isolate VF functional-category burden for the three major STs."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({"pdf.use14corefonts": False,"pdf.fonttype":42,"font.family":"Arial","font.size":10, "axes.unicode_minus": False, "svg.fonttype": "none"})
from matplotlib.colors import LogNorm

ROOT=Path(__file__).resolve().parents[1]
T=ROOT/'input';F=ROOT/'output'
F.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(T/'vf_master_exclusive_sources.csv',usecols=['ST','source','VF_category'])
metadata=pd.read_csv(ROOT/'input/mge_per_isolate_197.csv')
sts=['ST11','ST23','ST37']
n=metadata.ST.value_counts().loc[sts]
assert n.to_dict()=={'ST11':24,'ST23':30,'ST37':17}
sub=d[d.ST.isin(sts)&d.source.isin(['ICE','Other_iMGE'])]
cats=sub.VF_category.value_counts().index.tolist()
counts=sub.groupby(['source','ST','VF_category']).size().rename('hit_count').reset_index()
grid=pd.MultiIndex.from_product([['ICE','Other_iMGE'],sts,cats],
                                names=['source','ST','VF_category']).to_frame(index=False)
counts=grid.merge(counts,on=['source','ST','VF_category'],how='left').fillna({'hit_count':0})
counts['n_isolates']=counts.ST.map(n)
counts['hits_per_isolate']=counts.hit_count/counts.n_isolates
counts.to_csv(ROOT/'output/figure4D_mobile_VF_category_per_isolate.csv',index=False)
matrix=counts.pivot(index=['source','ST'],columns='VF_category',values='hits_per_isolate')
matrix=matrix.reindex(pd.MultiIndex.from_product([['ICE','Other_iMGE'],sts]))[cats]
plt.rcParams.update({'font.family':'Arial','font.size':10,
                     'pdf.fonttype':42,'ps.fonttype':42})
fig,ax=plt.subplots(figsize=(8.6,3.7))
fig.subplots_adjust(left=.255,right=.92,top=.99,bottom=.38)
values=matrix.to_numpy()
im=ax.imshow(values,aspect='auto',cmap='YlOrRd',vmin=0,vmax=np.ceil(values.max()))
ax.set_xticks(range(len(cats)),[x.replace('Nutritional/Metabolic factor','Nutritional / metabolic').replace('Effector delivery system','Effector delivery') for x in cats],
              rotation=35,ha='right',fontsize=8.4)
ax.set_yticks(range(len(matrix)),[f'{"Other iMGE regions" if src=="Other_iMGE" else "Retained ICE regions"}  {st} (n={n[st]})' for src,st in matrix.index],fontsize=8.4)
ax.axhline(2.5,color='white',linewidth=2)
for i in range(values.shape[0]):
    for j in range(values.shape[1]):
        if values[i,j]>=.3:
            ax.text(j,i,f'{values[i,j]:.1f}',ha='center',va='center',
                    color='white' if values[i,j]>values.max()*.55 else '#25313a',fontsize=7.4)
cb=fig.colorbar(im,ax=ax,shrink=.83,pad=.02)
cb.set_label('VF hits per isolate')
totals=counts[counts.source.eq('Other_iMGE')].groupby('ST').hits_per_isolate.sum()
assert [round(totals.loc[g],2) for g in ('ST23','ST11','ST37')]==[2.83,.67,.35]
label='; '.join(f'{g} {totals.loc[g]:.2f}' for g in ('ST23','ST11','ST37'))
fig.text(.01,.077,'All-category Other iMGE hits per isolate: '+label,fontsize=8.4)
fig.text(.01,.025,'Means include all isolates of each ST, including zero-hit isolates.',fontsize=8.4)
stem=F/'Figure4D_mobile_VF_category_per_isolate_revised'
for ext in ('pdf','svg'):
    kw={'dpi':600} if ext=='tiff' else {'dpi':300} if ext=='png' else {}
    fig.savefig(f'{stem}.{ext}',bbox_inches='tight',**kw)
plt.close(fig)
print(stem)
