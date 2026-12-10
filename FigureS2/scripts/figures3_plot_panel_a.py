"""Plot ARG overlap for selected candidate elements from whole-genome RGI."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({"pdf.use14corefonts": True, "axes.unicode_minus": False, "svg.fonttype": "none"})

ROOT=Path(__file__).resolve().parents[1]
d=pd.read_csv(ROOT/'input/arg_hits_per_selected_element.csv')
out=ROOT/'output';out.mkdir(parents=True,exist_ok=True)
order=['ICE','Other_iMGE','Prophage']
display={'ICE':'ICE','Other_iMGE':'Other iMGE','Prophage':'Prophage'}
colors=['#d46c5c','#6785aa','#a8aaac']
s=d.groupby('element_type').ARG_hit_count.agg(n='size',positive=lambda x:(x>0).sum())
assert s.loc[order,'n'].tolist()==[193,3538,128]
assert s.loc[order,'positive'].tolist()==[3,12,1]
fig,axes=plt.subplots(1,2,figsize=(7.5,3.6),constrained_layout=True)
ax=axes[0]
for i,(name,color) in enumerate(zip(order,colors)):
    p=100*s.loc[name,'positive']/s.loc[name,'n']
    ax.bar(i,p,color=color,width=.62)
    ax.text(i,p+.12,f'{p:.2f}%',ha='center',fontsize=7)
ax.set_xticks(range(3),[f'{display[x]}\nn={s.loc[x,"n"]:,}' for x in order])
ax.set_ylabel('Candidate regions with >=1 ARG hit (%)')
ax.set_ylim(0,4)
ax.set_title('ARG-positive fraction',loc='left',weight='bold')
ax.spines[['top','right']].set_visible(False)
ax.grid(axis='y',alpha=.15)
ax=axes[1]
rng=np.random.default_rng(197)
for i,(name,color) in enumerate(zip(order,colors)):
    vals=d.loc[d.element_type.eq(name)&d.ARG_hit_count.gt(0),'ARG_hit_count'].to_numpy()
    ax.boxplot([vals],positions=[i],widths=.36,showfliers=False,
               patch_artist=True,boxprops={'facecolor':color,'alpha':.28},
               medianprops={'color':'#333333'})
    ax.scatter(i+rng.uniform(-.13,.13,len(vals)),vals,s=14,color=color,
               alpha=.7,edgecolors='none')
ax.set_xticks(range(3),[f'{display[x]}\nARG+ n={s.loc[x,"positive"]}' for x in order])
ax.set_ylabel('ARG hits per ARG-positive region')
ax.set_ylim(0,7)
ax.set_title('Hits among ARG-positive regions',loc='left',weight='bold')
ax.spines[['top','right']].set_visible(False)
ax.grid(axis='y',alpha=.15)
fig.text(.5,-.04,'ICE: retained ICE candidate regions; Other iMGE: other predicted iMGE regions. Values are per region.',
         ha='center',fontsize=7)
stem=out/'Figure3A_ARG_per_element_revised'
for ext in ('pdf','svg','png','tiff'):
    kw={'dpi':600} if ext=='tiff' else {'dpi':300} if ext=='png' else {}
    fig.savefig(f'{stem}.{ext}',bbox_inches='tight',**kw)
plt.close(fig)
print(stem)
