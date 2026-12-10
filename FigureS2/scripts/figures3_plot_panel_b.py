"""Show both zero frequency and nonzero VF burden for selected elements."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
plt.rcParams.update({"pdf.use14corefonts": False,"pdf.fonttype":42,"font.family":"Arial","font.size":10, "axes.unicode_minus": False, "svg.fonttype": "none"})

ROOT=Path(__file__).resolve().parents[1]
T=ROOT/'input';F=ROOT/'output'
F.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(T/'vf_hits_per_selected_element.csv')
order=['ICE','Other_iMGE','Prophage']
display={'ICE':'ICE','Other_iMGE':'Other iMGE','Prophage':'Prophage'}
colors=['#d46c5c','#6785aa','#a8aaac']
summary=d.groupby('element_type').vf_hit_count.agg(n='size',positive=lambda x:(x>0).sum())
fig,axes=plt.subplots(1,2,figsize=(7.5,3.6),constrained_layout=True)
ax=axes[0]
for i,(name,color) in enumerate(zip(order,colors)):
    p=summary.loc[name,'positive']/summary.loc[name,'n']*100
    ax.bar(i,p,color=color,width=.62)
    ax.text(i,p+.7,f'{p:.1f}%',ha='center',fontsize=8.4)
ax.set_xticks(range(3),[f'{display[x]}\nn={summary.loc[x,"n"]:,}' for x in order])
ax.set_ylabel('Candidate regions with >=1 VF hit (%)')
ax.set_ylim(0,100)
ax.set_title('VF-positive fraction',loc='left',weight='bold')
ax.spines[['top','right']].set_visible(False)
ax.grid(axis='y',alpha=.15)
ax=axes[1]
rng=np.random.default_rng(197)
for i,(name,color) in enumerate(zip(order,colors)):
    vals=d.loc[d.element_type.eq(name)&d.vf_hit_count.gt(0),'vf_hit_count'].to_numpy()
    ax.boxplot([vals],positions=[i],widths=.36,showfliers=False,
               patch_artist=True,boxprops={'facecolor':color,'alpha':.28},
               medianprops={'color':'#333333'})
    ax.scatter(i+rng.uniform(-.13,.13,len(vals)),vals,s=9,color=color,alpha=.4,
               edgecolors='none')
ax.set_xticks(range(3),[f'{display[x]}\nVF+ n={summary.loc[x,"positive"]}' for x in order])
ax.set_ylabel('VF hits per VF-positive region')
ax.set_title('Hits among VF-positive regions',loc='left',weight='bold')
ax.spines[['top','right']].set_visible(False)
ax.grid(axis='y',alpha=.15)
fig.text(.5,-.04,'ICE: retained ICE candidate regions; Other iMGE: other predicted iMGE regions. Values are per region.',
         ha='center',fontsize=8.4)
stem=F/'Figure4A_VF_per_element_revised'
for ext in ('pdf','svg'):
    kw={'dpi':600} if ext=='tiff' else {'dpi':300} if ext=='png' else {}
    fig.savefig(f'{stem}.{ext}',bbox_inches='tight',**kw)
plt.close(fig)
print(stem)
