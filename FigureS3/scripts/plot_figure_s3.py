from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

work = Path(__file__).resolve().parents[1]
out = work/'output'
out.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8,'pdf.fonttype':42,
                     'svg.fonttype':'none','axes.spines.top':False,'axes.spines.right':False})
palette = {'ST23':'#3774B5','ST11':'#D5A12F','ST37':'#53B7B7'}
refs = ['KP415_p2','KP177_p2']
colors = ['#39739e','#a8503c']
labels = ['KP-415.p2 related','KP-177.p2 related']

def save(fig,name):
    for ext in ('pdf','png','svg'):
        fig.savefig(out/f'{name}.{ext}', dpi=300, facecolor='white')
    plt.close(fig)

def stars(q):
    return '***' if q<.001 else '**' if q<.01 else '*' if q<.05 else 'ns'

def plot_figure8():
    root=work/'input'
    pop=pd.read_csv(root/'assembly_country_ST_status.tsv',sep='\t')
    plasmids=pd.read_csv(root/'per_plasmid_aggregate_features.tsv',sep='\t')
    classes=pd.read_csv(root/'drug_class_comparisons_Fisher_BH.tsv',sep='\t')
    classes=classes[classes.screen.eq('similar')].reset_index(drop=True)
    burden=pd.read_csv(root/'burden_comparisons_Wilcoxon_BH.tsv',sep='\t')
    rng=np.random.default_rng(197)
    fig=plt.figure(figsize=(9.1,7.05),layout='constrained')
    grid=fig.add_gridspec(2,4,height_ratios=(1,1.32))
    a=fig.add_subplot(grid[0,:2])
    for i,(ref,color,label) in enumerate(zip(refs,colors,labels)):
        for j,(st,position) in enumerate([(True,0),(False,1)]):
            block=pop[pop.ST.eq('ST11').eq(st)]
            n=int(block[f'{ref}_similar'].sum()); N=len(block)
            x=position+(i-.5)*.31
            a.bar(x,100*n/N,width=.29,color=color,label=label if j==0 else None)
            a.text(x,100*n/N+.7,f'{n}/{N:,}',ha='center',fontsize=7)
    a.set(xticks=[0,1],xticklabels=['ST11','Other ST labels'],ylabel='Assemblies with related\nplasmid structure (%)',ylim=(0,24))
    a.set_title('a   Host sequence type',loc='left',weight='bold')
    a.legend(loc='upper right',frameon=False,fontsize=7)
    for j,(metric,ylabel) in enumerate([('resfinder_distinct_label_n','ARG types per plasmid'),
                                        ('ARG_type_density_per_100kb','ARG types per 100 kb')]):
        ax=fig.add_subplot(grid[0,j+2])
        groups=[]
        for i,(ref,color) in enumerate(zip(refs,colors),1):
            col=f'{ref}_similar'
            ids=set(pop.loc[pop[col].eq(1),'accession'])
            values=plasmids.loc[plasmids.reference.eq(ref)&plasmids.assembly_accession.isin(ids)&
                                plasmids.classification.eq('结构相近'),metric].to_numpy()
            assert len(values)==[81,19][i-1], (ref, len(values))
            groups.append(values)
            ax.scatter(i+rng.uniform(-.18,.18,len(values)),values,s=8,alpha=.40,color=color)
        ax.boxplot(groups,widths=.36,showfliers=False,medianprops={'color':'#151515','linewidth':1.2})
        ax.set(xticks=[1,2],xticklabels=['415\nn=81','177\nn=19'],ylabel=ylabel,xlim=(.55,2.45))
        if j==0:
            ax.set_title('b   ARG burden',loc='left',weight='bold')
    c=fig.add_subplot(grid[1,:])
    y=np.arange(len(classes))
    for i,(prefix,color,label) in enumerate(zip(('KP415','KP177'),colors,labels)):
        pct=classes[f'{prefix}_positive_pct']
        c.barh(y+(i-.5)*.33,pct,height=.30,color=color,label=label)
    c.set(yticks=y,yticklabels=classes.drug_class,xlabel='Plasmid records with at least one ARG of the class (%)',xlim=(0,108),xticks=[0,25,50,75,100])
    c.invert_yaxis()
    c.set_title('c   ARG functional classes',loc='left',weight='bold')
    for i,q in enumerate(classes.q_BH):
        if q<.05:
            c.text(102,i,stars(q),va='center',fontsize=8)
    c.legend(loc='lower center',bbox_to_anchor=(.54,-.26),ncol=2,frameon=False,fontsize=8)
    save(fig,'FigureS3')

plot_figure8()
