"""Figure 6 - candidate mobile genetic feature counts against core-gene allelic
distance within each lineage. Points are between-patient pairs; the rho and q
annotated on each panel are the between-patient sensitivity analysis of
Supplementary Table S4 (not the patient-first primary analysis)."""
import csv, os, numpy as np, pandas as pd
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, LogLocator, FuncFormatter, MaxNLocator

HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN=os.path.join(HERE,'input'); OUT=os.path.join(HERE,'output'); os.makedirs(OUT,exist_ok=True)

PAL={'ST23':'#2c6fbb','ST11':'#d1495b','ST37':'#7a9e3f'}
plt.rcParams.update({'font.size':8,'font.family':'DejaVu Sans','axes.linewidth':0.6,
                     'xtick.major.width':0.6,'ytick.major.width':0.6,'pdf.fonttype':42})

tot={}
for cls in ['ICE','Other_iMGE','Prophage','Replicon']:
    for r in csv.DictReader(open(os.path.join(IN,cls+'.csv'))):
        k=(r.get('Strain') or r.get('﻿Strain')).strip(); tot[k]=tot.get(k,0)+float(r['Count'])
st=pd.read_csv(os.path.join(IN,'markers_scores_per_isolate.csv'))[['isolate','ST']]
st['total']=st['isolate'].map(tot)
d=pd.read_csv(os.path.join(IN,'cgmlst_pairwise_distances.csv'))
stats={'ST23':(0.220,'0.020'),'ST11':(0.567,'0.0003'),'ST37':(0.414,'0.0048')}

fig,axes=plt.subplots(1,3,figsize=(180/25.4,66/25.4))
for ax,L,lab in zip(axes,['ST23','ST11','ST37'],['a','b','c']):
    cnt={r.isolate:r.total for r in st[st.ST==L].itertuples()}
    sub=d[(d.ST==L)&(~d.same_patient.astype(bool))]
    sub=sub[sub.isolate_a.isin(cnt)&sub.isolate_b.isin(cnt)]
    x=sub['allelic_distance'].values.astype(float)
    y=np.abs(sub['isolate_a'].map(cnt).values - sub['isolate_b'].map(cnt).values)
    jy=y+np.random.default_rng(8).normal(0,0.10,len(y))
    ax.scatter(x,jy,s=4.5,alpha=0.35,color=PAL[L],linewidths=0,rasterized=True)
    qs=np.quantile(x,[0,.25,.5,.75,1.0])
    for a,b in zip(qs[:-1],qs[1:]):
        m=(x>=a)&(x<=b)
        if m.sum()>3:
            ax.hlines(np.median(y[m]), max(a,x.min()), b, color='#2b2b2b', lw=1.4, zorder=5)
    rho,q=stats[L]
    ax.set_xscale('log')
    # Keep each heading within its own panel, using point offsets above the frame.
    heading = {'xycoords':'axes fraction','textcoords':'offset points','va':'baseline'}
    ax.annotate(lab,(0,1),xytext=(0,23),fontsize=9.5,fontweight='bold',**heading)
    ax.annotate(L,(0,1),xytext=(14,23),fontsize=8.5,fontweight='bold',**heading)
    ax.annotate(f'{len(x)} pairs',(1,1),xytext=(0,23),ha='right',fontsize=8,
                color='#595959',**heading)
    ax.annotate(r'$\rho$'+f' = {rho:.3f}     q = {q}',(0,1),xytext=(0,9),fontsize=8,
                color='#595959',**heading)
    ax.set_xlabel('Core-gene allelic distance')
    if lab=='a': ax.set_ylabel('Difference in candidate\nmobile genetic feature count')
    ax.spines['top'].set_visible(False); ax.spines['right'].set_visible(False)
    ax.set_ylim(-0.8, y.max()*1.12)
    # The ST23 distances occupy less than one decade around the 100 tick.
    x_ticks = FixedLocator([100, 200, 400]) if L == 'ST23' else LogLocator(base=10, numticks=5)
    ax.xaxis.set_major_locator(x_ticks)
    ax.xaxis.set_minor_locator(LogLocator(base=10, subs=(2,3,5), numticks=12))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v,_: f'{int(v):,}' if v>=1 else ''))
    ax.xaxis.set_minor_formatter(FuncFormatter(lambda v,_: ''))
    ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
    ax.tick_params(length=2.5)
fig.subplots_adjust(left=0.105,right=0.985,top=0.78,bottom=0.21,wspace=0.26)
fig.savefig(os.path.join(OUT,'Figure6.pdf'),dpi=600)
fig.savefig(os.path.join(OUT,'Figure6.png'),dpi=300)
print('saved Figure6.pdf / .png (180 x 66 mm)')
