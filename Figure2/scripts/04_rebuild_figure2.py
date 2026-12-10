"""Set Figure 2 typography at its final width using the v1.44 input data."""
from pathlib import Path
from collections import Counter, defaultdict
import csv
import io
import json
import subprocess
import sys

import fitz
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np

ROOT=Path(__file__).resolve().parent.parent
INPUT=ROOT/'input'
OUTPUT=ROOT/'output'
MM=72/25.4
WIDTH=180
TOP_HEIGHT=77.5
GAP=5.3
LABEL_BAND=7.5
ST=('ST23','ST11','ST37')
COLOUR={'ST23':'#2c6fbb','ST11':'#d1495b','ST37':'#7a9e3f'}
GREY='#4d4d4d'
matplotlib.rcParams.update({'font.family':'DejaVu Sans','font.size':8.5,
 'axes.titlesize':10,'axes.labelsize':9,'xtick.labelsize':8.5,'ytick.labelsize':8.5,
 'legend.fontsize':8.5,'axes.linewidth':.60,'pdf.fonttype':42,'svg.fonttype':'none',
 'xtick.major.width':.60,'ytick.major.width':.60,'savefig.facecolor':'white'})

def read_csv(path):
    with path.open(newline='',encoding='utf-8-sig') as f:
        return list(csv.DictReader(f))

def pdf_from_figure(fig):
    out=io.BytesIO()
    fig.savefig(out,format='pdf')
    plt.close(fig)
    return fitz.open(stream=out.getvalue(),filetype='pdf')

def group_title(fig,x,letter,title,subtitle):
    fig.text(x,0.95,letter,fontweight='bold',fontsize=12,va='top')
    fig.text(x+0.058,0.935,title,fontweight='bold',fontsize=9.8,va='top')
    fig.text(x+0.058,0.872,subtitle,fontsize=8.5,color=GREY,va='top')

def make_top():
    rows=read_csv(INPUT/'cgmlst_pairwise_distances.csv')
    counts=Counter((r['ST'],int(r['same_patient'])) for r in rows)
    assert counts=={('ST23',0):428,('ST23',1):7,('ST11',0):263,('ST11',1):13,('ST37',0):130,('ST37',1):6}
    assert len({(r['ST'],*sorted((r['isolate_a'],r['isolate_b']))) for r in rows})==847
    assert Counter(r['ST'] for r in rows if r['same_patient']=='0' and int(r['allelic_distance'])<=20)=={'ST11':49,'ST37':5}
    grouped=defaultdict(list)
    for r in rows:
        grouped[r['ST'],r['same_patient']].append(int(r['allelic_distance']))
    frozen_wards=read_csv(INPUT/'ST11_largest_cluster_ward_counts.csv')
    cluster=read_csv(INPUT/'ST11_C02_isolate_ward.csv')
    patient={r['isolate']:r['patient_label'] for r in read_csv(INPUT/'patient_groups.csv')}
    cluster_patients=len({patient[r['isolate']] for r in cluster})
    assert len(cluster)==len({r['isolate'] for r in cluster})==14 and cluster_patients==8
    assert {r['cluster'] for r in cluster}=={'ST11_C02'}
    ward_counts=Counter(r['ward'] for r in cluster)
    assert {r['ward']:int(r['isolates']) for r in frozen_wards}==ward_counts
    wards=[r['ward'] for r in frozen_wards]
    ward_values=[ward_counts[ward] for ward in wards]
    fig=plt.figure(figsize=(WIDTH/25.4,TOP_HEIGHT/25.4))
    group_title(fig,.024,'a','Pairwise allelic distances','Symmetric log scale')
    group_title(fig,.543,'b','Largest ST11 cluster by ward',f'{len(cluster)} isolates, {cluster_patients} patients')
    ax=fig.add_axes([.118,.275,.358,.535])
    for k,st in enumerate(ST):
        same,diff=grouped[st,'1'],grouped[st,'0']
        jdiff=np.random.default_rng(k).uniform(-.10,.10,len(diff))
        jsame=np.random.default_rng(k+9).uniform(-.07,.07,len(same))
        ax.scatter(np.full(len(diff),k+.18)+jdiff,diff,s=5,alpha=.43,color=COLOUR[st],
                   linewidths=0,zorder=2)
        ax.scatter(np.full(len(same),k-.18)+jsame,same,s=17,facecolor='white',edgecolor=COLOUR[st],
                   linewidths=.7,zorder=3)
    for name in ('top','right'):ax.spines[name].set_visible(False)
    ax.axhline(20,color=GREY,lw=.8,ls=(0,(4,3)),zorder=1)
    ax.set_yscale('symlog',linthresh=20)
    ax.set_ylim(-.5,1940)
    ax.set_yticks([0,10,20,100,1000],labels=['0','10','20','100','1,000'])
    ax.set_xticks(range(3),labels=ST)
    ax.set_xlim(-.58,2.53)
    ax.set_ylabel('cgMLST allelic distance',labelpad=4)
    ax.text(1.0,25,'20 alleles',transform=ax.get_yaxis_transform(),
            ha='right',va='bottom',fontsize=8.5,color=GREY)
    legend=[Line2D([],[],marker='o',ls='',mfc='white',mec=GREY,ms=4,label='same patient'),
            Line2D([],[],marker='o',ls='',mfc=GREY,mec='none',ms=4,label='different patients')]
    ax.legend(handles=legend,loc='lower left',bbox_to_anchor=(-.04,-.34),ncol=2,
              frameon=False,handlelength=.8,handletextpad=.45,columnspacing=1.05,borderaxespad=0)
    ax=fig.add_axes([.670,.275,.265,.535])
    y=np.arange(len(wards))
    ax.barh(y,ward_values,height=.59,color=COLOUR['ST11'])
    ax.set_yticks(y,labels=wards)
    ax.invert_yaxis()
    ax.set_xlim(0,9.35)
    ax.set_xticks([0,2,4,6,8])
    ax.set_xlabel('Isolates',labelpad=4)
    for pos,count in zip(y,ward_values):
        ax.text(count+.14,pos,str(count),ha='left',va='center',fontsize=8.5,color=GREY)
    for name in ('top','right','left'):ax.spines[name].set_visible(False)
    ax.tick_params(axis='y',length=0)
    return pdf_from_figure(fig), counts

def make_mst():
    # Rebuild the MST and independently verify its edge table before composition.
    for script in ('01_make_figure2c_mst.py','02_make_edge_list.py'):
        subprocess.run([sys.executable,str(Path(__file__).with_name(script))],check=True)
    old=fitz.open(OUTPUT/'Figure2c_MST_data_panel.pdf')
    page=old[0]
    counts_before=len(page.get_drawings())
    edges=read_csv(OUTPUT/'Figure2c_MST_edge_list.csv')
    expected=read_csv(INPUT/'Figure2c_MST_edge_list_v1.44.csv')
    assert edges==expected and len(edges)==68
    assert {e['shown_in_figure'] for e in edges}=={'1'}
    assert len({e[c] for e in edges for c in ('isolate_a','isolate_b')})==71

    expected_labels=Counter(e['allelic_distance'] for e in edges if e['drawn_as']=='solid, to scale')
    assert Counter(s['text'].strip() for s in spans(page) if s['text'].strip().isdigit())==expected_labels
    legend=next(s for s in spans(page) if s['text'].startswith('patient contributing more'))
    assert legend['text'].strip().endswith('within a panel)')
    assert legend['bbox'][2]<page.rect.width-3, 'MST legend exceeds the printable width'
    label=plt.figure(figsize=(WIDTH/25.4,LABEL_BAND/25.4))
    label.text(.024,.965,'c',va='top',fontsize=12,fontweight='bold')
    header=pdf_from_figure(label)
    new=fitz.open()
    panel=new.new_page(width=page.rect.width,height=page.rect.height+LABEL_BAND*MM)
    panel.show_pdf_page(fitz.Rect(0,0,panel.rect.width,LABEL_BAND*MM),header,0)
    panel.show_pdf_page(fitz.Rect(0,LABEL_BAND*MM,panel.rect.width,panel.rect.height),old,0)
    original_paths=page.get_drawings()
    new_paths=[d for d in panel.get_drawings() if d['rect'].y1>LABEL_BAND*MM+.01]
    assert len(new_paths)==counts_before
    for prior, next_ in zip(original_paths,new_paths):
        dx,dy=0,LABEL_BAND*MM
        shifted=[x+offset for x,offset in zip(prior['rect'],(dx,dy,dx,dy))]
        assert np.allclose(shifted,list(next_['rect']),rtol=0,atol=.002)
        assert prior['type']==next_['type'] and len(prior['items'])==len(next_['items'])
    return new

def spans(page):
    info=page.get_text('dict',flags=fitz.TEXTFLAGS_DICT & ~fitz.TEXT_PRESERVE_IMAGES)
    return [s for b in info['blocks'] for l in b.get('lines',[]) for s in l['spans'] if s['text'].strip()]

def export(doc, stem):
    doc.save(OUTPUT/(stem+'.pdf'),garbage=4,deflate=True)
    doc[0].get_pixmap(dpi=400,alpha=False).save(OUTPUT/(stem+'.png'))

def main():
    OUTPUT.mkdir(exist_ok=True)
    top,pair_counts=make_top()
    bottom=make_mst()
    doc=fitz.open()
    top_height=top[0].rect.height
    start_mst=top_height+GAP*MM
    page=doc.new_page(width=WIDTH*MM,height=start_mst+bottom[0].rect.height)
    page.show_pdf_page(fitz.Rect(0,0,WIDTH*MM,top_height),top,0)
    page.show_pdf_page(fitz.Rect(0,start_mst,WIDTH*MM,page.rect.height),bottom,0)
    text=spans(page)
    upper=[r for r in text if r['bbox'][1]<top_height]
    lower=[r for r in text if r['bbox'][1]>=start_mst-1.]
    labels={label:[x for x in text if x['text'].strip()==label] for label in 'abc'}
    assert all(len(ls)==1 for ls in labels.values())
    c=labels['c'][0]
    nearest_title=min(x['bbox'][1] for x in lower if x['text'].strip() in ('ST23/K1','ST11','ST37'))
    clearance=nearest_title-c['bbox'][3]
    assert min(r['size'] for r in text)>=8-.005 and clearance>=3
    assert abs(page.rect.width/MM-180)<.01 and abs(page.rect.height/MM-158.3)<.02
    export(doc,'Figure2')
    export(bottom,'Figure2c_MST')
    report={'width_mm':page.rect.width/MM,'height_mm':page.rect.height/MM,
            'upper_min_font_pt':min(r['size'] for r in upper),
            'mst_min_font_pt':min(r['size'] for r in lower),
            'panel_c_font_pt':c['size'],'c_bottom_to_heading_top_pt':clearance,
            'pair_counts':{st:{'same_patient':pair_counts[st,1],'different_patient':pair_counts[st,0]} for st in ST},
            'mst_edges':68,'mst_nodes':71,'tree_geometry':'regenerated from allele matrices and de-identified patient groups'}
    (OUTPUT/'Figure2_QA.json').write_text(json.dumps(report,indent=2)+'\n',encoding='utf-8')
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    main()
