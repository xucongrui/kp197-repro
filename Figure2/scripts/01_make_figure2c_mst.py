import os, csv, itertools, collections
import numpy as np
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, connected_components

HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC=os.path.join(HERE,'input'); OUT=os.path.join(HERE,'output'); os.makedirs(OUT,exist_ok=True)
# Display-only exclusion. KP-456 differs from every other ST37 isolate at
# 1,698-1,768 of 3,880 called loci; it is kept in every analysis and in Table 2,
# and is left out of the drawing so the rest of ST37 is legible.
DROP={'ST37':set()}
CUT=20; MM=1/25.4
plt.rcParams.update({'font.family':'sans-serif',
 'font.sans-serif':['Liberation Sans','Arial','DejaVu Sans'],
 'pdf.fonttype':42,'ps.fonttype':42,'svg.fonttype':'none','font.size':8})

def load_matrix(st):
    with open(f'{SRC}/{st}_cgMLST95.tsv') as f:
        rd=csv.reader(f,delimiter='\t'); next(rd); d={}
        for row in rd:
            if not row or not row[0].strip(): continue
            d[row[0].strip()]=np.array([int(x) if x.strip() else 0 for x in row[1:]],dtype=np.int32)
    return d
def pd_(A,B):
    m=(A>0)&(B>0); return int(np.sum(A[m]!=B[m]))

GROUP={}
with open(os.path.join(SRC,'patient_groups.csv')) as f:
    for r in csv.DictReader(f): GROUP[r['isolate']]=r['patient_label']
def find(x): return GROUP[x]

PANELS=[('ST23','a','ST23/K1'),('ST11','b','ST11'),('ST37','c','ST37')]
PAT=['#2c6fbb','#d1495b','#7a9e3f','#e8912a','#7b5aa6']; GREY='#b9bdc2'

data={}
for st,_,_ in PANELS:
    mat=load_matrix(st); names=sorted(set(mat)-DROP.get(st,set())); n=len(names)
    idx={m:i for i,m in enumerate(names)}; D=np.zeros((n,n))
    for a,b in itertools.combinations(names,2):
        d=pd_(mat[a],mat[b]); D[idx[a],idx[b]]=D[idx[b],idx[a]]=d
    mst=minimum_spanning_tree(csr_matrix(D)).toarray()
    edges=[(names[i],names[j],int(mst[i,j])) for i,j in zip(*np.nonzero(mst))]
    ncomp,_=connected_components(csr_matrix(np.where((mst>0)&(mst<=CUT),mst,0)),directed=False)
    groups=collections.defaultdict(list)
    for m in names: groups[find(m)].append(m)
    multi=sorted([v for v in groups.values() if len(v)>1],key=lambda v:(-len(v),v[0]))
    fill={m:GREY for m in names}
    for k,v in enumerate(multi):
        for m in v: fill[m]=PAT[k%len(PAT)]
    data[st]=dict(names=names,edges=edges,fill=fill)
    print(st,'n',n,'edges',len(edges),'components at <=20:',ncomp,'patients',len(groups))

SCALE=0.090      # inches per allelic difference, for edges at or below the cutoff
BREAK=0.60       # fixed drawn length for edges above the cutoff
# The minimum spanning tree is acyclic, so every edge can be drawn at its exact
# target length: a radial layout places each subtree in its own angular wedge.
def layout(st):
    d=data[st]
    adj=collections.defaultdict(list)
    for a,b,w in d['edges']:
        L=SCALE*w if w<=CUT else BREAK
        adj[a].append((b,L)); adj[b].append((a,L))
    root=max(adj,key=lambda k:(len(adj[k]),k))
    size={}   # leaf count of each subtree (equal-angle radial layout)
    def count(u,p):
        kids=[v for v,_ in adj[u] if v!=p]
        n=1 if not kids else sum(count(v,u) for v in kids)
        size[u]=n; return n
    count(root,None)
    pos={root:(0.0,0.0)}
    def place(u,p,a0,a1):
        kids=[(v,L) for v,L in adj[u] if v!=p]
        if not kids: return
        tot=sum(size[v] for v,_ in kids)
        span=a1-a0; cur=a0
        for v,L in sorted(kids,key=lambda t:-size[t[0]]):
            w=span*size[v]/tot
            th=cur+w/2
            pos[v]=(pos[u][0]+L*np.cos(th), pos[u][1]+L*np.sin(th))
            # a child keeps its own wedge, narrowed so siblings do not collide
            place(v,u,th-w/2,th+w/2)
            cur+=w
    place(root,None,0.0,2*np.pi)
    # Relax: push nodes apart, then project every edge back to its exact length.
    # The tree is acyclic, so the projection converges and lengths stay exact.
    names=list(pos); ix={m:i for i,m in enumerate(names)}
    P=np.array([pos[m] for m in names],dtype=float)
    E=[(ix[a],ix[b],(SCALE*w if w<=CUT else BREAK)) for a,b,w in d['edges']]
    MIND=0.175
    rng=np.random.default_rng(20261128)

    for it in range(0):
        diff=P[:,None,:]-P[None,:,:]
        dist=np.hypot(diff[:,:,0],diff[:,:,1]); np.fill_diagonal(dist,np.inf)
        bad=np.argwhere(dist<MIND)
        for i,j in bad:
            if i>=j: continue
            v=P[i]-P[j]; dd=float(np.hypot(*v)) or 1e-9
            u=v/dd*(MIND-dd)*0.5
            P[i]+=u; P[j]-=u
        for _ in range(2):
            for i,j,L in E:
                v=P[i]-P[j]; dd=float(np.hypot(*v)) or 1e-9
                c=(dd-L)/dd*0.5
                P[i]-=v*c; P[j]+=v*c
    err=max(abs(float(np.hypot(*(P[i]-P[j])))-L) for i,j,L in E)
    print('   %s max edge-length error %.2e in'%(st,err))
    return {m:tuple(P[ix[m]]) for m in names}
POS={st:layout(st) for st,_,_ in PANELS}
# verify that drawn lengths equal their targets
for st,_,_ in PANELS:
    P=POS[st]
    for a,b,w in data[st]['edges']:
        tgt=SCALE*w if w<=CUT else BREAK
        got=float(np.hypot(P[a][0]-P[b][0],P[a][1]-P[b][1]))
        assert abs(got-tgt)<2e-4,(st,a,b,w,tgt,got)
print('edge lengths exact in all panels')

FIGW,FIGH=180*MM,68*MM
fig=plt.figure(figsize=(FIGW,FIGH))
axes=[fig.add_axes([0.008+i*0.331,0.150,0.323,0.790]) for i in range(3)]

for ax,(st,lab,title) in zip(axes,PANELS):
    d=data[st]; pos=POS[st]
    xs=[p[0] for p in pos.values()]; ys=[p[1] for p in pos.values()]
    cx,cy=(min(xs)+max(xs))/2,(min(ys)+max(ys))/2
    pos={k:(v[0]-cx,v[1]-cy) for k,v in pos.items()}
    for a,b,w in d['edges']:
        x1,y1=pos[a]; x2,y2=pos[b]
        if w<=CUT:
            ax.plot([x1,x2],[y1,y2],color='#3f4448',lw=1.0,zorder=2,solid_capstyle='round')
        else:
            ax.plot([x1,x2],[y1,y2],color='#ccd1d5',lw=0.7,ls=(0,(1.5,1.9)),zorder=1)
            mx,my=(x1+x2)/2,(y1+y2)/2; dx,dy=x2-x1,y2-y1
            L=(dx*dx+dy*dy)**0.5 or 1; px,py=-dy/L,dx/L; s=0.040
            ax.plot([mx-px*s,mx+px*s],[my-py*s,my+py*s],color='white',lw=2.4,zorder=1.5)
            ax.plot([mx-px*s,mx+px*s],[my-py*s,my+py*s],color='#aab0b6',lw=0.7,zorder=1.6)
    # label positions for within-cutoff edges, then a short declutter pass
    labs=[]
    for a,b,w in d['edges']:
        if w>CUT: continue
        x1,y1=pos[a]; x2,y2=pos[b]
        mx,my=(x1+x2)/2,(y1+y2)/2; dx,dy=x2-x1,y2-y1
        L=(dx*dx+dy*dy)**0.5 or 1; px,py=-dy/L,dx/L; o=0.060
        labs.append([mx+px*o,my+py*o,str(w),mx,my,px,py])
    nodes=np.array(list(pos.values()))
    # clearance radii are sizes on the printed page, so convert inches -> data units
    ax.set_aspect('equal',adjustable='datalim'); ax.margins(0.11)
    ax.relim(); ax.autoscale_view(); fig.canvas.draw()
    _x0,_x1=ax.get_xlim()
    F=(_x1-_x0)/(ax.get_window_extent().width/fig.dpi)   # data units per inch
    for l in labs:                       # start each label one clear box off its edge
        l[0]=l[3]+l[5]*0.095*F; l[1]=l[4]+l[6]*0.095*F
    # A label is a box, not a point: clear each node by an ellipse sized on the
    # rendered text, so the white label background never lands on a marker.
    AX,AY,RL,STEP,TETHER=0.094*F,0.070*F,0.125*F,0.60,0.60*F
    for _ in range(1500):
        P=np.array([[l[0],l[1]] for l in labs])
        if len(P)>1:
            for i in range(len(P)):
                for j in range(i+1,len(P)):
                    v=P[i]-P[j]; dd=float(np.hypot(*v))
                    if dd<RL:
                        u=v/(dd or 1e-9)*(RL-dd)*STEP
                        labs[i][0]+=u[0]; labs[i][1]+=u[1]
                        labs[j][0]-=u[0]; labs[j][1]-=u[1]
        for l in labs:
            ax_=AX+0.022*F*(len(l[2])-1)        # wider box for two-digit labels
            v=np.array([l[0],l[1]])-nodes
            r=np.hypot(v[:,0]/ax_,v[:,1]/AY)     # <1 means the node sits under the box
            for k in np.nonzero(r<1.0)[0]:
                rk=r[k] or 1e-9
                l[0]+=v[k,0]*(1.0-rk)/rk*STEP
                l[1]+=v[k,1]*(1.0-rk)/rk*STEP
            tv=np.array([l[3],l[4]])-np.array([l[0],l[1]]); tn=float(np.hypot(*tv))
            if tn>TETHER:
                l[0]+=tv[0]*(tn-TETHER)/tn; l[1]+=tv[1]*(tn-TETHER)/tn
    for lx,ly,txt,mx,my,_px,_py in labs:
        if (lx-mx)**2+(ly-my)**2 > (0.055*F)**2:
            ax.plot([mx,lx],[my,ly],color='#9aa0a6',lw=0.4,zorder=5.5)
        ax.annotate(txt,(lx,ly),fontsize=8,color='#23282c',ha='center',va='center',
                    zorder=6,bbox=dict(boxstyle='round,pad=0.08',fc='white',ec='none',alpha=0.92))
    for m,(x,y) in pos.items():
        ax.plot([x],[y],'o',ms=5.0,mfc=d['fill'][m],mec='#2b2f33',mew=0.5,zorder=5)
    ax.set_aspect('equal',adjustable='datalim'); ax.axis('off'); ax.margins(0.11)
    if lab=='a':
        ax.text(0.048,1.015,title,transform=ax.transAxes,fontsize=9,fontweight='bold',va='bottom')
    else:
        ax.text(0.0,1.015,title,transform=ax.transAxes,fontsize=9,fontweight='bold',va='bottom')


ax=axes[0]
x0,x1b=ax.get_xlim(); y0,y1b=ax.get_ylim()
ax.set_ylim(y0-0.16*(y1b-y0),y1b)
x0,x1b=ax.get_xlim(); y0,y1b=ax.get_ylim()
per=SCALE*((x1b-x0)/(ax.get_window_extent().width/fig.dpi))
bx,by=x0+0.04*(x1b-x0), y0+0.03*(y1b-y0)
ax.plot([bx,bx+10*per],[by,by],color='#23282c',lw=1.1,solid_capstyle='butt')
for e in (bx,bx+10*per): ax.plot([e,e],[by-0.013*(y1b-y0),by+0.013*(y1b-y0)],color='#23282c',lw=1.1)
ax.text(bx+5*per,by+0.025*(y1b-y0),'10 alleles',fontsize=8,ha='center',va='bottom')

leg=[Line2D([],[],color='#3f4448',lw=1.0,label='≤ 20 allelic differences, drawn to scale'),
     Line2D([],[],color='#aab0b6',lw=0.7,ls=(0,(1.5,1.9)),label='> 20 allelic differences, length not to scale'),
     Line2D([],[],marker='o',ls='',mfc=PAT[0],mec='#2b2f33',mew=0.5,ms=5.0,
            label='patient contributing more than one isolate (one fill per patient, within a panel)'),
     Line2D([],[],marker='o',ls='',mfc=GREY,mec='#2b2f33',mew=0.5,ms=5.0,
            label='patient contributing a single isolate')]
fig.legend(handles=leg,loc='lower center',ncol=2,frameon=False,fontsize=8,
           handlelength=2.0,handletextpad=0.6,columnspacing=2.2,bbox_to_anchor=(0.5,-0.015))
fig.savefig(f'{OUT}/Figure2c_MST_data_panel.pdf'); fig.savefig(f'{OUT}/Figure2c_MST_data_panel.png',dpi=400)
print('saved')
