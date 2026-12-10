"""Edge table behind Figure 2b. Reads the same inputs as the figure script."""
import os, csv, itertools, numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import minimum_spanning_tree, connected_components

HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
SRC=os.path.join(HERE,'input'); OUT=os.path.join(HERE,'output'); os.makedirs(OUT,exist_ok=True)
CUT=20
DROP={'ST37':set()}

GROUP={}
with open(os.path.join(SRC,'patient_groups.csv')) as f:
    for r in csv.DictReader(f): GROUP[r['isolate']]=r['patient_label']

def load(st):
    with open(os.path.join(SRC,f'{st}_cgMLST95.tsv')) as f:
        rd=csv.reader(f,delimiter='\t'); next(rd); d={}
        for r in rd:
            if r and r[0].strip():
                d[r[0].strip()]=np.array([int(x) if x.strip() else 0 for x in r[1:]],dtype=np.int32)
    return d

rows=[]
for st in ['ST11','ST23','ST37']:
    mat=load(st); names=sorted(mat); ix={m:i for i,m in enumerate(names)}
    D=np.zeros((len(names),)*2)
    for a,b in itertools.combinations(names,2):
        m=(mat[a]>0)&(mat[b]>0); d=int(np.sum(mat[a][m]!=mat[b][m]))
        D[ix[a],ix[b]]=D[ix[b],ix[a]]=d
    mst=minimum_spanning_tree(csr_matrix(D)).toarray()
    _,lab=connected_components(csr_matrix(np.where((mst>0)&(mst<=CUT),mst,0)),directed=False)
    drop=DROP.get(st,set())
    for i,j in zip(*np.nonzero(mst)):
        a,b=names[i],names[j]; w=int(mst[i,j])
        rows.append(dict(lineage=st,isolate_a=a,isolate_b=b,allelic_distance=w,
                         drawn_as='solid, to scale' if w<=CUT else 'dashed, fixed length',
                         patient_a=GROUP[a],patient_b=GROUP[b],
                         same_patient=int(GROUP[a]==GROUP[b]),
                         cluster_at_20=f'{st}_C{lab[i]+1:02d}',
                         shown_in_figure=int(a not in drop and b not in drop)))
p=os.path.join(OUT,'Figure2c_MST_edge_list.csv')
with open(p,'w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
print('wrote',p,len(rows),'edges;',sum(1 for r in rows if not r['shown_in_figure']),'not shown')
