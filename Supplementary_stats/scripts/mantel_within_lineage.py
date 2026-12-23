"""Supplementary Table S4 - within-lineage Mantel-type permutation tests relating core-gene
allelic distance to the difference in candidate mobile genetic feature count.
Three analyses: patient-first (primary), between-patient pairs and all pairs.
Each analysis starts a fresh generator seeded with 20261127, as in the runs
that produced the table."""
import csv, os, numpy as np, pandas as pd
from scipy.stats import spearmanr

HERE=os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
IN=os.path.join(HERE,'input'); OUT=os.path.join(HERE,'output'); os.makedirs(OUT,exist_ok=True)
SEED=20261127; NPERM=9999

tot={}
for cls in ['ICE','Other_iMGE','Prophage','Replicon']:
    for r in csv.DictReader(open(os.path.join(IN,cls+'.csv'))):
        k=(r.get('Strain') or r.get('﻿Strain')).strip(); tot[k]=tot.get(k,0)+float(r['Count'])
st=pd.read_csv(os.path.join(IN,'markers_scores_per_isolate.csv'))[['isolate','ST','patient_first_isolate']]
st['total']=st['isolate'].map(tot)
d=pd.read_csv(os.path.join(IN,'cgmlst_pairwise_distances.csv'))

def run(name,pair_filter,iso_filter):
    rng=np.random.default_rng(SEED); out=[]
    for L in ['ST23','ST11','ST37']:
        sl=st[st.ST==L]
        if iso_filter is not None: sl=sl[iso_filter(sl)]
        cnt={r.isolate:r.total for r in sl.itertuples()}
        sub=d[d.ST==L]
        if pair_filter is not None: sub=sub[pair_filter(sub)]
        sub=sub[sub.isolate_a.isin(cnt)&sub.isolate_b.isin(cnt)]
        labs=sorted(cnt); ix={l:i for i,l in enumerate(labs)}; m=len(labs)
        D=np.full((m,m),np.nan)
        for r in sub.itertuples():
            D[ix[r.isolate_a],ix[r.isolate_b]]=r.allelic_distance
            D[ix[r.isolate_b],ix[r.isolate_a]]=r.allelic_distance
        v=np.array([cnt[l] for l in labs]); G=np.abs(v[:,None]-v[None,:])
        iu=np.triu_indices(m,1); ok=~np.isnan(D[iu])
        x=D[iu][ok]; y=G[iu][ok]
        rho=spearmanr(x,y).statistic
        perm=np.empty(NPERM)
        for i in range(NPERM):
            p=rng.permutation(m)
            perm[i]=spearmanr(x,np.abs(v[p][:,None]-v[p][None,:])[iu][ok]).statistic
        pv=(1+np.sum(np.abs(perm)>=abs(rho)))/(NPERM+1)       # add-one correction
        out.append([name,L,m,len(x),rho,pv])
    ps=[o[5] for o in out]; order=np.argsort(ps); q=np.empty(3); prev=1.0
    for i in range(2,-1,-1):                                   # BH across the three lineages
        prev=min(prev, ps[order[i]]*3/(i+1)); q[order[i]]=prev
    for o,qq in zip(out,q): o.append(qq)
    return out

rows=[]
rows+=run('Patient-first (primary)',      lambda s: ~s.same_patient.astype(bool), lambda s: s.patient_first_isolate==1)
rows+=run('Between patients (sensitivity)',lambda s: ~s.same_patient.astype(bool), None)
rows+=run('All isolate pairs (sensitivity)',None,                                  None)

p=os.path.join(OUT,'Table_S4_MGE_allelic_distance_three_sets.csv')
with open(p,'w',newline='') as f:
    w=csv.writer(f)
    w.writerow(['analysis','lineage','n_isolates_or_patients','n_pairs','spearman_rho','P_permutation_9999','q_BH3'])
    for a,L,m,n,rho,pv,qq in rows:
        w.writerow([a,L,m,n,f'{rho:.4f}',f'{pv:.4f}',f'{qq:.5f}'])
        print(f'{a:30s} {L:5s} n={m:3d} pairs={n:4d} rho={rho:.4f} P={pv:.4f} q={qq:.5f}')
print('wrote',p)
