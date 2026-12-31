"""Catalogue construit par permutations et bipartitions binaires sans imposer les cibles."""
from moteur import grammar, M
from perimetre import UNITS
from audit import IDENTITY, COD, DEG, counts,AA,IDX
from temoins import root, sample
from bilan_graphique import calibrated
from itertools import combinations
from numba import njit
import numpy as np
import json,time

def catalog():
    m,_,_=grammar(False)
    rows=list(m)
    cuts=[len(m)]
    def normal(row):
        return min(tuple(row),tuple(-row))
    known=set(map(normal,rows))
    templates=[]
    for repeated in (False,True):
        group=[c for c in COD if (len(set(c))==2)==repeated]
        orbits=sorted({tuple(sorted({c[i:]+c[:i] for i in range(3)})) for c in group})
        pairs=0
        for subset in combinations(orbits,len(orbits)//2):
            if subset[0]!=orbits[0]: continue
            half=[c for orbit in subset for c in orbit]
            if 2*len(half)!=len(group):continue
            pairs+=1
            w=np.r_[2*counts(half)-counts(group),0]
            w[20]=0
            if normal(w) in known: continue
            if not any(w[a]!=w[b] for a,b in combinations(range(20),2) if DEG[a]==DEG[b]):continue
            known.add(normal(w))
            templates.append(half)
            rows.append(w)
        assert pairs==(462 if repeated else 210)
        cuts.append(len(rows))
    assert set(map(normal,M))<=known
    return np.array(rows,dtype=np.int32),cuts,templates

W,CUTS,TEMPLATES=catalog()
# Sur le sous-espace des permutations, déduire une coordonnée par classe.
jks=[(j,int(np.flatnonzero(DEG[:20]==DEG[j])[0])) for j in range(20)]
D=np.column_stack([W[:,j]-W[:,k] for j,k in jks if j!=k]).astype(float)
assert D.shape[1]==15 and np.all(D.any(1))

@njit
def reduce_rows(mask,d,cuts):
    out=np.zeros((len(mask),len(cuts)),np.uint8)
    base=np.empty((15,15),np.float64)
    piv=np.empty(15,np.int64)
    v=np.empty(15,np.float64)
    for i in range(len(mask)):
        rank=0
        lo=0
        for level in range(len(cuts)):
            for j in range(lo,cuts[level]):
                if not mask[i,j] or rank==15:continue
                for c in range(15):v[c]=d[j,c]
                for r in range(rank):
                    coeff=v[piv[r]]
                    for c in range(15):v[c]-=coeff*base[r,c]
                p=0
                for c in range(1,15):
                    if abs(v[c])>abs(v[p]):p=c
                if abs(v[p])>1e-8:
                    for c in range(15):base[rank,c]=v[c]/v[p]
                    piv[rank]=p
                    rank+=1
            lo=cuts[level]
            out[i,level]=rank
    return out

RIGHT=np.ascontiguousarray(W[:,:21].T,dtype=np.float32)
assert np.max(np.abs(W).sum(1))*130<2**24
def hit(p,u):
    return (u[p].astype('f')@RIGHT)==-u[-1]*W[:,21]
def scan(p):
    return np.stack([reduce_rows(hit(p,u),D,np.array(CUTS)) for u in UNITS],axis=1)
def sums(scores,g,keep):
    out=[]
    gr=g[keep].max(axis=1)
    for i,cut in enumerate(CUTS):
        a=scores[keep,:,i].max(1)
        rank,_=calibrated(a,gr)
        out.append(dict(n=len(a),rules=cut,hist=np.bincount(a).tolist(),real=int(a[0]),
                         arithmetic=int((a>=a[0]).sum()),joint=int(((a>=a[0])&(gr>=gr[0])).sum()),
                         calibrated=int(rank[0]),same_historical=int(((a>=4)&(gr>=208)).sum())))
    return out

if __name__=='__main__':
    out=dict(cuts=CUTS,standard=scan(IDENTITY[None,:])[0].tolist(),
             hits=[np.flatnonzero(hit(IDENTITY[None,:],u)[0]).tolist() for u in UNITS])
    print(out,flush=True)
    for key in ['tMS','MS']:
        p,s=sample(key)
        g=np.load(root/(key+'_grille.npy'),mmap_mode='r')
        scores=np.empty((len(p),3,3),np.uint8)
        start=time.monotonic()
        for i in range(0,len(p),8192):
            sl=slice(i,i+8192)
            scores[sl]=scan(p[sl])
            if i%1048576==0:print(key,i,time.monotonic()-start,flush=True)
        assert np.all(scores[:,:,-1]>=np.load(root/(key+'_rang.npz'))['scores'][:,:,-1])
        out[key]=dict(strict=sums(scores,g,s),wide=sums(scores,g,slice(None)))
        print(key,out[key],flush=True)
        np.savez_compressed(root/(key+'_cycles.npz'),scores=scores)
        (root/'cycles.json').write_text(json.dumps(out,indent=2),encoding='utf8')
