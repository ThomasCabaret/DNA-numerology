"""Une construction après exploration. Comparer les quatre boîtes choisies à toutes les possibilités."""
from temoins import sample,root
from audit import AA, BASE, COD, STANDARD, IDX, DEG, IDENTITY
from perimetre import UNITS
from itertools import product,combinations
import numpy as np
from numba import njit
import json

PAIRS=['TC','TG','TA','AG','AC','CG']
TAGS=list(product(PAIRS,repeat=3))
CUBES=[[i for i,c in enumerate(COD) if all(b in x for b,x in zip(c,t))] for t in TAGS]
RAW=np.stack([np.bincount(IDX[x],minlength=21) for x in CUBES])
W,labels=np.unique(RAW,axis=0,return_inverse=True)
labels=labels.ravel()
masks=[sum(1<<j for j in c) for c in CUBES]
adj=[set(j for j in range(i+1,216) if not m&masks[j] and labels[i]!=labels[j]) for i,m in enumerate(masks)]
# Une entrée par quadruplet de compositions. Clef injective en base 128.
def designs():
    keys=set()
    n=0
    for i,x in enumerate(adj):
        for j in x:
            y=x&adj[j]
            for k in y:
                for l in y&adj[k]:
                    a,b,c,d=sorted(map(int,labels[[i,j,k,l]]))
                    keys.add(((a*128+b)*128+c)*128+d)
                    n+=1
    ok=np.zeros(1<<25,np.uint8)
    for key in keys: ok[key//8]|=1<<(key%8)
    return n,len(keys),ok

EXAMPLE=[TAGS.index(tuple(t.split())) for t in ['TG TG TG','TG AC TC','AG AC AG','CG TG AC']]
@njit
def tally(values,valid):
    result=np.zeros((len(values),3),np.int16)
    last=np.full(1050,-1,np.int32)
    count=np.zeros(1050,np.int16)
    nxt=np.empty(values.shape[1],np.int32)
    for i in range(len(values)):
        for d in range(values.shape[1]):
            v=values[i,d]
            nxt[d]=last[v]
            last[v]=d
            count[v]+=1
            if count[v]>result[i,0]: result[i,0]=count[v]
            if count[v]<4 or (result[i,1] and (v!=228 or result[i,2])): continue
            c=nxt[d]
            while c>=0:
                b=nxt[c]
                while b>=0:
                    a=nxt[b]
                    while a>=0:
                        key=((a*128+b)*128+c)*128+d
                        if valid[key>>3]&(1<<(key%8)):
                            result[i,1]=1
                            if v==228: result[i,2]=1
                        a=nxt[a]
                    b=nxt[b]
                c=nxt[c]
        for j in range(values.shape[1]):
            v=values[i,j]
            last[v]=-1
            count[v]=0
    return result

def stats(res,keep):
    a,z,n=[res[keep,i,:] for i in range(3)]
    def total(x): return int(x.sum())
    mx=np.max(res[keep,:,0],axis=1)
    return dict(n=len(z),fixed_228=total(z[:,3]),fixed_any=total(z[:,4]),
                any_boxes_228=total(z[:,2]),any_boxes_any_value=total(z[:,1]),
                any_boxes_per_unit=[total(v[:,1]) for v in (a,z,n)],
                any_boxes_any_unit=total(res[keep,:,1].max(1)),
                most_equal_hist=np.bincount(mx).tolist(),
                at_least_7=total(mx>=7),both=total(((res[keep,:,0]>=7)&(res[keep,:,1]>0)).any(1)))

if __name__=='__main__':
    nq,unique,valid=designs()
    ex=RAW[EXAMPLE]
    assert len(set.union(*(set(CUBES[i]) for i in EXAMPLE)))==32
    assert (ex@UNITS[1,:21]==228).all()
    diff=ex[1:]-ex[0]
    assert np.linalg.matrix_rank(np.stack([diff[:,i]-diff[:,j] for i,j in combinations(range(20),2) if DEG[i]==DEG[j]]))==3
    data=dict(cubes=216,profiles=len(W),quadruples=nq,distinct=unique,
              example=[dict(bases=TAGS[i],codons=[COD[c] for c in CUBES[i]],
                        acids=''.join(STANDARD[c] for c in CUBES[i]),values=UNITS[1,IDX[CUBES[i]]].tolist()) for i in EXAMPLE])
    print(data,flush=True)
    for key in ['tMS','MS']:
        p,s=sample(key)
        res=np.zeros((len(p),3,5),np.int16)
        for start in range(0,len(p),40000):
            sl=slice(start,start+40000)
            for k,unit in enumerate(UNITS):
                mat=(unit[p[sl]].astype('f')@W.T.astype('f')).astype(np.int16)
                res[sl,k,:3]=tally(mat,valid)
                fixed=mat[:,labels[EXAMPLE]]
                res[sl,k,3]=(fixed==228).all(1)
                res[sl,k,4]=(fixed==fixed[:,0:1]).all(1)
        assert res[0,1,1:].all() and res[0,1,0]==7
        data[key]=dict(strict=stats(res,s),wide=stats(res,slice(None)))
        print(key,data[key],flush=True)
        (root/'boites.json').write_text(json.dumps(data,indent=2),encoding='utf8')
