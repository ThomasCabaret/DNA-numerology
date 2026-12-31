"""Sensibilité des dénombrements exacts à deux coûts de changement de polarité."""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'
from itertools import combinations
import json
from pathlib import Path
import numpy as np
from audit import AA, STANDARD, IDX, COD, DEG, TARGET, IDENTITY, balances, MASS, PACK_W, MAT, inspect_row
from exact import factors

# Geyer & Madany Mamlouk (2018), doi:10.7717/peerj.4825, tables 1 et 2.
# Polar requirement et poids multipliés chacun par 10.
PR = np.array([79,70,75,66,56,66,48,49,49,100,130,86,101,125,53,84,50,91,54,52,0],np.int64)
assert AA=='GASPVTCILNDQKEMHFRYW*'

def neighbors(weighted):
    for i,j in combinations(range(64),2):
        if 20 in (IDX[i], IDX[j]): continue
        diff=[k for k in range(3) if COD[i][k]!=COD[j][k]]
        if len(diff)!=1: continue
        pos=diff[0]
        transition={COD[i][pos],COD[j][pos]} in ({'A','G'},{'C','T'})
        w=((10,5,10) if transition else (5,1,10))[pos] if weighted else 10
        yield IDX[i],IDX[j],w

def matrix(edges):
    m=np.zeros((21,21),dtype=np.int64)
    for i,j,w in edges:
        m[i,i]+=w
        m[j,j]+=w
        m[i,j]-=w
        m[j,i]-=w
    return m

def direct(p,edges):
    v=PR[p]
    return int(sum(w*(v[i]-v[j])**2 for i,j,w in edges))

def costs(p,m):
    v=PR[p]
    return ((v@m)*v).sum(axis=1)

def distribution(l,r,m,edges,*,max_cost=None):
    # Somme quadratique sur les deux facteurs et terme croisé. Produits en
    # double précision d'entiers petits, sans arrondi des coûts.
    x=PR[l]*(DEG==2)
    y=PR[r]*(DEG!=2)
    u=((x@m)*x).sum(axis=1)
    v=((y@m)*y).sum(axis=1)
    cross=(2*m@y.T)[DEG==2].astype(float)
    hist=np.zeros(1+sum(w for _,_,w in edges)*82**2,dtype=np.int64)
    selected=[]
    standard=direct(IDENTITY,edges)
    for start in range(0,len(l),2048):
        s=slice(start,start+2048)
        block=x[s][:,DEG==2].astype(float)@cross
        block+=u[s,None]
        block+=v
        for i,j in ((0,0),(-1,-1)):
            assert block[i,j]==direct(l[s][i]+r[j],edges)
        z=block.astype(np.int32)
        assert np.array_equal(block,z)
        i,j=np.where(z<=(standard if max_cost is None else max_cost))
        if len(i): selected.append(l[s][i]+r[j])
        # Indexation des coûts exacts par unités de 0,001 avant normalisation.
        counts=np.bincount(z.ravel())
        hist[:len(counts)]+=counts
    assert hist.sum()==len(l)*len(r)
    nz=np.flatnonzero(hist)
    return nz,hist[nz],np.concatenate(selected)

def verify_selected(p,edges):
    # Recalcul élémentaire pour tous les codes retenus. Aucun produit matriciel.
    ref=direct(IDENTITY,edges)
    v=PR[p]
    assert (sum(w*(v[:,i]-v[:,j])**2 for i,j,w in edges)<=ref).all()
    a,b=balances(p)
    seven=(a==b).all(axis=1)
    packets=MASS[p]@PACK_W.T
    pair_sums=packets@MAT[:66].T
    fixed=(pair_sums[:,TARGET]==333).all(axis=1)&(packets.sum(axis=1)==1998)
    flexible=np.zeros(len(p),bool)
    triple=np.zeros(len(p),bool)
    for i,arr in enumerate(pair_sums):
        hits=inspect_row(np.flatnonzero((arr>0)&(arr<=999)&(arr%111==0)),arr,int(packets[i].sum()))
        triple[i]='triple6' in hits
        flexible[i]=triple[i] and packets[i].sum()==1998 and 'complet' in hits
    return dict(n=len(p),seven=int(seven.sum()),fixed=int(fixed.sum()),flexible=int(flexible.sum())),dict(
        any_triple_6=int(triple.sum()),seven_and_fixed=int((seven&fixed).sum()),
        examples=[''.join(AA[i] for i in perm[IDX]) for perm in p[flexible][:10]])

def compare(l,r,seven,records,strict,weighted):
    edges=list(neighbors(weighted))
    assert len(edges)==263
    m=matrix(edges)
    cost0=direct(IDENTITY,edges)
    assert cost0==PR@m@PR
    unit=100*sum(w for _,_,w in edges)
    values,freq,selected=distribution(l,r,m,edges)
    mean=np.average(values,weights=freq)
    sd=np.sqrt(np.average((values-mean)**2,weights=freq))
    s7=costs(seven,m)
    s5=costs(records,m)
    assert s7[0]==s5[0]==cost0
    out=dict(standard=cost0/unit,mean=float(mean)/unit,sd=float(sd)/unit,
             seven_costs=(s7/unit).tolist(),unit=unit)
    for key,limit in [('standard_max',cost0),('plus_sd',cost0+sd),('all',values.max())]:
        where=s5<=limit
        out[key]=dict(n=int(freq[values<=limit].sum()),seven=int((s7<=limit).sum()),
            fixed=int((where&strict).sum()),flexible=int(where.sum()))
    check,out['strict_audit']=verify_selected(selected,edges)
    assert check==out['standard_max']
    return out

if __name__=='__main__':
    root=Path('output')
    d=json.loads((root/'exact.json').read_text())
    rows=json.loads((root/'temoins.json').read_text())
    seven=np.array([[AA.index(code[STANDARD.index(a)]) for a in AA] for code in d['examples7']])
    records=np.array([[AA.index(a) for a in row[0]+'*'] for row in rows])
    strict=np.array([row[1:]==TARGET for row in rows])
    assert strict.sum()==288 and len(records)==16432
    assert np.array_equal(*balances(seven))
    l,r,_,_=factors()
    out={}
    for weighted,key in [(False,'MS'),(True,'tMS')]:
        out[key]=compare(l,r,seven,records,strict,weighted)
        print(key,out[key],flush=True)
    (root/'robustesse.json').write_text(json.dumps(out,indent=2),encoding='utf8')
