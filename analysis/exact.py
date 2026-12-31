"""Dénombrement exact par classes de dégénérescence, sans parcourir le produit cartésien."""
from itertools import permutations, product, combinations
import json
from pathlib import Path
import numpy as np
from audit import AA, DEG, MASS, PACK_W, S, T, MAT, TARGET, SUBSETS, IDENTITY, IDX

def factors():
    # Deux facteurs indépendants. Les positions inactives contribuent zéro.
    nine = np.where(DEG[:-1]==2)[0]
    rest = [np.where(DEG[:-1]==d)[0] for d in (1,3,4,6)]
    l = np.zeros((362880,len(AA)),np.int8)
    l[:,nine] = list(permutations(nine))
    r = np.zeros((1440,len(AA)),np.int8)
    r[:,np.concatenate(rest)] = [sum(t,()) for t in product(*(permutations(g) for g in rest))]
    r[:,-1]=20
    assert np.array_equal(l[0]+r[0],IDENTITY)
    left,right = MASS[l],MASS[r]
    left[:,DEG!=2]=0
    right[:,nine]=0
    return l,r,left,right

def key(a):
    # Codage injectif pour 1 à 4 sommes signées de valeur absolue < 16384.
    assert a.shape[1]<=4 and abs(a).max()<16384
    return (a.astype(np.int64) @ (32768**np.arange(a.shape[1],dtype=np.int64)))

def join(x,y,goal):
    a=key(x)
    b=key(np.asarray(goal)-y)
    order=a.argsort()
    lower=np.searchsorted(a[order],b)
    upper=np.searchsorted(a[order],b,side='right')
    return order,lower,upper

def exact():
    l,r,x,y=factors()
    def solve(weights,goal,detail=False):
        order,lo,hi=join(x@weights.T,y@weights.T,goal)
        if not detail: return int((hi-lo).sum())
        return (l[order[i:k]]+r[j] for j,(i,k) in enumerate(zip(lo,hi)) if k>i)
    w=np.stack([S[0]-T[0],S[1]-T[1],S[4],S[5]-T[5]])
    target=[0,0,814,0]
    fixed7=solve(w,target)
    codes=[''.join(AA[i] for i in p[IDX]) for part in solve(w,target,True) for p in part[:5]][:5]
    assert fixed7>=1
    triple=MAT[TARGET]@PACK_W
    answer=dict(universe=len(l)*len(r),fixed7=fixed7,examples7=codes,
                fixed7_marginals=[solve(w[i:i+1],target[i:i+1]) for i in range(4)],
                fixed_333x3=solve(triple,[333]*3),
                fixed_333x3_999=solve(np.vstack([triple,S[1]]),[333,333,333,999]))
    # Variante conservant la structure. Choix de la paire de bases et de
    # la position isolée commune (2 dans la figure 5b). Variante libre : 3 paires disjointes.
    pair_list=SUBSETS[:66]
    templates=[]
    for b,c in combinations(range(4),2):
        for i in range(3):
            sets=[tuple(3*t+j for j in range(3) if j!=i) for t in (b,c)]+[(3*b+i,3*c+i)]
            templates.append([pair_list.index(s) for s in sets])
    assert TARGET in templates
    pair_weights=MAT[:66]@PACK_W
    def matches(ids):
        # Une seule occurrence par code, même s'il réussit plusieurs découpages.
        for trio in combinations(ids,3):
            if len(set(sum([pair_list[j] for j in trio],())))==6:
                return list(trio)
        return []
    total=PACK_W.sum(0,keepdims=True)
    stats=dict(total1998=0,fig5b=0,structured=0,flexible=0)
    records=[]
    for p in solve(total,[1998],True):
        good=(MASS[p]@pair_weights.T)==333
        stats['total1998']+=len(p)
        keep=good.sum(1)>=3
        good=good[keep]
        if not len(good): continue
        stats['fig5b']+=int(good[:,TARGET].all(1).sum())
        stats['structured']+=int(good[:,templates].all(2).any(1).sum())
        for perm,row in zip(p[keep],good):
            ids=TARGET if row[TARGET].all() else matches(np.flatnonzero(row))
            if ids:
                stats['flexible']+=1
                records.append([''.join(AA[i] for i in perm[:-1]),*[int(j) for j in ids]])
    assert stats['fig5b']==answer['fixed_333x3_999']
    assert 0<stats['fig5b']<=stats['structured']<=stats['flexible']
    assert len(set(row[0] for row in records))==len(records)
    stats['distinct_mass_maps']=len({row[0].replace('Q','K') for row in records})
    stats['distinct_groupings_shown']=len({tuple(sorted(row[1:])) for row in records})
    return {**answer,**stats}, records

if __name__=='__main__':
    data,records=exact()
    print(data)
    Path('output').mkdir(exist_ok=True)
    Path('output/exact.json').write_text(json.dumps(data,indent=2),encoding='utf8')
    Path('output/temoins.json').write_text(json.dumps(records,separators=(',',':')),encoding='utf8')
