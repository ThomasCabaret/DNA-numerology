"""Symétrie combinatoire des 13 860 découpages et rareté du meilleur par code."""
from temoins import sample, root
from perimetre import UNITS, AA
from audit import IDX, PACK_W, TARGET, SUBSETS, MAT, IDENTITY
from itertools import permutations, combinations
import numpy as np
from collections import Counter
import json

PAIRS=SUBSETS[:66]
def scores():
    # Table du nombre de symétries qui conservent les trois paires, à l'ordre près.
    masks=np.array([sum(1<<j for j in pair) for pair in PAIRS])
    triples=np.array(list(combinations(range(66),3)))
    a,b,c=masks[triples].T
    triples=triples[((a&b)|(b&c)|(a&c))==0]
    assert len(triples)==13860
    stab=np.zeros(len(triples),int)
    for bases in permutations(range(4)):
        for pos in permutations(range(3)):
            relabel=[3*bases[j//3]+pos[j%3] for j in range(12)]
            perm=np.array([PAIRS.index(tuple(sorted([relabel[a],relabel[b]]))) for a,b in PAIRS])
            stab+=(np.sort(perm[triples],axis=1)==triples).all(1)
    table=np.zeros((66,66,66),np.uint8)
    for perm in permutations(range(3)):
        table[tuple(triples[:,perm].T)]=stab
    return table,triples,stab

TABLE,TRIPLES,STAB=scores()
REF=int(TABLE[tuple(TARGET)])
def best(parts):
    # Chaque groupe de 6 doit valoir exactement le sixième du total des 36.
    n=len(parts)
    final=np.zeros(n,np.uint8)
    ids=np.flatnonzero(parts.sum(1)%6==0)
    active=parts[ids]
    good=active[:,np.array(PAIRS)[:,0]]+active[:,np.array(PAIRS)[:,1]]==active.sum(1)[:,None]//6
    witnesses={}
    for i in np.flatnonzero(good.sum(1)>=3):
        which=np.flatnonzero(good[i])
        for a,b,c in combinations(which,3):
            s=TABLE[a,b,c]
            j=int(ids[i])
            if s>final[j]:
                final[j]=s
                witnesses[j]=[int(a),int(b),int(c)]
    return final,witnesses

def distribution(p,strict):
    # Deux définitions de « paquet », trois grandeurs. Même grandeur pour toute la figure.
    from audit import COD,counts
    singleton=np.stack([counts(c for c in COD if len(set(c))==2 and c[i]==b and c.count(b)==1)
                       for b in 'TCAG' for i in range(3)])
    assert np.array_equal(singleton.sum(0),PACK_W.sum(0))
    n=len(p)
    result={name:np.zeros(n,np.uint8) for name in ['exact333','any_value','any_unit','either_packet']}
    examples={}
    real=[]
    for start in range(0,n,50000):
        group=p[start:start+50000]
        sl=slice(start,start+len(group))
        for u,unit in enumerate(UNITS):
            values=unit[group]
            for k,weights in enumerate([PACK_W,singleton]):
                parts=values@weights.T
                sym,ids=best(parts)
                if k==0 and u==0:
                    result['exact333'][sl]=sym*(parts.sum(1)==1998)
                    result['any_value'][sl]=sym
                if k==0: result['any_unit'][sl]=np.maximum(sym,result['any_unit'][sl])
                result['either_packet'][sl]=np.maximum(sym,result['either_packet'][sl])
                for i,t in ids.items():
                    v=int(parts[i].sum()//6)
                    item=dict(code=''.join(AA[z] for z in group[i,IDX]),value=v,
                              unit=['A','Z','N'][u],singleton=bool(k),pairs=t,packets=parts[i].tolist(),
                              strict=bool(strict[start+i]),sym=int(sym[i]))
                    if i+start==0: real.append(item)
                    else: examples.setdefault(str(sym[i])+'_'+str(int(strict[start+i]))+'_'+str(u),item)
    def summary(keep):
        return {k:{'distribution':dict(sorted(Counter(a[keep].tolist()).items())),
                'at_least_real':int((a[keep]>=REF).sum()),'above_real':int((a[keep]>REF).sum()),
                'any':int((a[keep]>0).sum())} for k,a in result.items()}
    return dict(real=real,strict=summary(strict),wide=summary(slice(None)),examples=examples),result

if __name__=='__main__':
    out=dict(templates=dict(Counter(STAB.tolist())),reference=REF)
    print(out,flush=True)
    records=json.loads((root/'temoins.json').read_text())
    p=np.array([[AA.index(x) for x in t[0]+'*'] for t in records])
    allscore,_=best(UNITS[0,p]@PACK_W.T)
    assert min(allscore)>0
    out['all_hits_333']=dict(sorted(Counter(allscore.tolist()).items()))
    print(out['all_hits_333'],flush=True)
    for key in ['tMS','MS']:
        p,s=sample(key)
        out[key],results=distribution(p,s)
        assert results['exact333'][0]==REF
        assert np.all(results['either_packet']>=results['any_unit'])
        assert out[key]['wide']['exact333']['any']=={'tMS':857,'MS':925}[key]
        np.savez_compressed(root/(key+'_sym.npz'),**results)
        print(key,out[key]['wide'],out[key]['strict'],flush=True)
        (root/'elegance.json').write_text(json.dumps(out,indent=2),encoding='utf8')
