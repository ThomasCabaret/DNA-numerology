"""Audit du périmètre de recherche, à objet biologique constant."""
from robustesse import distribution, neighbors, matrix, direct, costs, PR
from exact import factors
from audit import AA, BASE, COD, SERIES, S, T, MASS, IDENTITY, IDX, counts, balances
from itertools import permutations
from pathlib import Path
import numpy as np
import json

# Formules des chaînes après attribution de C2H4NO2 au squelette (clé proline incluse).
# Ordre des colonnes C, H, N, O, S. 12C, 1H, 14N, 16O, 32S.
assert AA=='GASPVTCILNDQKEMHFRYW*'
FORM=np.array([
    [0,1,0,0,0],[1,3,0,0,0],[1,3,0,1,0],[3,5,0,0,0],[3,7,0,0,0],
    [2,5,0,1,0],[1,3,0,0,1],[4,9,0,0,0],[4,9,0,0,0],[2,4,1,1,0],
    [2,3,0,2,0],[3,6,1,1,0],[4,10,1,0,0],[3,5,0,2,0],[3,7,0,0,1],
    [4,5,2,0,0],[7,7,0,0,0],[4,10,3,0,0],[7,7,0,1,0],[9,8,1,0,0],
    [0,0,0,0,0],[2,4,1,2,0]],dtype=np.int32)
Z=FORM@np.array([6,1,7,8,16])
A=FORM@np.array([12,1,14,16,32])
assert np.array_equal(A[:-1],MASS) and A[-1]==74 and Z[-1]==39
UNITS=np.stack([A,Z,A-Z]).astype(np.int32)
LEVELS=['original','unit','common_letters','independent_letters','independent_units','positions']
LABELS=['5a','5b','8a','8b']
LEFT='TTT AAA ATC TCA CAT GCT TGC TGA GAT ATG GCA AGC CAG CTG'.split()
OTHERS=[c for c in COD if len(set(c))!=2 and c not in LEFT]

def coefficients(letters,pos=(0,1,2),singleton=False,reverse=False):
    tr=str.maketrans(BASE,''.join(letters))
    def trans(group):
        return counts(''.join(c[i] for i in pos).translate(tr) for c in group)
    def repeat(bases):
        return counts(c for c in COD if len(set(c))==2 and
                      any(c.count(b)==(1 if singleton else 2) for b in bases.translate(tr)))
    def series(k,bases):
        return np.bincount([AA.index(a) for c,a in SERIES if c[k] in bases.translate(tr)],minlength=21)
    f=series(int(reverse),'TC')
    rows=np.stack([trans(LEFT)-trans(OTHERS),repeat('TC')-repeat('AG'),f,
                   series(int(reverse),'TG')-series(1-int(reverse),'AC')])
    rows[:,-1]=0 # Stops exclus
    w=np.column_stack([rows,[0,0,-f[:-1].sum(),0]]).astype(np.int32)
    return w

def designs():
    # Deux contrastes opposés testent la même égalité.
    pool=[]
    def index(row):
        t=tuple(row)
        if tuple(-row) in pool: return pool.index(tuple(-row))
        if t not in pool: pool.append(t)
        return pool.index(t)
    common=np.array([[index(row) for row in coefficients(letter)] for letter in permutations(BASE)])
    wide=[set(col) for col in common.T]
    for letter in permutations(BASE):
        for pos in permutations(range(3)):
            for k,row in enumerate(coefficients(letter,pos,True,True)):
                wide[k].add(index(row))
    assert np.array_equal(np.array(pool)[common[0],:21],np.stack([S[0]-T[0],S[1]-T[1],S[4],S[5]-T[5]])*np.r_[np.ones(20),0])
    assert len(set.union(*wide))==sum(map(len,wide))
    return np.array(pool),np.unique(common,axis=0),[sorted(g) for g in wide],common[0]

W,COMMON,WIDE,FIXED=designs()
BASIC=[np.unique(col).tolist() for col in COMMON.T]

def scan(p):
    # Le code standard réussit les quatre contrastes. On dénombre qui
    # atteint ce même maximum dans chacun des périmètres emboîtés.
    levels=np.zeros((len(p),len(LEVELS)),bool)
    by_unit=np.zeros((len(p),3),bool)
    mixed=np.ones((len(p),4),bool)
    extended=np.ones((len(p),4),bool)
    for u,unit in enumerate(UNITS):
        values=unit[p]
        ok=(values@W[:,:21].T)==(-unit[-1]*W[:,21])
        by_unit[:,u]=ok[:,FIXED].all(axis=1)
        if u==0:
            mixed[:]=False
            extended[:]=False
        for row in COMMON:
            levels[:,2]|=ok[:,row[0]]&ok[:,row[1]]&ok[:,row[2]]&ok[:,row[3]]
        local=np.column_stack([ok[:,g].any(1) for g in BASIC])
        levels[:,3]|=local.all(1)
        mixed|=local
        extended|=np.column_stack([ok[:,g].any(1) for g in WIDE])
    levels[:,0]=by_unit[:,0]
    levels[:,1]=by_unit.any(1)
    levels[:,4]=mixed.all(1)
    levels[:,5]=extended.all(1)
    assert (levels[:,1:]>=levels[:,:-1]).all()
    return levels,by_unit

def summarize(p,edges,ref):
    thresholds=['standard_max','plus_sd']
    results={}
    for name in thresholds:
        results[name]=dict(n=0,hits=np.zeros(len(LEVELS),np.int64),by_unit=np.zeros(3,np.int64),examples={})
    m=matrix(edges)
    limit=direct(IDENTITY,edges)
    for start in range(0,len(p),32768):
        group=p[start:start+32768]
        lev,units=scan(group)
        a,b=balances(group)
        assert np.array_equal((a==b).all(1),lev[:,0])
        strict=costs(group,m)<=limit
        for name,keep in zip(thresholds,(strict,np.ones(len(group),bool))):
            d=results[name]
            d['n']+=int(keep.sum())
            d['hits']+=lev[keep].sum(0)
            d['by_unit']+=units[keep].sum(0)
            for k,label in enumerate(LEVELS):
                if label in d['examples']: continue
                new=keep & lev[:,k]
                if k: new&=~lev[:,k-1]
                matches=np.flatnonzero(new)
                if len(matches):
                    d['examples'][label]=''.join(AA[i] for i in group[matches[0],IDX])
    for name,d in results.items():
        assert d['n']==ref[name]['n'] and d['hits'][0]==ref[name]['seven']
        d['hits']=dict(zip(LEVELS,d['hits'].tolist()))
        d['by_unit']=dict(zip(['nucleons','protons','neutrons'],d['by_unit'].tolist()))
    return results

if __name__=='__main__':
    root=Path('output')
    reference=json.loads((root/'robustesse.json').read_text())
    l,r,_,_=factors()
    out=dict(contrasts=len(W),global_layouts=len(COMMON),basic_per_family=list(map(len,BASIC)),
             wide_per_family=list(map(len,WIDE)))
    print(out,flush=True)
    for weighted,key in [(True,'tMS'),(False,'MS')]:
        edges=list(neighbors(weighted))
        ref=reference[key]
        threshold=direct(IDENTITY,edges)+ref['sd']*ref['unit']
        _,_,p=distribution(l,r,matrix(edges),edges,max_cost=threshold)
        out[key]=summarize(p,edges,ref)
        del p
        print(key,[(k,d['hits'],d['by_unit']) for k,d in out[key].items()],flush=True)
        (root/'perimetre.json').write_text(json.dumps(out,indent=2),encoding='utf8')
