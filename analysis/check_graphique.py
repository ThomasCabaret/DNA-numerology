"""Vérification indépendante des dispositions, des rangs numériques et de la calibration."""
from graphique import allscores,PLANS,LAYOUTS,LET,CLASS,SLOT
from perimetre import UNITS
from audit import AA,IDX,BASE,IDENTITY
from itertools import permutations,groupby,product,combinations
from temoins import root, sample
from bilan_graphique import calibrated
from rotations import D, CUTS,hit,scan
import json
import numpy as np

def points(s):
    left=s[:len(s)//2]
    totals=[]
    for right in [s[::-1][:len(left)],s[len(left):]]:
        full=any(left.translate(str.maketrans('TCAG',t))==right for t in ['TCAG','CTGA','AGTC','GACT'])
        binary=any(all((a in pair)==(b in pair) for a,b in zip(left,right)) for pair in ['TA','TC','TG'])
        totals.append((len(s) if len(set(s))>=3 else len(s)//2) if full else len(s)//2 if binary else 0)
    return sum(totals)

def render(seq,v):
    result=[]
    raw=0
    blank=False
    for band in seq:
        strings=[''.join(BASE[LET[z,pos]] for z in band) for pos in [0,1]]
        tied=sum(CLASS[a]==CLASS[b] and v[a]==v[b] for a,b in zip(band,band[1:]))
        values=[points(s) for s in strings]
        raw+=3*sum(values)-len(band)*tied
        blank|=min(values)==0
        result.append(dict(strings=strings,points=values,ties=int(tied)))
    return int(raw*(1 if blank else 2)),result

def slow(p,u,detail=False):
    v=u[p[SLOT]]
    groups=[list(z) for _,z in groupby(sorted(range(24),key=lambda j:(CLASS[j],v[j])),key=lambda j:(CLASS[j],v[j]))]
    layout=[None]*24
    for variant in product(*(permutations(group) for group in groups)):
        ids=sum(variant,())
        for j,(kind,k) in enumerate(LAYOUTS):
            if kind=='class':
                first,*others=PLANS[k]
                bands=[[q for q in ids if CLASS[q]==first],[q for z in others for q in ids if CLASS[q]==z]]
            else:
                col=(k%6)//3
                pair='T'+BASE[(k%3)+1]
                whole=sorted(ids,key=lambda i:CLASS[i],reverse=k>=6)
                bands=[[q for q in whole if (BASE[LET[q,col]] in pair)==in_pair] for in_pair in (True,False)]
            score,result=render(bands,v)
            if layout[j] is None or score>layout[j][0]:
                layout[j]=(score,result)
    if detail:return layout
    return np.array([s for s,_ in layout])

def validate():
    rng=np.random.default_rng(864)
    report={}
    for key in ['tMS','MS']:
        p,s=sample(key)
        grid=np.load(root/(key+'_grille.npy'),mmap_mode='r')
        ids=[0]+rng.choice(len(p),30,replace=False).tolist()+([248878,801917] if key=='tMS' else [1603616])
        for i in ids:
            ref=np.array([slow(p[i],unit) for unit in UNITS])
            assert np.array_equal(ref,allscores(p[i])),(key,i)
            assert grid[i].tolist()==[ref[0,:j].max() for j in (1,2,9)]+ref.max(1).tolist()
        q=p[ids]
        rs=scan(q)
        for k,unit in enumerate(UNITS):
            mat=hit(q,unit)
            for i,yes in enumerate(mat):
                for j,end in enumerate(CUTS):
                    rows=D[:end][yes[:end]]
                    assert rs[i,k,j]==(np.linalg.matrix_rank(rows) if len(rows) else 0)
        a=np.load(root/(key+'_rang.npz'))['scores'][s,:,-1].max(1)
        g=grid[s].max(1)
        calculated,_=calibrated(a,g)
        def empirical(x):
            return len(x)-np.searchsorted(np.sort(x),x,side='left')
        score=empirical(a)*empirical(g)
        assert np.array_equal(calculated,np.searchsorted(np.sort(score),score,side='right'))
        # Contrôle des choix de seuil sur tous les individus, sans table de contingence.
        d=json.loads((root/'graphiques.json').read_text())[key]['wide']
        assert d['G4']['standard']==grid[0].max()
        for idx in ([0,248878,801917] if key=='tMS' else [1603616]):
            mat=allscores(p[idx])
            k,j=np.unravel_index(mat.argmax(),mat.shape)
            report[key+str(idx)]=dict(code=''.join(AA[z] for z in p[idx,IDX]),unit=int(k),layout=int(j),
                                       best=slow(p[idx],UNITS[k],True)[j],old=slow(p[idx],UNITS[0],True)[0])
    (root/'verification_grille.json').write_text(json.dumps(report,indent=2),encoding='utf8')
    print('OK',report)
if __name__=='__main__': validate()
