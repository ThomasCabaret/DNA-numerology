"""Contrôles croisés du moteur et recalcul des constructions exposées dans le rapport."""
import json
from itertools import combinations
from boites import CUBES,EXAMPLE,adj,labels,W as BW
from moteur import evaluate, score_batch
from perimetre import UNITS
from audit import AA,COD,IDX,SERIES,IDENTITY,PACK_W,STANDARD
from elegance import TABLE,TRIPLES,REF,PAIRS,STAB
from temoins import sample,root
from ideogrammes import arrange,measure

import numpy as np
def read(n):return json.loads((root/(n+'.json')).read_text())

def check_boxes():
    # Parcours direct des 419441 quadruplets sur un échantillon, sans le moteur Numba.
    ids=np.array([(i,j,k,l) for i,x in enumerate(adj) for j in x for k in x&adj[j]
                  for l in x&adj[j]&adj[k]])
    assert len(ids)==419441
    from boites import tally,designs
    _,_,valid=designs()
    p=np.load(root/'tMS_temoins.npy',mmap_mode='r')
    for u in UNITS:
        a=u[p[:20]]@BW.T
        check=tally(a,valid)
        for row,res in zip(a,check):
            val=row[labels[ids[:,0]]]
            ok=np.ones(len(val),bool)
            for column in ids.T[1:]:ok&=(row[labels[column]]==val)
            assert res.tolist()==[np.bincount(row).max(),int(ok.any()),int((ok&(val==228)).any())]
    assert [int(UNITS[1,IDX[CUBES[i]]].sum()) for i in EXAMPLE]==[228]*4

def check_sym():
    assert sum(STAB>=REF)==120
    d=read('elegance')
    ex=d['tMS']['examples']['24_0_2']
    ns=UNITS[2,[AA.index(x) for x in ex['code']]]
    groups=[sum(ns[j] for j,c in enumerate(COD) if len(set(c))==2 and c.count(c[i])==1 and c[i] in 'CG') for i in range(3)]
    rest=sum(ns[j] for j,c in enumerate(COD) if len(set(c))==2 and any(c.count(b)==1 for b in 'TA'))
    assert groups==[141]*3 and rest==423
    # Toutes les solutions du code standard parmi les deux définitions des paquets et trois grandeurs.
    hits=[]
    for unit in UNITS:
        for role in [1,2]:
            parts=np.array([sum(unit[IDX[j]] for j,c in enumerate(COD) if len(set(c))==2 and c.count(b)==role and
                       c.count(c[i])==1) for b in 'TCAG' for i in range(3)])
            test=parts[np.array(PAIRS)].sum(1)
            for h in np.flatnonzero((6*test[TRIPLES]==sum(parts)).all(1)):
                hits.append((int(test[TRIPLES[h,0]]),int(STAB[h])))
    assert hits==[(333,8)],hits

def check_models():
    for key in ['tMS','MS']:
        p=np.load(root/(key+'_temoins.npy'),mmap_mode='r')
        rank=np.load(root/(key+'_rang.npz'))['scores']
        score=np.load(root/(key+'_ideo.npz'))['scores']
        sym=np.load(root/(key+'_sym.npz'))['either_packet']
        ids=np.flatnonzero((rank[:,:,-1].max(1)>=4)&(score[:,1]>=208))
        assert np.array_equal(score_batch(p[ids]),rank[ids])
        assert np.array_equal(measure(p[ids]),score[ids])
        assert len(ids)==read('synthese')['intersection'][key+'_wide']['any_unit']
        both=ids[sym[ids]>=8]
        assert len(both)==2
        codes=[''.join(AA[z] for z in p[i,IDX]) for i in both]
        assert codes==[STANDARD,STANDARD.translate(str.maketrans('QK','KQ'))]
    p=np.load(root/'tMS_temoins.npy',mmap_mode='r')[605764]
    n=UNITS[2,p]
    for pair in ['TA','TC']:
        totals=[sum(n[AA.index(a)] for c,a in SERIES if ((c[0] in pair)==(c[1] in pair))==same) for same in (True,False)]
        assert totals==[326,326]
    assert [sum(n[AA.index(a)] for c,a in SERIES if all(b in pair for b in c)) for pair in ['TG','AC']]==[167]*2
    assert [sum(n[IDX[i]] for i,c in enumerate(COD) if len(set(c))==2 and any(c.count(b)==1 for b in pair)) for pair in ['TA','CG']]==[461]*2
    assert measure(p[None,:])[0,1]==232
if __name__=='__main__':
    check_boxes()
    check_sym()
    check_models()
    print('OK')
