"""Calibration des meilleurs scores. Toutes les fréquences incluent les ex æquo."""
from temoins import sample,root
from audit import AA,IDX
import numpy as np
import json

def calibrated(a,g):
    # Table de contingence entière. Aucune hypothèse sur l'indépendance des scores.
    offset=int(g.min())
    width=int(g.max())-offset+1
    cells=a.astype(np.int32)*width+(g-offset)
    hist=np.bincount(cells,minlength=(int(a.max())+1)*width).reshape(-1,width)
    left=hist.sum(1)[::-1].cumsum()[::-1]
    right=hist.sum(0)[::-1].cumsum()[::-1]
    product=left[:,None]*right[None,:]
    observed=product.ravel()[cells[0]]
    rank=np.zeros_like(hist)
    present=hist>0
    values,index=np.unique(product[present],return_inverse=True)
    by_value=np.zeros(len(values),np.int64)
    np.add.at(by_value,index.ravel(),hist[present])
    rank[present]=np.cumsum(by_value)[index.ravel()]
    assert rank.ravel()[cells[0]]==hist[product<=observed].sum()
    assert rank.max()==len(a)
    return rank.ravel()[cells].astype(np.int32),int(observed)

def analyse(r,x,local):
    n=len(r)
    a=r.max(1)
    assert a[0]==4
    stats=dict(n=n,arithmetic=int((a>=4).sum()))
    best=np.full(n,n,dtype=np.int32)
    for k in range(5):
        g=x[:,k] if k<4 else x[:,3:].max(1)
        level=g[0]
        ar=a>=4
        graphic=g>=level
        success=ar&graphic
        ranks,prod=calibrated(a,g)
        best=np.minimum(best,ranks)
        assert np.all(ranks[success]<=ranks[0])
        stats['G'+str(k)]=dict(standard=int(level),graphic=int(graphic.sum()),
            higher=int((g>level).sum()),joint=int(success.sum()),strictly_better_both=int(((a>4)&(g>level)).sum()),
            fixed208=int((ar&(g>=208)).sum()),nucleons_only=int(((r[:,0]>=4)&graphic).sum()),
            local=int((success&(local>=8)).sum()),product=prod,calibrated=int(ranks[0]),
            by_rank=np.bincount(a[success]).tolist(),hist={str(int(q)):int(f) for q,f in zip(*np.unique(g,return_counts=True))})
    stats['best_step']=int(best[0])
    stats['corrected_steps']=int((best<=best[0]).sum())
    stats['same_unit']=int((((r>=4)&(x[:,3:]>=208)).any(1)).sum())
    stats['same_unit_224']=int((((r>=4)&(x[:,3:]>=224)).any(1)).sum())
    stats['same_unit_per_unit']=((r>=4)&(x[:,3:]>=208)).sum(0).tolist()
    stats['graph_optimum_0']=int((x[:,0]>=g).sum())
    return stats

def all_stats(key):
    p,strict=sample(key)
    r=np.load(root/(key+'_rang.npz'))['scores'][:,:,-1].copy()
    x=np.load(root/(key+'_grille.npy'),mmap_mode='r')
    local=np.load(root/(key+'_sym.npz'))['either_packet']
    assert np.all(x[:,1:4]>=x[:,:3])
    out={}
    for name,keep in [('strict',strict),('wide',slice(None))]:
        res=analyse(r[keep],x[keep],local[keep])
        prev=json.loads((root/'ideogrammes.json').read_text())[key][name]
        assert res['G0']['joint']==prev['best_unit_ideo']
        assert res['G0']['local']==prev['all']
        out[name]=res
        print(key,name,res['n'],[(res['G'+str(i)]['joint'],res['G'+str(i)]['calibrated']) for i in range(5)],
              res['same_unit'],res['corrected_steps'],flush=True)
    best=x[:,3:].max(1)
    a=r.max(1)
    cases={}
    for label,valid in [('joint',(best>=224)&(a>=4)),('both',(best>224)&(a>4)),
            ('same',((x[:,3:]>=208)&(r>=4)).any(1)),('local',(best>=224)&(a>=4)&(local>=8))]:
        ids=np.flatnonzero(valid)
        cases[label]=[]
        for j in ids:
            cases[label].append(dict(index=int(j),code=''.join(AA[z] for z in p[j,IDX]),strict=bool(strict[j]),
                 ranks=r[j].tolist(),graphic=x[j].tolist(),sym=int(local[j])))
    (root/(key+'_exemples_graphiques.json')).write_text(json.dumps(cases,indent=2),encoding='utf8')
    return out

if __name__=='__main__':
    data={}
    for key in ['tMS','MS']:
        data[key]=all_stats(key)
        (root/'graphiques.json').write_text(json.dumps(data,indent=2),encoding='utf8')
