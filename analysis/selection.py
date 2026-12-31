"""Contrôles supplémentaires. Choix du périmètre et filtre de masse, après analyse."""
import json
from temoins import root, sample
from audit import MASS
from robustesse import neighbors, matrix
from bilan_graphique import calibrated
import numpy as np

def combined(r,x,c):
    n=len(r)
    best=np.full(n,n,dtype=np.int32)
    raw=[]
    for i in range(5):
        ranks,_=calibrated(r,x[:,i] if i<4 else x[:,3:].max(1))
        np.minimum(best,ranks,out=best)
        raw.append(int(ranks[0]))
    reduced=int((best<=best[0]).sum())
    g=x[:,3:].max(1)
    for k in range(3):
        ranks,_=calibrated(c[:,:,k].max(1),g)
        np.minimum(best,ranks,out=best)
        raw.append(int(ranks[0]))
    return dict(n=n,individual=raw,minimum=int(best[0]),five=reduced,eight=int((best<=best[0]).sum()))

def run(key):
    p,s=sample(key)
    r=np.load(root/(key+'_rang.npz'))['scores'][:,:,-1].max(1)
    x=np.load(root/(key+'_grille.npy'),mmap_mode='r')
    c=np.load(root/(key+'_cycles.npz'))['scores']
    v=np.empty(len(p),bool)
    m=matrix(neighbors(key=='tMS'))
    for i in range(0,len(p),50000):
        a=MASS[p[i:i+50000]].astype(np.int64)
        v[i:i+len(a)]=((a@m)*a).sum(1)<=MASS@m@MASS
    res={}
    graph=x[:,3:].max(1)
    good=(graph>=224)&(r>=4)
    for name,keep in [('strict',s),('wide',slice(None))]:
        d=combined(r[keep],x[keep],c[keep])
        assert d['five']==json.loads((root/'graphiques.json').read_text())[key][name]['corrected_steps']
        mask=v.copy()
        if name=='strict':mask&=s
        d['mass']=dict(n=int(mask.sum()),joint=int(good[mask].sum()),calibrated=int(calibrated(r[mask],graph[mask])[0][0]))
        d['cycles_nucleons']=int((c[keep,0,2]>=9).sum())
        d['cycles_nucleons_graphic']=int(((c[keep,0,2]>=9)&(x[keep,3]>=208)).sum())
        d['cycles_local']=int(((c[keep,:,2].max(1)>=9)&(graph[keep]>=224)&(np.load(root/(key+'_sym.npz'))['either_packet'][keep]>=8)).sum())
        res[name]=d
        print(key,name,d,flush=True)
    return res

if __name__=='__main__':
    data={k:run(k) for k in ['tMS','MS']}
    (root/'selection.json').write_text(json.dumps(data,indent=2),encoding='utf8')
