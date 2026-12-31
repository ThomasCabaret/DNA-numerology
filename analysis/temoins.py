"""Mêmes témoins que l'expérience de robustesse, cache local facultatif."""
from robustesse import distribution,neighbors,matrix,costs,direct,IDENTITY
from exact import factors
from pathlib import Path
import numpy as np
import json

root=Path('output')
def sample(key):
    ref=json.loads((root/'robustesse.json').read_text())[key]
    path=root/(key+'_temoins.npy')
    edges=list(neighbors(key=='tMS'))
    m=matrix(edges)
    n=ref['plus_sd']['n']
    threshold=direct(IDENTITY,edges)+ref['sd']*ref['unit']
    if not path.exists():
        l,r,_,_=factors()
        _,_,p=distribution(l,r,m,edges,max_cost=threshold)
        assert len(p)==n
        np.save(path,p)
    p=np.load(path,mmap_mode='r')
    assert p.shape==(n,21) and np.array_equal(p[0],IDENTITY)
    strict=np.zeros(n,bool)
    for i in range(0,n,50000):
        a=costs(p[i:i+50000],m)
        assert np.all(a<=threshold)
        strict[i:i+len(a)]=a<=direct(IDENTITY,edges)
    assert strict.sum()==ref['standard_max']['n']
    return p,strict

if __name__=='__main__':
    for key in ['tMS','MS']:
        p,s=sample(key)
        print(key,len(p),s.sum(),flush=True)
