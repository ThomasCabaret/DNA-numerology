"""Identités élémentaires de deux orbites de codons à base répétée commune."""
from temoins import sample,root
from audit import AA, BASE, COD, IDENTITY, counts,IDX
from perimetre import UNITS
from itertools import combinations
import numpy as np
import json

def orbit(b,x):
    return [x+b+b,b+x+b,b+b+x]

def run():
    spec=[(b,x,y) for b in BASE for x,y in combinations([a for a in BASE if a!=b],2)]
    w=np.stack([counts(orbit(b,x))-counts(orbit(b,y)) for b,x,y in spec])
    index=spec.index(('G','T','A'))
    results={'standard':[]}
    for b,x,y in spec:
        vals=[int(counts(orbit(b,t))@UNITS[0,:21]) for t in (x,y)]
        if vals[0]==vals[1]: results['standard'].append([b,x,y,*vals])
    for key in ['tMS','MS']:
        p,s=sample(key)
        ok=np.zeros((len(p),3),bool)
        for start in range(0,len(p),50000):
            sl=slice(start,start+50000)
            for k,u in enumerate(UNITS):
                vals=u[p[sl]]@w.T
                if k==0:
                    ok[sl,0]=vals[:,index]==0
                    ok[sl,1]=(vals==0).any(1)
                ok[sl,2]|=(vals==0).any(1)
        results[key]=dict(strict=ok[s].sum(0).tolist(),wide=ok.sum(0).tolist())
    print(results)
    (root/'orbites.json').write_text(json.dumps(results,indent=2),encoding='utf8')
if __name__=='__main__':run()
