import numpy as np
from exact import factors
from audit import AA,DEG,MASS
from pathlib import Path
from temoins import sample
from bilan_graphique import calibrated
import json
out=Path('output')
def factorisation():
    l,r,*_=factors()
    start=np.array([AA.index(x) for x in 'SLRMW'])
    _,ind,inv=np.unique(r[:,start],axis=0,return_index=True,return_inverse=True)
    assert len(ind)==12 and r.dtype==np.int8
    return l,r,ind,inv.ravel()
if __name__=='__main__':
    l,r,ind,inv=factorisation()
    print(ind,inv[0],flush=True)
    np.vstack([r,l,r[ind]]).tofile(out/'facteurs2017.bin')
