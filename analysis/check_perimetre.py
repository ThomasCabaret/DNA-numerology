"""Contrôle des exemples du balayage par addition directe, sans matrice de contrastes."""
import json
from pathlib import Path
from itertools import permutations
import numpy as np
from perimetre import AA, BASE, COD, LEFT, UNITS, LEVELS, scan, IDX, IDENTITY

def test(code):
    p=np.array([AA.index(code[list(IDX).index(i)]) for i in IDENTITY])
    assert np.array_equal(np.array(list(code)),np.array(list(AA))[p[IDX]])
    series=set((c[:2],a) for c,a in zip(COD,code))
    calc=[]
    for unit in UNITS:
        mass=dict(zip(AA,unit.tolist()))
        value={c:mass[a] for c,a in zip(COD,code)}
        total=sum(v for c,v in value.items() if len(set(c))!=2)
        def eq1(tr,positions):
            return 2*sum(value[''.join(c[j] for j in positions).translate(tr)] for c in LEFT)==total
        def eq2(pair,single):
            return sum((1 if next(b for b in c if c.count(b)==single) in pair else -1)*value[c]
                       for c in COD if len(set(c))==2)==0
        def eq3(pair,i):
            return sum(mass[a]-unit[-1] for c,a in series if c[i] in pair and a!='*')==0
        def eq4(pair):
            return sum(mass[a]*((c[0] in pair)-(c[1] not in pair)) for c,a in series)==0
        tests=[]
        for a,b,c,d in permutations(BASE):
            tr=str.maketrans(BASE,a+b+c+d)
            tests.append([eq1(tr,(0,1,2)),eq2(a+b,2),eq3(a+b,0),eq4(a+d),
                          any(eq1(tr,perm) for perm in permutations(range(3))),
                          eq2(a+b,1),eq3(a+b,1)])
        calc.append(tests)
    t=np.array(calc)
    reg=t[:,:,:4]
    ext=reg.copy()
    ext[:,:,:3]|=t[:,:,4:]
    got=[reg[0,0].all(),reg[:,0].all(1).any(),reg.all(2).any(),
         reg.any(1).all(1).any(),reg.any((0,1)).all(),ext.any((0,1)).all()]
    assert np.array_equal(got,scan(p[None,:])[0][0])
    return LEVELS[got.index(True)] if any(got) else None

if __name__=='__main__':
    source=json.loads(Path('output/perimetre.json').read_text())
    unique={code:level for k in ('MS','tMS') for v in source[k].values() for level,code in v['examples'].items()}
    for code,level in unique.items(): assert test(code)==level
    print(len(unique),'exemples controles')
