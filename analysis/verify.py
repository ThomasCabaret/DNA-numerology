"""Contrôles des exemples à partir des codons individuels."""
import json
from pathlib import Path
from collections import Counter
from itertools import combinations
from audit import AA,MASS,STANDARD,COD,IDENTITY,balances,rumer,ideogram
import numpy as np

def load(name):
    return json.loads(Path('output',name+'.json').read_text(encoding='utf8'))

d=load('exact')
mass=dict(zip(AA,MASS.tolist()))
pairs=list(combinations(range(12),2))
packets=[[] for _ in range(12)]
for codon in COD:
    if len(set(codon))==2:
        repeat=next(b for b in codon if codon.count(b)==2)
        i=next(i for i,b in enumerate(codon) if b!=repeat)
        packets['TCAG'.index(repeat)*3+i].append(codon)
rows=load('temoins')
assert len(rows)==len(set(r[0] for r in rows))==d['flexible']
assert rumer()==[8,4,4] and round(ideogram()['score'])==35
orig=0
for letters,*ids in rows:
    sub=dict(zip(AA,letters+'*'))
    assert set(sub.values())==set(AA)
    code=''.join(sub[a] for a in STANDARD)
    assert Counter(code)==Counter(STANDARD)
    masses=dict(zip(COD,[mass[a] for a in code]))
    pool=[sum(masses[c] for c in pack) for pack in packets]
    assert sum(pool)==1998 and len({i for j in ids for i in pairs[j]})==6
    assert all(pool[pairs[j][0]]+pool[pairs[j][1]]==333 for j in ids)
    orig+=int(pool[6]+pool[8]==pool[9]+pool[11]==pool[7]+pool[10]==333)
assert orig==d['fig5b']
assert len(d['examples7'])==d['fixed7']==4
for code in d['examples7']:
    p=np.array([[AA.index(code[STANDARD.index(a)]) for a in AA]])
    a,b=balances(p)
    assert (a==b).all()
assert balances(IDENTITY[None,:])[0].tolist()==[[703,999,10212,1110,814,654,3412]]
for name in ['libre','contraint']:
    r=load('resultats')[name]
    assert sum(r['histogram'])==r['n']
    assert sum(i*x for i,x in enumerate(r['histogram']))==sum(r['balances'])
print('OK',len(rows),orig)
