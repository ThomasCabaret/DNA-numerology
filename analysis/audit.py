"""Audit des sommes de nucléons et recherche de motifs sur des codes témoins."""
from itertools import product, combinations
from collections import Counter
import math, json, argparse
from pathlib import Path
import numpy as np

BASE = "TCAG"
COD = [''.join(t) for t in product(BASE, repeat=3)]
STANDARD = "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG"
# Masses nominales des chaînes latérales, clé proline appliquée, Stop = 0.
AA = "GASPVTCILNDQKEMHFRYW*"
MASS = np.array([1,15,31,41,43,45,47,57,57,58,59,72,72,73,75,81,91,100,107,130,0], dtype=np.int32)
IDX = np.array([AA.index(a) for a in STANDARD])
DEG = np.bincount(IDX)
IDENTITY = np.arange(len(AA))
# Séries de codons synonymes à préfixe commun. Les deux séries Stop sont distinctes.
SERIES = list(dict.fromkeys((c[:2],a) for c,a in zip(COD,STANDARD)))
SIZE = Counter((c[:2],a) for c,a in zip(COD,STANDARD))
NAMES = ['5a','5b','6b','7b','8a','8b','D1']
PUBLISHED = [1.5e-8,9.4e-5,1.7e-2]

def counts(codons):
    return np.bincount([IDX[COD.index(c)] for c in codons], minlength=len(AA)).astype(np.int32)

def weights():
    left = 'TTT AAA ATC TCA CAT GCT TGC TGA GAT ATG GCA AGC CAG CTG'.split()
    other = [c for c in COD if len(set(c)) != 2 and c not in left]
    assert len(left)==len(other)==14 and len(set(left))==14
    def rep(bases):
        return counts(c for c in COD if any(c.count(b)==2 for b in bases))
    def contract(cond):
        return np.bincount([AA.index(a) for c,a in SERIES if cond(c,a)],minlength=len(AA)).astype(np.int32)
    s = np.stack([counts(left),rep('TC'),3*counts(COD),
                  contract(lambda c,a:SIZE[c,a]<4),contract(lambda c,a:c[0] in 'TC'),
                  contract(lambda c,a:c[0] in 'TG'),counts(COD)])
    t = np.stack([counts(other),rep('AG'),counts(c for c in COD for b in c if b!='T'),
                  s[3],s[4],contract(lambda c,a:c[1] in 'AC'),s[6]])
    return s,t

S,T = weights()
def balances(perms):
    chain = MASS[perms]
    block = (perms!=20).astype(np.int32)*74
    a,b = chain@S.T, chain@T.T
    b[:,2:5] = block@T[2:5].T
    # Annexe D : proline sans clé, résidus du peptide, chaînes ionisées.
    delta = np.array([int(x in 'PRK')-int(x in 'DE') for x in AA],np.int32)
    a[:,6] += delta[perms]@S[6]
    b[:,6] = ((perms!=20)*56-(perms==AA.index('P')).astype(np.int32))@T[6]
    return a,b

def rumer():
    pairs = [a+b for a in BASE for b in BASE]
    whole = {p for p in pairs if sum(b in 'GC' for b in p)+(p[1] in 'TC')>=2}
    assert whole == {c for c,a in SERIES if SIZE[c,a]==4}
    return [sum(c.translate(str.maketrans(BASE,x)) not in whole for c in whole)
            for x in ['GACT','CTGA','AGTC']]

def ideogram():
    # Ordre de la figure 7a, code euplotide, Gln avant Lys en cas d'égalité.
    short = 'GG GC TC CC GT AC CT CG'.split()
    long = 'TG AT TA AG TT AA GA CA AA GA CA TT AG TA AT TG'.split()
    u,v,w,z = [''.join(c[i] for c in row) for row in [short,long] for i in [0,1]]
    binary = lambda s,letters: [b in letters for b in s]
    assert u == u[::-1].translate(str.maketrans(BASE,'AGTC'))
    assert binary(u[:4],'AG')==binary(u[4:],'AG')
    assert all(binary(s,l)==binary(s[::-1],l) for s,l in [(v,'AG'),(w,'TG')])
    assert z==z[::-1]
    return dict(strings=[u,v,w,z],score=8+4+4+8+16-16/3)

# 36 codons possédant deux bases identiques. Un paquet est défini par
# la base répétée et la position (1,2,3) de la base isolée.
PACKS = {b+str(i+1): [c for c in COD if c.count(b)==2 and c[i]!=b]
         for b in BASE for i in range(3)}
PACK_W = np.stack([counts(x) for x in PACKS.values()])
SUBSETS = [s for k in range(2,7) for s in combinations(range(12),k)]
MASK = [sum(1<<j for j in s) for s in SUBSETS]
MAT = np.array([[int(j in s) for j in range(12)] for s in SUBSETS],np.int32)
# 5b : bases adjacentes AA, adjacentes GG, palindromes de type A_A ou G_G.
TARGET = [SUBSETS.index(s) for s in [(6,8),(9,11),(7,10)]]

def draws(rng,n,constrained):
    perms = np.tile(IDENTITY,(n,1))
    groups = [np.where(DEG[:-1]==d)[0] for d in sorted(set(DEG[:-1]))] if constrained else [IDENTITY[:-1]]
    for g in groups:
        perms[:,g] = rng.permuted(perms[:,g],axis=1)
    return perms

def inspect_row(indices,values,total):
    # Même taille et même somme, groupes disjoints. Un code ne vote qu'une fois par test.
    by_key = {}
    found = {}
    for j in indices.tolist():
        k = len(SUBSETS[j])
        val = int(values[j])
        key = (k,val)
        prev = by_key.setdefault(key,[])
        for i in prev:
            if MASK[i]&MASK[j]: continue
            found.setdefault('double',[i,j])
            if k==2: found.setdefault('double6',[i,j])
            if k==6: found.setdefault('moities',[i,j])
            if k>4: continue
            for h in prev:
                if MASK[h] & (MASK[i]|MASK[j]): continue
                found.setdefault('triple',[h,i,j])
                if k==2:
                    found.setdefault('triple6',[h,i,j])
                    if total==6*val and val<=333:
                        found.setdefault('complet',[h,i,j])
                break
        prev.append(j)
    return found

def example(permutation,indices,val):
    code = ''.join(AA[i] for i in permutation[IDX])
    groups = []
    for j in indices:
        codons = sum([PACKS[list(PACKS)[i]] for i in SUBSETS[j]],[])
        aa = ''.join(code[COD.index(c)] for c in codons)
        masses = [int(MASS[AA.index(a)]) for a in aa]
        assert sum(masses)==val
        groups.append(dict(codons=codons,aa=aa,masses=masses))
    return dict(code=code,groups=groups,total=val)

def run(n,seed,constrained):
    rng = np.random.default_rng(seed)
    stats = Counter()
    histogram = np.zeros(8,dtype=int)
    hits = np.zeros(7,dtype=int)
    examples = {}
    for start in range(0,n,512):
        perms = draws(rng,min(512,n-start),constrained)
        a,b = balances(perms)
        hits += (a==b).sum(0)
        histogram += np.bincount((a==b).sum(1),minlength=8)
        parts = MASS[perms]@PACK_W.T
        sums = parts@MAT.T
        nice = (sums>=111)&(sums<=999)&(sums%111==0)
        x,y,z = sums[:,TARGET].T
        pair = (x==y)&nice[:,TARGET[0]]
        triple = pair&(y==z)
        stats['fixe2'] += int(pair.sum())
        stats['fixe3'] += int(triple.sum())
        stats['fixe_complet'] += int((triple&(x<=333)&(parts.sum(1)==6*x)).sum())
        stats['fixe_moities'] += int(((a[:,1]==b[:,1])&(a[:,1]%111==0)&(a[:,1]<=999)&(a[:,1]>0)).sum())
        for row in range(len(perms)):
            idx = np.flatnonzero(nice[row])
            if len(idx)<2: continue
            found = inspect_row(idx,sums[row],int(parts[row].sum()))
            stats.update(found.keys())
            for key,ids in found.items():
                records = examples.setdefault(key,[])
                if len(records)<5:
                    records.append(dict(index=start+row+1,**example(perms[row],ids,int(sums[row,ids[0]]))))
    return dict(n=n,seed=seed,balances=hits.tolist(),histogram=histogram.tolist(),
                events=dict(stats),examples=examples)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('-n',type=int,default=100000)
    parser.add_argument('--seed',type=int,default=201303)
    args = parser.parse_args()
    a,b = balances(IDENTITY[None,:])
    assert np.array_equal(a,b) and a.tolist()==[[703,999,10212,1110,814,654,3412]],(a,b)
    assert rumer()==[8,4,4]
    sums = MAT@PACK_W@MASS
    assert sums[TARGET].tolist()==[333]*3
    result = dict(standard=STANDARD,figures=dict(zip(NAMES,a[0].tolist())),rumer=rumer(),
                  ideogram=ideogram(),product=math.prod(PUBLISHED),packets=PACKS,
                  original=example(IDENTITY,TARGET,333))
    print({k:v for k,v in result.items() if k not in ['packets','original']},flush=True)
    for i,name in enumerate(['libre','contraint']):
        r = run(args.n,args.seed+i,bool(i))
        result[name]=r
        print(name,{k:v for k,v in r.items() if k!='examples'},flush=True)
    Path('output').mkdir(exist_ok=True)
    Path('output/resultats.json').write_text(json.dumps(result,indent=2,ensure_ascii=False),encoding='utf8')

if __name__=='__main__': main()
