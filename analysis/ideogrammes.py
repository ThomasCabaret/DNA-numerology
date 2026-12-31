"""Symétries de la figure 7a dans une construction fixe, puis intersection empirique."""
from temoins import sample,root
from audit import AA, BASE, IDX, MASS, IDENTITY, ideogram
from exact import factors
import numpy as np
import json

# Chaque série est étiquetée par l'acide aminé du code standard avant permutation.
# Le codon TGA rejoint pour chaque code la série TGY (convention de l'idéogramme euplotide).
ROWS=[('GG GC TC CC GT AC CT CG','GASPVTLR'),('TG AT','CI'),
      ('TA AG TT AA GA CA AA GA CA TT AG TA','*SLNDQKEHFRY'),('AT TG','MW')]
SLOTS=[np.array([AA.index(x) for x in slots]) for _,slots in ROWS]
BASES=[np.array([[BASE.index(ch) for ch in c] for c in cs.split()],np.uint8) for cs,_ in ROWS]
# Le masque indique les différences XOR constatées entre lettres opposées.
# 1 différence = même substitution partout. 0 et une autre = identité après projection binaire.
POINTS=np.array([2 if x.bit_count()==1 else 1 if x.bit_count()==2 and x&1 else 0 for x in range(16)],np.int16)
def score_rows(row):
    # 2 colonnes de lettres évaluées à la fois
    half=row.shape[1]//2
    a,b=row[:,:half],row[:,half:]
    def score(other):
        return POINTS[np.bitwise_or.reduce(1<<(a^other),axis=1)]
    mir=score(b[:,::-1])
    tr=score(b)
    return (mir+tr).sum(1)*half,((mir+tr)==0).any(1),mir

def arrange(p,reverse=False):
    arr=[]
    for j,(slots,letters) in enumerate(zip(SLOTS,BASES)):
        mass=MASS[p[:,slots]]
        if j==2:
            tie=(np.diff(np.sort(mass,axis=1),axis=1)==0).sum(axis=1)
            assert tie.max()<=1
        order=np.argsort(mass,axis=1,kind='stable')
        if reverse and j==2:
            order=(mass.shape[1]-1)-np.argsort(mass[:,::-1],axis=1,kind='stable')
        arr.append(letters[order])
    return arr[0],np.concatenate(arr[1:],axis=1),tie

def combine(short,long,tie):
    a,z1,m1=short
    b,z2,m2=long
    raw=3*(a+b)-16*tie
    # Score en sixièmes de point. Aucune approximation du seuil.
    return np.where(z1|z2,raw,2*raw),((m1>0).all(1)&(m2>0).all(1)&
            (((m1==2).sum(1)+(m2==2).sum(1))>=2))

def measure(p):
    u,v,tie=arrange(p)
    short=score_rows(u)
    score,mirror=combine(short,score_rows(v),tie)
    _,v2,_=arrange(p,True)
    score2,mirror2=combine(short,score_rows(v2),tie)
    return np.column_stack([score,np.maximum(score,score2),mirror|mirror2]).astype(np.int16)

def baseline():
    l,r,*_=factors()
    # 120 permutations de la classe des quadruplets et 6 de celle des sextuplets.
    # Les quadruplets n'affectent que les 2 chaînes courtes.
    sizes=np.zeros(3,np.int64)
    for j in range(6):
        right=r[j::6]
        assert len(right)==240 and np.array_equal(right[:120,14],np.full(120,14))
        short=score_rows(arrange(l[0]+right[:120])[0])
        uq,mult=np.unique(np.column_stack([short[0],short[1],short[2]]),axis=0,return_counts=True)
        for k in (0,120):
            for start in range(0,len(l),50000):
                p=l[start:start+50000]+right[k]
                _,v,tie=arrange(p)
                _,v2,_=arrange(p,True)
                long=score_rows(v)
                other=score_rows(v2)
                for z,weight in zip(uq,mult):
                    a=(z[0],bool(z[1]),z[None,2:])
                    s,m=combine(a,long,tie)
                    t,n=combine(a,other,tie)
                    sizes+=weight*np.array([(s>=208).sum(),(np.maximum(s,t)>=208).sum(),(m|n).sum()])
    return sizes.tolist()

def report(scores,rank,sym,keep):
    n=len(scores[keep])
    hit=scores[:,1]>=208
    a=rank[:,0,-1]>=4
    b=rank[:,:,-1].max(1)>=4
    c=sym>=8
    out=dict(n=n)
    for k,t in {'fixed_tie':scores[:,0]>=208,'best_tie':hit,'mirrors':scores[:,2]>0,
                'nucleons':a,'best_unit':b,'elegant':c,'nucleons_ideo':a&hit,
                'best_unit_ideo':b&hit,'best_unit_mirrors':b&(scores[:,2]>0),
                'elegant_ideo':c&hit,'all':b&c&hit}.items():
        out[k]=int(t[keep].sum())
    return out

if __name__=='__main__':
    u,v,tie=arrange(IDENTITY[None,:])
    assert [''.join(BASE[i] for i in s) for s in [*u[0].T,*v[0].T]]==ideogram()['strings']
    assert measure(IDENTITY[None,:]).tolist()==[[208,208,1]]
    out={'all_codes':baseline()}
    print(out,flush=True)
    for key in ('tMS','MS'):
        p,s=sample(key)
        scores=np.empty((len(p),3),np.int16)
        for i in range(0,len(p),50000):scores[i:i+50000]=measure(p[i:i+50000])
        ranks=np.load(root/(key+'_rang.npz'))['scores']
        sym=np.load(root/(key+'_sym.npz'))['either_packet']
        out[key]=dict(strict=report(scores,ranks,sym,s),wide=report(scores,ranks,sym,slice(None)))
        out[key]['examples']=[''.join(AA[z] for z in p[i,IDX]) for i in np.flatnonzero((scores[:,1]>=208)&
                               (ranks[:,:,-1].max(1)>=4))[:12]]
        np.savez_compressed(root/(key+'_ideo.npz'),scores=scores)
        print(key,out[key],flush=True)
        (root/'ideogrammes.json').write_text(json.dumps(out,indent=2),encoding='utf8')
