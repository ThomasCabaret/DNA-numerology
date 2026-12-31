"""Contrôle du calcul factorisé et voisinage à une modification."""
from euplotide import *
from audit import IDX,STANDARD,COD
import subprocess
from collections import Counter
def compute(codes):
    run=subprocess.run([str(out/'direct2017.exe')],input='\n'.join(codes)+'\n',capture_output=True,check=True,text=True)
    return np.loadtxt(run.stdout.splitlines())
def test():
    ref=STANDARD[:14]+'C'+STANDARD[15:]
    assert COD[14]=='TGA'
    examples=[(i,x,STANDARD[:i]+x+STANDARD[i+1:]) for i in range(64) for x in AA if STANDARD[i]!=x and STANDARD.count(STANDARD[i])>=2]
    scores=compute([STANDARD,ref]+[e[2] for e in examples])
    print(scores[:2],flush=True)
    result={'standard':scores[0].tolist(),'euplotide':scores[1].tolist()}
    eligible={COD[i] for i,a in enumerate(STANDARD) if STANDARD.count(a)>1
              and STANDARD[4*(i//4):4*(i//4+1)].count(a)==1}
    assert eligible=={'TGA'}
    result['scores_distincts']=dict(Counter(str(round(x,8)) for x in scores[2:,0]))
    result['TGA_par_cible']={x:float(scores[j+2,0]) for j,(i,x,s) in enumerate(examples) if i==14}
    assert len(result['scores_distincts'])==17
    for label,check in [('TGA',lambda i,x,s:i==14),('stop',lambda i,x,s:STANDARD[i]=='*'),('global',lambda *t:True)]:
        ids=[j for j,e in enumerate(examples) if check(*e)]
        best=max(scores[j+2,0] for j in ids)
        result[label]=dict(n=len(ids),higher_or_equal=sum(int(scores[j+2,0]>=scores[1,0]-1e-9) for j in ids),
            best=float(best),settings=[COD[examples[j][0]]+'>'+examples[j][1] for j in ids if scores[j+2,0]>=best-1.e-9],
            next_best=max(float(scores[j+2,0]) for j in ids if scores[j+2,0]<best-1e-9))
    print(result,flush=True)
    (out/'voisinage2017.json').write_text(json.dumps(result,indent=2))
    if not (out/'bandes2017.bin').exists():return
    l,r,ind,inv=factorisation()
    raw=np.fromfile(out/'bandes2017.bin',dtype=np.float64)
    up=raw[:1440]
    down=raw[1440:].reshape(12,len(l),3)
    rng=np.random.default_rng(14032017)
    a=np.r_[0,rng.integers(len(l),size=999)]
    b=np.r_[0,rng.integers(len(r),size=999)]
    perm=l[a]+r[b]
    tab=np.array(list(AA))
    codes=[]
    for p in perm:
        s=''.join(tab[p[IDX]])
        codes.extend(s[:14]+AA[p[AA.index(c)]]+s[15:] for c in '*CWG')
    direct=compute(codes)[:,0].reshape(-1,4)
    assert np.allclose(direct[:,:3],up[b,None]+down[inv[b],a],atol=1.e-9,rtol=0)
    assert np.array_equal(direct[:,0],direct[:,3])
    print("4000 calculs directs validés")
if __name__=='__main__':test()
