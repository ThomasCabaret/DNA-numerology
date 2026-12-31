"""Estimer la sélection du meilleur voisin sans exiger d'égalité arithmétique."""
from check2017 import *
from scipy.stats import beta
def ctrl():
    rng=np.random.default_rng(20261231)
    res={}
    for k in ['tMS','MS']:
        p=np.load(out/(k+'_temoins.npy'),mmap_mode='r')
        rows=rng.choice(len(p),100000,replace=False)
        z=[]
        for start in range(0,len(rows),5000):
            b=p[rows[start:start+5000]]
            codes=[''.join(t) for t in np.array(list(AA))[b[:,IDX]]]
            path=out/'lot2017.bin'
            subprocess.run([str(out/'voisins2017.exe'),str(path)],input='\n'.join(codes)+'\n',text=True,check=True)
            data=np.fromfile(path,dtype=np.float64).reshape(-1,1240)
            assert len(data)==len(codes)
            for i,s in enumerate(codes):
                # Tous les codons qui précèdent TGA sauf ceux d'acides aminés uniques
                # (ici, aucun) ont 20 voisins, avec Stop en dernier dans AA.
                assert s[14]=='*' and all(s.count(x)>1 for x in s[:14])
                c=280+AA.index(s[12])
                w=280+AA.index(s[15])
                x=data[i]
                high=x>=30.490288468009-1e-9
                top=np.partition(x,-2)[-2:]
                z.append([high[c],high[w],high[280:300].any(),high.any(),high.sum(),top[1],top[1]-top[0],x[c]>=top[1]-1e-9])
        v=np.array(z)
        a,b,c,d,e,f,g,h=v.T
        n=len(a)
        def ci(k):return [float(beta.ppf(.025,k,n-k+1)),float(beta.ppf(.975,k+1,n-k))]
        res[k]=dict(n=n,TGY=int(a.sum()),TGG=int(b.sum()),TGA=int(c.sum()),tous=int(d.sum()),
            ajout=int((d-a).sum()),hors_TGA=int((d-c).sum()),IC_tous=ci(d.sum()),IC_ajout=ci((d-a).sum()),
            TGY_max=int(h.sum()),unique=int((g>1.e-9).sum()),hits_uniques=int((e==1).sum()),
            ecart=int((g>=13.5098131483-1.e-9).sum()),deux_criteres=int(((g>=13.5098131483-1.e-9)&(d>0)).sum()),
            quantiles=np.quantile(f,[.5,.9,.99,.999,1]).tolist())
        print(k,res[k],flush=True)
        np.savez_compressed(out/(k+'_controle2017.npz'),lignes=rows,mesures=v)
    (out/'controle2017.json').write_text(json.dumps(res,indent=2))
if __name__=='__main__':ctrl()
