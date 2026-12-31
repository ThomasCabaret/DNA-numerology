"""Modifications isolées du score sur le même ensemble arithmétique."""
from selection_locale2017 import *
def verify():
    groups=tests()
    codes=[''.join(t) for tables,ids,ar in groups.values() for t in tables]
    res={}
    for mode,name in enumerate(['source','miroirs','centre']):
        path=out/('sensibilite2017.bin' if mode else 'voisins2017.bin')
        if mode:
            subprocess.run([str(out/'voisins2017.exe'),str(path),str(mode)],input='\n'.join(codes)+'\n',text=True,check=True)
        data=np.memmap(path,dtype=np.float64,mode='r').reshape(-1,1240)
        res[name]={}
        j=0
        for k,(tables,ids,ar) in groups.items():
            x=data[j:j+len(ids)]
            for i in [0,len(ids)-1]:
                s=codes[i+j]
                direct=compute([s[:q]+a+s[q+1:] for q in range(64) if s.count(s[q])>1 for a in AA if a!=s[q]])
                assert np.allclose(x[i],direct[:,[0,4,5][mode]],atol=1.e-9,rtol=0)
            j+=len(ids)
            best=x.max(1)
            assert abs(best[0]-30.490288468009)<1e-9
            choice=280+np.array([AA.index(t[12]) for t in tables])
            fixed=x[np.arange(len(x)),choice]
            uniq=(x>=best[:,None]-1e-9).sum(1)==1
            where=x.argmax(1)
            assert ((where[uniq]>=280)&(where[uniq]<300)).all()
            hits=best>=best[0]-1e-9
            res[name][k]=dict(fixe=int((fixed>=best[0]-1e-9).sum()),libre=int(hits.sum()),
                nucleons=int((hits&(ar[:,0]>=4)).sum()),uniques=int(uniq.sum()),
                optimum_unique_par_cible=dict(Counter(t[12] if c==a else 'autre' for t,c,a,u in zip(tables,choice,where,uniq) if u)),
                optima_TGY=int((uniq&(where==choice)).sum()),indices=ids[hits].tolist())
        print(name,res[name],flush=True)
        del x,data
    (out/'sensibilite2017.json').write_text(json.dumps(res,indent=2))
if __name__=='__main__':verify()
