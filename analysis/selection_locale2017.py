"""Sélection locale du meilleur dessin, conditionnellement à la réussite arithmétique."""
from check2017 import *
def tests():
    groups={}
    for k in ['tMS','MS']:
        p=np.load(out/(k+'_temoins.npy'),mmap_mode='r')
        ar=np.load(out/(k+'_rang.npz'))['scores'][:,:,-1]
        ok=ar.max(1)>=4
        groups[k]=(np.array(list(AA))[p[ok][:,IDX]],np.where(ok)[0],ar[ok])
    return groups
def run():
    groups=tests()
    codes=[''.join(t) for tables,ids,ar in groups.values() for t in tables]
    subprocess.run([str(out/'voisins2017.exe')],input='\n'.join(codes)+'\n',text=True,check=True)
    stats(groups)
def stats(groups):
    data=np.memmap(out/'voisins2017.bin',dtype=np.float64,mode='r').reshape(-1,1240)
    ref=30.490288468009
    j=0
    results={}
    for k,(tables,ids,ar) in groups.items():
        scores=data[j:j+len(ids)]
        j+=len(ids)
        for i in [0,len(ids)//2,len(ids)-1]:
            s=''.join(tables[i])
            direct=compute([s[:q]+a+s[q+1:] for q in range(64) if s.count(s[q])>1 for a in AA if a!=s[q]])
            assert np.allclose(scores[i],direct[:,0],rtol=0,atol=1.e-9)
        assert abs(scores[0].max()-ref)<1.e-9
        top=np.partition(scores,-2,axis=1)[:,-2:]
        best=top[:,1]
        gap=best-top[:,0]
        hits=best>=ref-1.e-9
        z=dict(n=len(ids),succes=int(hits.sum()),strictement_superieur=int((best>ref+1.e-9).sum()),
            succes_nucleons=int((hits&(ar[:,0]>=4)).sum()),optimum_unique=int((gap>1.e-9).sum()),
            ecart_reel=float(gap[0]),ecart_au_moins_egal=int((gap>=gap[0]-1.e-9).sum()),
            deux_criteres=int((hits&(gap>=gap[0]-1.e-9)).sum()),
            quantiles=np.quantile(best,[.5,.9,.99,.999,1]).tolist())
        details=[]
        step=np.zeros((len(ids),3),bool)
        for i in np.flatnonzero(hits):
            s=''.join(tables[i])
            edits=[(q,a) for q in range(64) if s.count(s[q])>1 for a in AA if a!=s[q]]
            wins=[edits[r] for r in np.flatnonzero(scores[i]>=ref-1.e-9)]
            step[i]=[any(q==14 for q,a in wins),any(s[q]=='*' for q,a in wins),any(q==14 and a==s[12] for q,a in wins)]
            q,a=edits[scores[i].argmax()]
            details.append(dict(index=int(ids[i]),table=s,score=float(best[i]),second=float(top[i,0]),
                arith=ar[i].tolist(),changement=COD[q]+'>'+a,nb=len(wins)))
        z['TGA'],z['stop'],z['TGA_TGY']=map(int,step.sum(0))
        assert z['TGA_TGY']==json.loads((out/'euplotide.json').read_text())[k]['large']['euplotide']['joint_C']
        print(k,z,flush=True)
        z['details']=details
        results[k]=z
    assert j==len(data)
    (out/'selection_locale2017.json').write_text(json.dumps(results,indent=2))
if __name__=='__main__':run()
