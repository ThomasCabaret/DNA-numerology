"""Dénombrements graphiques et combinaisons conditionnelles."""
from euplotide import *
from math import comb
from scipy.stats import beta
def indices(p,table,slots):
    # Injection en base 32, au plus 11 chiffres.
    assert len(slots)<=11
    def keys(x):
        return x[:,slots].astype(np.int64)@(32**np.arange(len(slots)))
    z=keys(table)
    order=z.argsort()
    a=keys(p)
    pos=order[np.searchsorted(z[order],a)]
    assert np.array_equal(a,z[pos])
    return pos

def count():
    l,r,ind,inv=factorisation()
    raw=np.fromfile(out/'bandes2017.bin',dtype=np.float64)
    up=raw[:1440]
    down=raw[1440:].reshape(12,len(l),3)
    assert np.isfinite(raw).all()
    ref=up[0]+down[0,0]
    assert abs(ref[1]-30.490288468009)<1e-8 and abs(ref[0]-14.059948165219)<1e-8
    print(up[0],down[0,0],ref,flush=True)
    threshold=ref[1]-1e-9
    names=['standard','euplotide','trp','libre']
    allcodes={name:dict(seuil_C=0,seuil_propre=0,maximum=-1) for name in names}
    for t in range(12):
        top=up[inv==t]
        for j,name in enumerate(names):
            vals=np.sort(down[t,:,j] if j<3 else down[t].max(1))
            h=allcodes[name]
            h['seuil_C']+=int((len(vals)-np.searchsorted(vals,threshold-top)).sum())
            target=ref[j] if j<3 else max(ref)
            h['seuil_propre']+=int((len(vals)-np.searchsorted(vals,target-1e-9-top)).sum())
            h['maximum']=max(h['maximum'],float(vals[-1]+top.max()))
    results=dict(bande_haute=float(up[0]),scores=ref.tolist(),complet=allcodes,n=len(l)*len(r))
    print(allcodes,flush=True)
    for k in ['tMS','MS']:
        p,s=sample(k)
        ar=np.load(out/(k+'_rang.npz'))['scores'][:,:,-1]
        scores=np.empty((len(p),3))
        for i in range(0,len(p),150000):
            b=p[i:i+150000]
            a=indices(b,l,np.where(DEG==2)[0])
            c=indices(b,r,np.where((DEG!=2)&(DEG!=3))[0])
            assert np.array_equal(b,l[a]+r[c])
            scores[i:i+len(b)]=up[c,None]+down[inv[c],a]
        assert np.allclose(scores[0],ref)
        results[k]={}
        for label,mask in [('strict',s),('large',slice(None))]:
            x=scores[mask]
            a=ar[mask].max(1)
            ok=a>=4
            z=dict(n=len(x),arith=int(ok.sum()))
            for j,name in enumerate(names):
                g=x[:,j] if j<3 else x.max(1)
                hits=g>=threshold
                own=g>=g[0]-1e-9
                bins=np.unique(np.round(g,8),return_inverse=True)[1].ravel().astype(np.int32)
                ranks,_=calibrated(a,bins)
                z[name]=dict(seuil_C=int(hits.sum()),seuil_propre=int(own.sum()),
                    joint_C=int((hits&ok).sum()),joint_propre=int((own&ok).sum()),
                    nucleons_C=int((hits&(ar[mask,0]>=4)).sum()),rang=int(ranks[0]),
                    quantiles=np.quantile(g,[.5,.9,.99,.999,1]).tolist())
            z['C_meilleur_strict']=int((x[:,1]>x[:,[0,2]].max(1)+1e-9).sum())
            z['C_meilleur_large']=int((x[:,1]>=x.max(1)-1e-9).sum())
            z['repartition']={str(j):int(((x>=threshold)@[1,2,4]==j).sum()) for j in range(8)}
            results[k][label]=z
            print(k,label,z['libre'],flush=True)
        del scores,x,g
    (out/'euplotide.json').write_text(json.dumps(results,indent=2))

def structure():
    stats=[]
    for ps,pw,pm in [(.9,.1,.5),(15/160,17/160,79/160),(143/160,17/160,79/160)]:
        def binom(n,p,k):return comb(n,k)*p**k*(1-p)**(n-k)
        prob=np.zeros((5,17))
        for i in range(5):
            for j in range(5):
                for k in range(9):
                    if i+j+k<=11:
                        prob[i,i+j+k]+=binom(4,ps,i)*binom(4,pw,j)*binom(8,pm,k)
        keep=prob.sum()
        prob/=keep
        stats.append(dict(acceptation=keep,fortes_entieres=float(prob.sum(1)@np.arange(5)),
                 toutes_fortes=prob[4].sum(),entieres=float(prob.sum(0)@np.arange(17)),
                 huit=prob[:,8].sum()))
    return stats

def sim(jobs):
    data=np.loadtxt(out/'essais2017.txt',dtype=int)
    data=data[np.argsort(data[:,0])]
    data=data[data[:,0]<jobs*3]
    assert np.array_equal(data[:,0],np.arange(jobs*3))
    stats=structure()
    for model,z in enumerate(stats):
        table=data[model::3,1:]
        n=len(table)*100000
        k,w,c,d,t,h,m,b=map(int,table.sum(0))
        assert abs(t/n-z['entieres'])<.01 and abs(h/n-z['huit'])<.004
        z.update(n=n,score=k,arrondi=w,score25=c,score20=d,entieres_mc=t/n,huit_mc=h/n,
                 ic95=[beta.ppf(.025,k,n-k+1) if k else 0,beta.ppf(.975,k+1,n-k)],
                 n_sensibilite=min(1000000,n),initial=int(table[:10,0].sum()),miroirs=m,centre=b)
    (out/'comparaison2017.json').write_text(json.dumps(stats,indent=2))
    print(stats)
if __name__=='__main__':
    import sys
    if len(sys.argv)>1: sim(int(sys.argv[1]))
    else: count()
