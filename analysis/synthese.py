"""Dénombrement de l'intersection avant filtrage biologique et test de sensibilité."""
from ideogrammes import arrange,score_rows,combine,measure
from temoins import sample,root
from robustesse import matrix,neighbors,PR
from audit import AA,MASS,IDX,IDENTITY,S,T,balances,STANDARD
from exact import factors
from moteur import score_batch
from elegance import distribution
import numpy as np
import json

def selected():
    # Factorisation des 522 547 200 codes. La séquence courte ne dépend pas des
    # permutations des doublets ni des singulets. La longue ignore les quadruplets.
    l,r,*_=factors()
    for j in range(6):
        right=r[j::6]
        short=score_rows(arrange(l[0]+right[:120])[0])
        uq,back=np.unique(np.column_stack([short[0],short[1],short[2]]),axis=0,return_inverse=True)
        for k in (0,120):
            for start in range(0,len(l),50000):
                left=l[start:start+50000]
                _,v,tie=arrange(left+right[k])
                _,v2,_=arrange(left+right[k],True)
                long=score_rows(v)
                other=score_rows(v2)
                for idx,z in enumerate(uq):
                    a=(z[0],bool(z[1]),z[None,2:])
                    s,_=combine(a,long,tie)
                    t,_=combine(a,other,tie)
                    good=left[np.maximum(s,t)>=208]
                    if len(good):
                        rhs=right[k+np.flatnonzero(back.ravel()==idx)]
                        yield (good[:,None,:]+rhs[None,:,:]).reshape(-1,21)

def totals(rank,mask,sym,strict):
    return dict(n=int(mask.sum()),nucleons=int(((rank[:,0,-1]>=4)&mask).sum()),
                any_unit=int(((rank[:,:,-1].max(1)>=4)&mask).sum()),
                plus_sym=int(((rank[:,:,-1].max(1)>=4)&mask&(sym>=8)).sum()),
                strict_tie=int(((rank[:,:,-1].max(1)>=4)&mask&strict).sum()))

def full():
    p=np.concatenate(list(selected()))
    assert len(p)==891584
    q=np.concatenate([measure(p[i:i+50000]) for i in range(0,len(p),50000)])
    assert np.all(q[:,1]>=208)
    assert (q[:,0]>=208).sum()==737056
    a,b=balances(p)
    fixed=(a==b).all(1)
    rank=np.concatenate([score_batch(p[i:i+40000]) for i in range(0,len(p),40000)])
    _,sym=distribution(p,np.zeros(len(p),bool))
    out=totals(rank,np.ones(len(p),bool),sym['either_packet'],q[:,0]>=208)
    out.update(denom=522547200,fixed=int(fixed.sum()))
    for key in ['tMS','MS']:
        m=matrix(neighbors(key=='tMS'))
        v=PR[p]
        c=((v@m)*v).sum(1)
        ref=json.loads((root/'robustesse.json').read_text())[key]
        d=json.loads((root/'ideogrammes.json').read_text())[key]
        for tag,k in [('strict',0),('wide',1)]:
            hit=c<=PR@m@PR+k*ref['sd']*ref['unit']
            res=totals(rank,hit,sym['either_packet'],q[:,0]>=208)
            assert all(res[x]==d[tag][y] for x,y in [('n','best_tie'),('nucleons','nucleons_ideo'),('any_unit','best_unit_ideo'),('plus_sym','all')])
            res['denom']=d[tag]['n']
            out[key+'_'+tag]=res
    return out

def mass_filter(key):
    p,s=sample(key)
    m=matrix(neighbors(key=='tMS'))
    # Les différences de masse totale sont identiques aux différences des chaînes corrigées.
    ref=MASS@m@MASS
    keep=np.zeros(len(p),bool)
    for i in range(0,len(p),50000):
        v=MASS[p[i:i+50000]].astype(np.int64)
        keep[i:i+len(v)]=((v@m)*v).sum(1)<=ref
    r=np.load(root/(key+'_rang.npz'))['scores']
    q=np.load(root/(key+'_ideo.npz'))['scores'][:,1]>=208
    g=np.load(root/(key+'_sym.npz'))['either_packet']>=8
    a=r[:,:,-1].max(1)>=4
    return {label:dict(n=int(h.sum()),rank=int((a&h).sum()),ideo=int((q&h).sum()),
                both=int((q&a&h).sum()),all_three=int((a&g&q&h).sum()))
            for label,h in [('wide',keep),('strict',keep&s)]}

def conventions():
    # Proline réelle 42/73. Puis un seul déplacement formel entre chaîne et squelette.
    out={}
    a,b=balances(IDENTITY[None,:])
    for option in ['natural']+[x+y for x in ('-','+') for y in AA[:-1]]:
        delta=(IDENTITY==AA.index('P')).astype(int)
        if option!='natural':
            delta[AA.index(option[1])]+=1 if option[0]=='+' else -1
        diff=(a-b)[0]+(S-T)@delta
        diff[2:5]=((S+T)@delta)[2:5]
        diff[6]=0
        out[option]=dict(differences=diff.tolist(),score=int((diff==0).sum()))
    assert out['-P']['score']==7
    return out

if __name__=='__main__':
    data=dict(conventions=conventions())
    print(data['conventions']['natural'],flush=True)
    data['intersection']=full()
    print(data['intersection'],flush=True)
    data['mass']={k:mass_filter(k) for k in ['tMS','MS']}
    print(data['mass'],flush=True)
    (root/'synthese.json').write_text(json.dumps(data,indent=2),encoding='utf8')
