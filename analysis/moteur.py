"""Moteur de balances. Unité commune, choix du meilleur ensemble de rang maximal."""
from temoins import sample,root
from audit import AA, COD, STANDARD, SERIES, IDX, DEG, IDENTITY
from perimetre import W, FIXED, UNITS, WIDE
from itertools import combinations,product
import numpy as np
from functools import lru_cache
import json

# Tests sur groupes de bases binaires, avec T pour désigner chaque bipartition une seule fois.
BINARY=('TC','TA','TG')
def grammar(include_figures=True):
    rows=[]; names=[]
    def add(row,name):
        if not any(row[j]!=row[k] for j,k in combinations(range(20),2) if DEG[j]==DEG[k]):
            return
        if not any(np.array_equal(row,old) or np.array_equal(-row,old) for old in rows):
            rows.append(row)
            names.append(name)
    for k,j in enumerate(W if include_figures else []):
        family=next(n for n,ids in enumerate(WIDE) if k in ids)
        add(j,'fig'+['5a','5b','8a','8b'][family]+'-'+str(k))
    sections=[len(rows)]
    for ext in (False,True):
        for label,seq in [('codons',list(zip(COD,STANDARD))),('series',SERIES)]:
            keys=[(i,x) for i in range(len(seq[0][0])) for x in BINARY]
            pred={(i,x):np.array([c[i] in x for c,a in seq]) for i,x in keys}
            def counts(h):
                return np.bincount([AA.index(a) for (_,a),v in zip(seq,h) if v and a!='*'],minlength=len(AA))
            def group(h,tag):
                x,y=counts(h),counts(~h)
                add(np.r_[x-y,0],label+' '+tag+' vs complement')
                for t,sign in [(x,'+'),(y,'-')]:
                    add(np.r_[t,-t.sum()],label+' '+tag+' '+sign+' vs blocs')
            if not ext:
                for i,x in keys: group(pred[i,x],str(i+1)+x)
            for (i,x),(j,y) in combinations(keys,2):
                if i==j or ((x!=y) and not ext): continue
                tag=str(i+1)+x+' '+str(j+1)+y
                a,b=pred[i,x],pred[j,y]
                if ext:
                    group(a^b,tag+' XOR')
                if (x==y) != ext:
                    add(np.r_[counts(a&b)-counts(~a&~b),0],label+' '+tag+' ++ vs --')
                    add(np.r_[counts(a&~b)-counts(~a&b),0],label+' '+tag+' +- vs -+')
        sections.append(len(rows))
    return np.array(rows,dtype=np.int32),names,sections

M,NAMES,ENDS=grammar()
# À grandeur fixée, la somme d'une classe de dégénérescence reste constante
# entre permutations. Quotient par ces directions constantes.
DIFF=np.column_stack([M[:,j]-M[:,k] for j,k in combinations(range(20),2) if DEG[j]==DEG[k]])
assert np.all(np.any(DIFF!=0,axis=1))
@lru_cache(maxsize=150000)
def rank(key):
    if len(key)<2: return len(key)
    return int(np.linalg.matrix_rank(DIFF[list(key)]))

def evaluate(p,unit):
    v=unit[p]
    # Accélération BLAS. Entiers de petite taille, toutes les sommes sont exactes en float32.
    assert abs(M).sum(1).max()*130<2**24
    return (v.astype('f')@M[:,:21].T.astype('f'))==(-unit[-1]*M[:,21])

def best_scores(hits):
    row,col=np.nonzero(hits)
    cut=np.r_[0,np.flatnonzero(np.diff(row))+1,len(row)]
    out=np.zeros((len(hits),len(ENDS)),np.uint8)
    if len(row):
        count=np.diff(cut)
        # Cas usuel, une seule égalité vérifiée
        pos=cut[:-1][count==1]
        out[row[pos]]=col[pos,None]<ENDS
        for i,k in zip(cut[:-1][count>1],cut[1:][count>1]):
            which=tuple(col[i:k].tolist())
            out[row[i]]=[rank(tuple(j for j in which if j<lim)) for lim in ENDS]
    return out

def report(scores,keep):
    out=[]
    for col in range(len(ENDS)):
        counts=[]
        for data in (scores[:,0,col],scores[:,:,col].max(axis=1)):
            ref=int(data[0]); hist=np.bincount(data[keep]).tolist()
            counts.append(dict(hist=hist,standard=ref,at_least=sum(hist[ref:]),above=sum(hist[ref+1:])))
        out.append(dict(n_tests=ENDS[col],nucleons=counts[0],best_unit=counts[1]))
    return out

def score_batch(p):
    return np.stack([best_scores(evaluate(p,unit)) for unit in UNITS],axis=1)

if __name__=='__main__':
    data=dict(tests=NAMES,limits=ENDS,standard=[])
    for unit in UNITS:
        hits=evaluate(IDENTITY[None,:],unit)
        data['standard'].append([NAMES[i] for i in np.flatnonzero(hits[0])])
    print(ENDS,data['standard'],score_batch(IDENTITY[None,:]),flush=True)
    for key in ['tMS','MS']:
        p,s=sample(key)
        scores=np.zeros((len(p),3,len(ENDS)),np.uint8)
        for start in range(0,len(p),32768):
            scores[start:start+32768]=score_batch(p[start:start+32768])
        data[key]=dict(strict=report(scores,s),wide=report(scores,slice(None)))
        chosen=np.argmax(scores[:,:,-1].max(1))
        data[key]['max_code']=''.join(AA[z] for z in p[chosen,IDX])
        data[key]['max_index']=int(chosen)
        print(key,data[key],flush=True)
        np.savez_compressed(root/(key+'_rang.npz'),scores=scores)
        (root/'rangs.json').write_text(json.dumps(data,indent=2),encoding='utf8')
