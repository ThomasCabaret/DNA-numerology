"""Mêmes recherches graphiques pour chaque code, y compris le standard."""
from temoins import sample,root
from ideogrammes import SLOTS,BASES
from perimetre import UNITS
from audit import IDENTITY
import numpy as np
from numba import njit,prange,set_num_threads,get_num_threads
from itertools import permutations
import time,sys
set_num_threads(min(8,get_num_threads()))
SLOT=np.concatenate(SLOTS)
LET=np.concatenate(BASES).astype(np.int32)
CLASS=np.repeat(np.arange(4),[8,2,12,2])
CUTS=np.stack([((LET[:,col]==0)|(LET[:,col]==x)) for col in (0,1) for x in (1,2,3)])
P=np.array([0,8,10,22,24])
# Une bande seule (classe 4 ou 2), suivie des trois autres classes.
PLANS=[(0,1,2,3),(0,3,2,1),(2,0,1,3)]
PLANS.extend([(g,)+z for g in (0,2) for z in permutations([i for i in range(4) if i!=g]) if (g,)+z not in PLANS])
ORD=np.array([np.concatenate([np.arange(P[g],P[g+1]) for g in plan]) for plan in PLANS])
LAYOUTS=[('class',0),('class',1),('class',2)]+[('cut',i) for i in range(6)]+[('class',i) for i in range(3,12)]+[('cut',i+6) for i in range(6)]
# Deux bits par géométrie, comme dans ideogrammes.py.
LOOK=np.array([2 if x.bit_count()==1 else 1 if x.bit_count()==2 and x&1 else 0 for x in range(16)],np.int32)
BINARY=np.array([x.bit_count()<=2 for x in range(16)])

@njit(inline='always')
def band(seq,lo,hi):
    length=hi-lo
    h=length//2
    pts=0
    blank=False
    for pos in range(2):
        m=0
        t=0
        alphabet=0
        for j in range(h):
            a=LET[seq[lo+j],pos]
            b=LET[seq[hi-1-j],pos]
            c=LET[seq[lo+h+j],pos]
            m|=1<<(a^b)
            t|=1<<(a^c)
            alphabet|=(1<<a)|(1<<b)
        x=LOOK[m]
        y=LOOK[t]
        if BINARY[alphabet]:
            x=min(x,1)
            y=min(y,1)
        if x+y==0: blank=True
        pts+=h*(x+y)
    return pts,blank

@njit
def unit_scores(perm,k,ret):
    v=np.empty(24,np.int32)
    order=np.empty(24,np.int32)
    seq=np.empty(24,np.int32)
    ties=np.empty(4,np.int32)
    best=np.full(24,-10000,np.int32)
    nt=0
    # Toutes les égalités possibles dans une classe sont des paires disjointes.
    for g in range(4):
        for j in range(P[g],P[g+1]):
            v[j]=UNITS[k,perm[SLOT[j]]]
            a=j
            while a>P[g] and v[order[a-1]]>v[j]:
                order[a]=order[a-1]
                a-=1
            order[a]=j
        for j in range(P[g]+1,P[g+1]):
            if v[order[j-1]]==v[order[j]]:
                if nt>=4 or (nt>0 and ties[nt-1]+1==j): return -1
                ties[nt]=j
                nt+=1
    prev=0
    for variant in range(1<<nt):
        if variant:
            mask=variant^(variant>>1)
            delta=prev^mask
            j=0
            while delta>1:
                delta>>=1
                j+=1
            t=ties[j]
            order[t-1],order[t]=order[t],order[t-1]
            prev=mask
        for layout in range(24):
            if layout<3 or 9<=layout<18:
                plan=layout if layout<3 else layout-6
                for j in range(24):seq[j]=order[ORD[plan,j]]
                mid=8 if PLANCUT[plan]==0 else 12
                penalty=0
                for j in range(nt):
                    penalty+=mid if CLASS[ties[j]]==PLANCUT[plan] else 24-mid
            else:
                cut=layout-3 if layout<9 else layout-18
                mid=CUTLEN[cut]
                i=0
                r=mid
                for ix in range(4):
                    g=ix if layout<9 else 3-ix
                    for j in range(P[g],P[g+1]):
                        a=order[j]
                        if CUTS[cut,a]:
                            seq[i]=a
                            i+=1
                        else:
                            seq[r]=a
                            r+=1
                penalty=0
                for j in range(nt):
                    fi=CUTS[cut,order[ties[j]]]
                    se=CUTS[cut,order[ties[j]-1]]
                    if fi==se:penalty+=mid if fi else 24-mid
            s1,b1=band(seq,0,mid)
            s2,b2=band(seq,mid,24)
            score=(3*(s1+s2)-penalty)*(1 if b1 or b2 else 2)
            if score>best[layout]: best[layout]=score
    for j in range(24):ret[j]=best[j]
    return 0

PLANCUT=np.array([p[0] for p in PLANS])
CUTLEN=CUTS.sum(axis=1)
assert (CUTLEN%2==0).all()
@njit(parallel=True)
def scan(perms):
    # G0, G1, G2, G3, puis les maxima G3 par les deux autres grandeurs.
    out=np.empty((len(perms),6),np.int16)
    for i in prange(len(perms)):
        ret=np.empty(24,np.int16)
        for k in range(3):
            ok=unit_scores(perms[i],k,ret)
            if ok<0:
                out[i,3+k]=-30000
                continue
            if k==0:
                out[i,0]=ret[0]
                out[i,1]=max(ret[0],ret[1])
                out[i,2]=np.max(ret[:9])
            out[i,3+k]=np.max(ret)
    return out

def allscores(p):
    mat=np.empty((3,24),np.int16)
    for k in range(3):assert unit_scores(p,k,mat[k])==0
    return mat

if __name__=='__main__':
    print(allscores(IDENTITY),flush=True)
    for key in ('tMS','MS'):
        path=root/(key+'_grille.npy')
        p=np.load(root/(key+'_temoins.npy'),mmap_mode='r')
        prior=np.load(root/(key+'_ideo.npz'))['scores'][:,1]
        scores=np.empty((len(p),6),np.int16)
        start=time.monotonic()
        for i in range(0,len(p),100000):
            sl=slice(i,i+100000)
            score=scan(p[sl])
            assert score.min()>-1000
            assert np.array_equal(score[:,0],prior[sl])
            scores[sl]=score
            if i%1000000==0:print(key,i,len(p),round(time.monotonic()-start,1),flush=True)
        np.save(path,scores)
        print(key,scores[0],(scores>=scores[0]).sum(0),time.monotonic()-start,flush=True)
