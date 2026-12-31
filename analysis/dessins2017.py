"""Dessins distincts. Les ex aequo restent groupés dans la signature."""
from check2017 import *
from collections import defaultdict
def graph(s):
    assert s[12]==s[13]
    s=s[:14]+s[12]+s[15:]
    size=Counter((c[:2],a) for c,a in zip(COD,s))
    groups=defaultdict(list)
    for (codon,a),n in size.items():
        groups[(-n,int(MASS[AA.index(a)]))].append(codon)
    shapes=tuple((d,tuple(sorted(groups[d,m]))) for d,m in sorted(groups))
    return shapes,s

def verify():
    res={}
    z=json.loads((out/'selection_locale2017.json').read_text())
    for k,obj in z.items():
        motifs=defaultdict(list)
        for w in obj['details']:
            shape,s=graph(w['table'])
            assert w['changement']=='TGA>'+s[14] and w['nb']==1
            motifs[shape].append(w['index'])
        res[k]=[dict(groupes=shape,indices=ids) for shape,ids in motifs.items()]
        print(k,len(motifs),list(motifs.values()))
        nucl=[w for w in obj['details'] if w['arith'][0]>=4]
        assert len(nucl)==2 and len({graph(w['table'])[0] for w in nucl})==1
        assert nucl[1]['table']==STANDARD.translate(str.maketrans('QK','KQ'))
        for w in [obj['details'][0],max(obj['details'],key=lambda x:x['score'])]:
            shape,s=graph(w['table'])
            seq=[c for d,cs in shape for c in cs]
            print(w['index'],compute([s,s])[0])
            for seq2 in (seq[:8],seq[8:]):
                for p in (0,1): print(''.join(c[p] for c in seq2))
            print(shape)
    (out/'dessins2017.json').write_text(json.dumps(res,indent=2))
if __name__=='__main__':verify()
