"""Adaptateur minimal de la source publique de Makukov (2017), sans Qt."""
from pathlib import Path
import hashlib, tarfile, subprocess
out=Path('output')
archive=Path('references')/'GenCodeGenerator.tar.bz2'
assert hashlib.sha256(archive.read_bytes()).hexdigest()=='a82a5a119a31e04cc0b60e83537b29bad9af374bb7b91374a03bcc855126fbc5'
with tarfile.open(archive) as t:
    def source(name):
        m,=[m for m in t if Path(m.name).name==name]
        return t.extractfile(m).read().decode().splitlines()
    h=source('gencodegenerator.h')
    cpp=source('gencodegenerator.cpp')
def lines(i,j):
    return '\n'.join(cpp[i-1:j])+'\n'
body=lines(26,203)+lines(664,686)+lines(830,905)+lines(924,1740)+lines(1931,1951)
head='\n'.join(l for l in h if not l.startswith('#include')).replace('private:', 'public:')
body=body.replace('mirror_score = max_score;', 'mirror_score = max_score; if (mirrors) return mirror_score;')
body=body.replace('k == (L / 2) + 1','k == (L / 2) + (center ? 0 : 1)')
adapter=r"""
#include <bits/stdc++.h>
using namespace std;
template<class T> struct QList:vector<T>{
    int size()const{return vector<T>::size();}
    int count(const T& t)const{return std::count(this->begin(),this->end(),t);}
    void removeAt(int i){this->erase(this->begin()+i);}
};
template<class T>using QVector=QList<T>;
template<class T,class U>using QMap=map<T,U>;
using QString=string;
#define qSort std::sort
thread_local mt19937 rng;
thread_local uniform_real_distribution<> uniform_distr(0,1);
thread_local bool mirrors=false,center=false;
"""
(out/'adapt2017.h').write_text(adapter+head+'\nQString GeneticCode::decode_sym(int){return {};}\n'+body)
subprocess.run(['g++','-std=c++17','-O3','-fopenmp','analysis/native/audit2017.cpp','-o',str(out/'audit2017.exe')],check=True)
