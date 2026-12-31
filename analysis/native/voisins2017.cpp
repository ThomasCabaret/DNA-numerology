#define main essais_source
#include "audit2017.cpp"
#undef main
// Score de chaque voisin. Les changements a l'interieur d'un meme bloc sont
// equivalents. Un nouveau singleton n'intervient que par son ordre et ses ex aequo.
int main(int argc,char** argv){
    const int mode=argc>2?atoi(argv[2]):0;
    vector<string> tables;
    string s;
    while(cin>>s)tables.push_back(s);
    vector<array<double,1240>> data(tables.size());
    #pragma omp parallel num_threads(8)
    {
        GeneticCode g;
        #pragma omp for schedule(dynamic,32)
        for(int i=0;i<int(tables.size());i++){
            int n[16][21]={}, deg[21]={}, pos[64];
            for(int j=0;j<64;j++){
                pos[j]=alphabet.find(tables[i][j]);deg[pos[j]]++;n[j/4][pos[j]]++;
            }
            int q=0;
            double cache[16][21][21]={};
            bool ready[16][21]={};
            for(int j=0;j<64;j++){
                int a=pos[j],u=j/4;
                if(deg[a]==1)continue;
                double* score=cache[u][a];
                if(!ready[u][a]){
                    n[u][a]--;
                    vector<int> singles;
                    for(int v=0;v<16;v++)for(int t=0;t<21;t++)if(n[v][t]==1)singles.push_back(mass[t]);
                    map<int,double> memo;
                    for(int b=0;b<21;b++)if(b!=a){
                        int key=0;
                        if(n[u][b]==0)for(int m:singles)key+=(mass[b]>m)*2+(mass[b]==m);
                        else key=100+b;
                        auto it=memo.find(key);
                        if(it==memo.end()){
                            n[u][b]++;
                            g.blocks.clear();
                            for(int v=0;v<16;v++)for(int t=0;t<21;t++)if(n[v][t]){
                                Block z{};z.n1=v/4;z.n2=v%4;z.b3=" GYHN"[n[v][t]];
                                z.aa.nc=mass[t];g.blocks.push_back(z);
                            }
                            g.generate_block_groups();
                            score[b]=memo[key]=evaluate(g,mode);
                            n[u][b]--;
                        }else score[b]=it->second;
                    }
                    n[u][a]++;ready[u][a]=true;
                }
                for(int b=0;b<21;b++)if(b!=a)data[i][q++]=score[b];
            }
            if(q!=1240)abort();
        }
    }
    ofstream dest(argc>1 ? argv[1] : "output/voisins2017.bin",ios::binary);
    dest.write((char*)data.data(),data.size()*sizeof(data[0]));
}
