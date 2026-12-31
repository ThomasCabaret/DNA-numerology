// Recalcul direct a partir de chaque table TCAG. Aucune factorisation.
#define main essais_source
#include "audit2017.cpp"
#undef main
int main(){
    GeneticCode x;
    string s;
    while(cin>>s){
        if(s.size()!=64)return 1;
        x.blocks.clear();
        for(int i=0;i<16;i++){
            string row=s.substr(4*i,4);
            for(char a:alphabet){
                int n=count(row.begin(),row.end(),a);
                if(!n)continue;
                Block b{};
                b.n1=i/4; b.n2=i%4; b.b3=" GYHN"[n];
                b.aa.nc=mass[alphabet.find(a)];
                x.blocks.push_back(b);
            }
        }
        x.generate_block_groups();
        cout<<setprecision(15)<<evaluate(x)<<" "<<x.score_1<<" "<<x.score_3_1<<" "<<x.score_3_2<<" "<<evaluate(x,1)<<" "<<evaluate(x,2)<<"\n";
    }
    return 0;
}
