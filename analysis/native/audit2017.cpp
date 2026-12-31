// Compilation avec python analysis/compile2017.py. Fonctions originales dans adapt2017.h.
#include "../../output/adapt2017.h"
const string alphabet="GASPVTCILNDQKEMHFRYW*";
const int mass[]={1,15,31,41,43,45,47,57,57,58,59,72,72,73,75,81,91,100,107,130,0};
QList<AminoAcid> aa(){
    QList<AminoAcid> x;
    for(char a:string("GASPVTCLINDQKEMHFRYW*")) x.push_back({a,0,mass[alphabet.find(a)],74});
    return x;
}
void article(GeneticCode& g){
    do{
        g.blocks.clear();
        for(int i=0;i<4;i++)for(int j=0;j<4;j++){
            Block b{}; b.n1=i;b.n2=j;
            int p=g.is_box_strong(i,j)?1:g.is_box_weak(i,j)?9:5;
            if(g.my_rand(10)>=p){b.b3='N';g.blocks.push_back(b);}
            else{
                bool eq=g.my_rand(10)<9;
                b.b3=eq?'Y':'H'; g.blocks.push_back(b);
                b.b3=eq?'R':'G'; g.blocks.push_back(b);
            }
        }
    }while(g.blocks.size()<21);
}
double evaluate(GeneticCode& g,int mode=0){
    mirrors=mode==1;center=mode==2;
    double s=g.get_score();
    mirrors=center=false;return s;
}
int main(int argc,char** argv){
    GeneticCode g;
    g.take_aa_list(aa());
    g.symmetrized_code();
    double ref=evaluate(g);
    cerr<<setprecision(14)<<"euplotide "<<ref<<" miroirs "<<evaluate(g,1);
    g.standard_code();cerr<<" standard "<<evaluate(g)<<endl;
    if(argc==1)return 0;
    int jobs=atoi(argv[1]);
    // Lots independants pour la reproductibilite, colonnes cumulatives par seuil.
    #pragma omp parallel for schedule(dynamic) num_threads(10)
    for(int q=0;q<3*jobs;q++){
        int model=q%3;
        GeneticCode x;
        x.take_aa_list(aa());
        rng.seed(170703382+q);
        int hits[8]={};
        for(int k=0;k<100000;k++){
            if(model==0)article(x);else x.create_block_structure(21,model==1?.9:.1,.1);
            x.populate_blocks();
            double s=evaluate(x);
            hits[0]+=s>=ref-1e-9;hits[1]+=s>=30.5;hits[2]+=s>=25;hits[3]+=s>=20;
            hits[4]+=x.blocks_N.size();
            hits[5]+=x.blocks_N.size()==8;
            // Une symetrie miroir est aussi acceptee par le score complet.
            // La penalite des ex aequo interdit cependant de filtrer sur ce dernier.
            if(q/3<10){
                hits[6]+=evaluate(x,1)>=ref-1e-9;
                hits[7]+=evaluate(x,2)>=ref-1e-9;
            }
        }
        #pragma omp critical
        {cout<<q;for(int a:hits)cout<<" "<<a;cout<<endl;}
    }
    return 0;
}
