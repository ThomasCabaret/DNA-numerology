// Memoisation exacte des deux bandes par les affectations qui les determinent.
#define main essais_source
#include "audit2017.cpp"
#undef main
void setup(GeneticCode& g,const unsigned char* p,int variant){
    // base = table standard. 1 fusionne TGA avec TGY, 2 avec TGG.
    if(variant==1) g.symmetrized_code(); else g.standard_code();
    for(auto &b:g.blocks){
        int idx=alphabet.find(b.aa.s);
        if(b.n1==0&&b.n2==3){
            if(variant==2&&b.b3=='A') b.b3='-';
            if(variant==2&&b.b3=='G') b.b3='R';
            if(variant==3&&b.b3=='A')idx=0;
        }
        b.aa.nc=mass[p[idx]];
    }
    g.generate_block_groups();
}
int main(){
    vector<unsigned char> data(21*(1440+362880+12));
    ifstream f("output/facteurs2017.bin",ios::binary);
    if(!f.read((char*)data.data(),data.size()))return 1;
    vector<double> scores(1440+3*12*362880);
    GeneticCode g;
    g.take_aa_list(aa());
    for(int i=0;i<1440;i++){
        setup(g,&data[i*21],0);
        g.get_score(); scores[i]=g.score_1;
    }
    #pragma omp parallel num_threads(6)
    {
        GeneticCode x;x.take_aa_list(aa());
        #pragma omp for schedule(dynamic,5000)
        for(int i=0;i<12*362880;i++){
            unsigned char p[21];
            for(int j=0;j<21;j++)p[j]=data[(1440+i%362880)*21+j]+data[(1440+362880+i/362880)*21+j];
            for(int v=0;v<3;v++){
                setup(x,p,v);
                if(i==0){
                    double s=evaluate(x);
                    cerr<<v<<" scores "<<setprecision(14)<<s<<" = "<<x.score_1<<" + "<<x.score_3_1<<" ou "<<x.score_3_2<<" miroirs "<<evaluate(x,1)<<" centre "<<evaluate(x,2)<<endl;
                }
                x.blocks_N.clear();
                double z=evaluate(x);
                scores[1440+3*i+v]=z;
                if(v==0&&i%1000==0){
                    setup(x,p,3);x.blocks_N.clear();
                    if(abs(z-evaluate(x))>1.e-9)abort();
                }
            }
        }
    }
    ofstream dest("output/bandes2017.bin",ios::binary);
    dest.write((char*)scores.data(),sizeof(double)*scores.size());
    return 0;
}
