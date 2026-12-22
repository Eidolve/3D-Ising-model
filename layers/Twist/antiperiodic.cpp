// Signed clusters in two independent AP boxes, or a single laterally joined AP cover.
#include "../Winding/box.hpp"

void chain(const Lattice& L,int twist,int swap,int burn,int sweeps,int id,u64 seed){
    mt19937_64 engine(seed);
    const u32 prob=llround(-expm1(-2*K)*4294967296.);
    int N=L.N;
    vector<int> spins(N),flip(2*N);
    DSU sw(2*N),overlap(N);
    if(id%2) for(auto& u:spins)u=engine()&3;
    int allowed=0;
    for(int t=-burn;t<sweeps;++t){
        sw.reset();overlap.reset();
        int wind=0;
        for(int i=0;i<N;++i){
            int si=spins[i];
            bool minus=(si==1||si==2);
            for(int k=0;k<3;++k){
                int nbr=L.v[i].nb[k], j=nbr>>3, b=nbr&7;
                bool exchange=swap&&(b==2);
                int sj=spins[j];
                if(exchange)sj=(sj>>1)|((sj&1)<<1);
                int change=si^sj^((twist&&b==1)?3:0);
                if(change==3)continue;
                u64 r=engine();
                bool ax=!(change&1)&&u32(r)<prob;
                bool ay=!(change&2)&&u32(r>>32)<prob;
                if(ax)sw.connect(i,exchange?j+N:j,0);
                if(ay)sw.connect(i+N,exchange?j:j+N,0);
                if(minus&&change==0&&(ax||ay))wind|=overlap.connect(i,j,b);
            }
        }
        if(t>=0)allowed+=!(wind&2);
        // Multiplication by a fair cluster sign keeps all occupied signed edges satisfied.
        for(int i=0;i<2*N;i+=64){
            u64 r=engine();
            for(int j=i;j<min(2*N,i+64);++j){flip[j]=r&1;r>>=1;}
        }
        for(int i=0;i<N;++i)
            spins[i]^=flip[sw.find(i)>>3]|(flip[sw.find(i+N)>>3]<<1);
    }
    #pragma omp critical
    cout<<L.a<<','<<L.b<<','<<L.c<<','<<twist<<','<<swap<<','<<id<<','<<seed<<','<<burn<<','<<sweeps<<','<<allowed<<'\n';
}

int main(int argc,char**argv){
    if(argc!=10)throw runtime_error("use s q w twisted swap burn sweeps runs seed");
    int a=stoi(argv[1]),b=stoi(argv[2]),c=stoi(argv[3]),twist=stoi(argv[4]),swap=stoi(argv[5]);
    int burn=stoi(argv[6]),sweeps=stoi(argv[7]),runs=stoi(argv[8]);
    u64 seed=stoull(argv[9]);
    auto t=chrono::steady_clock::now();
    Lattice L(a,b,c);
    cout<<"s,q,w,twisted,swapped,run,seed,burn,sweeps,allowed\n";
    #pragma omp parallel for
    for(int i=0;i<runs;++i)chain(L,twist,swap,burn,sweeps,i,seed+i);
    cerr<<a<<'x'<<b<<'x'<<c<<' '<<twist<<','<<swap<<' '<<runs<<'x'<<sweeps<<" pairs  "<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<" s\n";
    return 0;
}
