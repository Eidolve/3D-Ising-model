// Periodic finite Ising boxes at a fixed coupling. Two independent replicas.
// Build with g++ -O3 -std=c++17 -march=native -fopenmp winding.cpp -o winding
#include "box.hpp"

struct Counts{
    long long A2=0, B2=0, both=0, neither=0, Aprod=0;
    void add(int W1,int W2,int same,int diff,int k){
        int w1=W1>>k&1,w2=W2>>k&1,s=same>>k&1,d=diff>>k&1;
        A2+=2-w1-w2; B2+=2-s-d; both+=s&d;
        neither+=(1-s)&(1-d); Aprod+=(1-w1)&(1-w2);
    }
};

void chain(const Lattice& L,int burn,int sweeps,int id,u64 seed){
    mt19937_64 engine(seed);
    const u32 prob=llround(-expm1(-2*K)*4294967296.);
    int N=L.N;
    vector<int> spins(N),coins(N);
    DSU x(N),y(N),e(N);
    if(id%2) for(auto& u:spins)u=engine()&3;
    Counts counts[3];
    for(int t=-burn;t<sweeps;++t){
        x.reset();y.reset();e.reset();
        int u=0,v=0,z[2]={};
        for(int i=0;i<N;++i){
            int si=spins[i];
            int eta=(si^(si>>1))&1;
            for(int k=0;k<3;++k){
                int nbr=L.v[i].nb[k], j=nbr>>3, b=nbr&7;
                int change=si^spins[j];
                if(change==3)continue;
                u64 r=engine();
                bool ax=!(change&1)&&u32(r)<prob;
                bool ay=!(change&2)&&u32(r>>32)<prob;
                if(ax)u|=x.connect(i,j,b);
                if(ay)v|=y.connect(i,j,b);
                if(change==0&&(ax||ay))z[eta]|=e.connect(i,j,b);
            }
        }
        if(t>=0)for(int k=0;k<3;++k)counts[k].add(u,v,z[0],z[1],k);
        // Independent sign per cluster in each original copy.
        for(int i=0;i<N;i+=32){
            u64 r=engine();
            for(int j=i;j<min(N,i+32);++j){coins[j]=r&3;r>>=2;}
        }
        for(int i=0;i<N;++i)
            spins[i]=(coins[x.find(i)>>3]&1)|(coins[y.find(i)>>3]&2);
    }
    #pragma omp critical
    for(int k=0;k<3;++k){
        auto& c=counts[k];
        cout<<L.a<<','<<L.b<<','<<L.c<<','<<k<<','<<id<<','<<seed<<','<<burn<<','<<sweeps<<','
            <<c.A2<<','<<c.B2<<','<<c.both<<','<<c.neither<<','<<c.Aprod<<'\n';
    }
}

int main(int argc,char**argv){
    if(argc!=8)throw runtime_error("use a b c burn sweeps runs seed");
    int a=stoi(argv[1]),b=stoi(argv[2]),c=stoi(argv[3]),burn=stoi(argv[4]),sweeps=stoi(argv[5]),runs=stoi(argv[6]);
    u64 seed=stoull(argv[7]);
    auto t=chrono::steady_clock::now();
    Lattice L(a,b,c);
    cout<<"x,y,z,axis,replica,seed,burn,sweeps,A2,B2,both,neither,Aprod\n";
    #pragma omp parallel for
    for(int i=0;i<runs;++i)chain(L,burn,sweeps,i,seed+i);
    cerr<<a<<'x'<<b<<'x'<<c<<' '<<runs<<'x'<<sweeps<<" pairs  "<<chrono::duration<double>(chrono::steady_clock::now()-t).count()<<" s\n";
}
