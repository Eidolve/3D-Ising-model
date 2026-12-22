// Periodic nearest-neighbour Ising cube at zero field. Each sample observes
// axial segments at four lengths and the entire cube after a fixed cluster count.
// g++ -O3 -std=c++17 line.cpp -o line
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iostream>
#include <random>
#include <vector>
using namespace std;

int main(int argc,char** argv){
    if(argc!=6) return 2;
    const int L=atoi(argv[1]), seed=atoi(argv[2]), batches=atoi(argv[3]),
              count=atoi(argv[4]), stride=atoi(argv[5]), N=L*L*L;
    if(L<8 || L%8 || stride<=0 || count<=0 || batches<=0) return 2;
    mt19937_64 rng(seed);
    const double K=0.221654626;
    const uint64_t cut=uint64_t(ldexp(-expm1(-2*K),64));
    vector<array<int,6>> edge(N);
    vector<array<int,3>> line(N);
    vector<signed char> spin(N,1);
    vector<int> sums(3*L*L,L), queue(N);
    int M=N;
    for(int i=0;i<N;++i) {
        int x=i%L,y=i/L%L,z=i/L/L;
        line[i]={y+L*z,L*L+x+L*z,2*L*L+x+L*y};
        for(int d=0,a=1;d<3;++d,a*=L){
            int u=i/a%L;
            edge[i][2*d]=i+(u==0?L-1:-1)*a;
            edge[i][2*d+1]=i+(u==L-1?1-L:1)*a;
        }
    }
    uniform_int_distribution<int> start(0,N-1);
    auto update=[&](){
        int origin=start(rng),old=spin[origin],end=1;
        queue[0]=origin;
        spin[origin]=-old;
        for(int p=0;p<end;++p){
            int i=queue[p];
            for(int k:line[i]) sums[k]-=2*old;
            for(int j:edge[i]) if(spin[j]==old && rng()<cut){
                spin[j]=-old;
                queue[end++]=j;
            }
        }
        M-=2*old*end;
        return end;
    };
    for(int k=0;k<max(1000,100*stride);++k)update();
    for(int b=0;b<batches;++b){
        array<vector<long long>,4> hist;
        for(int h=0;h<4;++h)hist[h].resize((L>>h)/2+1);
        long long flips=0;
        long double m2=0,m4=0;
        for(int k=0;k<count;++k){
            for(int j=0;j<stride;++j)flips+=update();
            for(int v:sums)++hist[0][abs(v)/2];
            // Aligned eighths along x. Rotating the origin is deterministic
            // and leaves the update stream unchanged. Combine into quarters and halves.
            if(L>=16)for(int base=0;base<N;base+=L){
                int off=(b*count+k)%(L/2);
                int q=0,w=0;
                for(int part=0;part<8;++part){
                    int v=0;
                    for(int t=0;t<L/8;++t){
                        v+=spin[base+off];
                        if(++off==L)off=0;
                    }
                    if(L%16==0)++hist[3][abs(v)/2];
                    q+=v;
                    if(part%2==1){ ++hist[2][abs(q)/2]; w+=q; q=0; }
                    if(part%4==3){ ++hist[1][abs(w)/2]; w=0; }
                }
            }
            long double sq=(long double)M*M;
            m2+=sq;
            m4+=sq*sq;
        }
        cout.precision(16);
        cout<<L<<','<<seed<<','<<b<<','<<count<<','<<stride<<','<<flips<<','<<m2/count<<','<<m4/count;
        for(auto& bins:hist)for(auto v:bins)cout<<','<<v;
        cout<<'\n'<<flush;
    }
}
