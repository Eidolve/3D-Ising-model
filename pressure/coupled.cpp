// Shared-coin heat bath for a free and a plus cube. Compile with -O3 -march=native.
#include <immintrin.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <vector>
using Vec=__m512i;
struct RNG {
    Vec a,b,c,d;
    explicit RNG(uint64_t seed) {
        // 16 xoshiro128++ lanes, SplitMix64 seeding.
        auto generate=[&](){
            alignas(64) uint32_t words[16];
            for(auto& w:words) {
                uint64_t x=(seed+=0x9e3779b97f4a7c15ULL);
                x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
                x=(x^(x>>27))*0x94d049bb133111ebULL;
                w=(x^(x>>31))>>32;
            }
            return _mm512_load_si512(words);
        };
        a=generate();b=generate();c=generate();d=generate();
    }
    Vec next(){
        Vec out=_mm512_rol_epi32(_mm512_add_epi32(a,d),7);
        out=_mm512_add_epi32(a,out);
        Vec t=_mm512_slli_epi32(b,9);
        c^=a;d^=b;b^=c;a^=d;c^=t;d=_mm512_rol_epi32(d,11);
        return out;
    }
};

struct Comparison {
    int L, nx, ny, nz;
    std::vector<int> f,p;
    Vec threshold[2];
    RNG gen;
    Comparison(int l, double h, uint64_t seed):L(l),nx(L/2+2),ny((L+2)*nx),nz((L+2)*ny),f(2*nz,0),p(2*nz,1),gen(seed) {
        if(L%32 || L<32) throw std::runtime_error("L must be a positive multiple of 32");
        for(int t=0;t<2;++t)for(int z=0;z<L;++z)for(int y=0;y<L;++y){
            int base=t*nz+(z+1)*ny+(y+1)*nx+1;
            std::fill_n(f.data()+base,L/2,-1);
        }
        constexpr long double K=0.221654626L;
        alignas(64) uint32_t prob[2][16]={};
        for(int j=0;j<=12;++j){
            auto u=1.L/(1.L+std::exp(-2.L*(K*(j-6)+h)));
            auto r=uint32_t(std::llround(4294967296.L*u));
            prob[0][j]=r-1;prob[1][j]=r+1;
        }
        for(int j=0;j<2;++j)threshold[j]=_mm512_load_si512(prob[j]);
    }
    void sweep() {
        for(int t=0;t<2;++t)for(int z=0;z<L;++z)for(int y=0;y<L;++y){
            int shift=((y+z+t)&1)?1:-1;
            int base=(z+1)*ny+(y+1)*nx+1;
            for(int i=0;i<L/2;i+=16){
                Vec u=gen.next();
                auto update=[&](int* v,Vec cutoffs){
                    auto load=[&](int delta){return _mm512_loadu_si512(v+(1-t)*nz+base+i+delta);};
                    Vec s=_mm512_add_epi32(load(0),load(shift));
                    s=_mm512_add_epi32(s,_mm512_add_epi32(load(-nx),load(nx)));
                    s=_mm512_add_epi32(s,_mm512_add_epi32(load(-ny),load(ny)));
                    Vec cut=_mm512_permutexvar_epi32(_mm512_add_epi32(s,_mm512_set1_epi32(6)),cutoffs);
                    auto yes=_mm512_cmplt_epu32_mask(u,cut);
                    _mm512_storeu_si512(v+t*nz+base+i,_mm512_mask_blend_epi32(yes,_mm512_set1_epi32(-1),_mm512_set1_epi32(1)));
                };
                update(f.data(),threshold[0]);update(p.data(),threshold[1]);
            }
        }
    }
    std::array<int,2> sum(int b) const {
        int sf=0,sp=0;
        for(int t=0;t<2;++t)for(int z=b;z<L-b;++z)for(int y=b;y<L-b;++y){
            int base=t*nz+(z+1)*ny+(y+1)*nx+1;
            for(int i=b/2;i<(L-b)/2;++i){
                sf+=f[base+i];sp+=p[base+i];
            }
        }
        return {sf,sp};
    }
};

int main(int argc,char**argv){
    if(argc!=8 && argc!=9) throw std::runtime_error("h L margin burn sweeps stride seed [count]");
    double h=std::stod(argv[1]); int L=std::stoi(argv[2]),b=std::stoi(argv[3]),
        burn=std::stoi(argv[4]),sweeps=std::stoi(argv[5]),stride=std::stoi(argv[6]);
    auto first=std::stoull(argv[7]);
    int count=argc==9?std::stoi(argv[8]):1;
    if(b<0||b%2||2*b>=L||sweeps%stride)throw std::runtime_error("need even margin, stride divides sweeps");
    for(int i=0;i<count;++i){
    auto seed=first+3216040123769301351ULL*i;
    Comparison c(L,h,seed);
    for(int i=0;i<burn;++i)c.sweep();
    long long sf=0,sp=0;
    for(int i=0;i<sweeps;++i){
        c.sweep();
        if((i+1)%stride==0){
            auto [f,p]=c.sum(b);
            sf+=f;sp+=p;
        }
    }
    std::cout<<h<<','<<L<<','<<b<<','<<burn<<','<<sweeps<<','<<stride<<','<<seed<<','<<sf<<','<<sp<<'\n';
    }
}
