// Periodic transverse Ising sheets. Build with g++ -O3 -std=c++20 -march=native -fopenmp phi.cpp -o phi
#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <vector>
using i64=int64_t;
using i128=__int128;
using namespace std;

constexpr i64 F=1LL<<44, C=1LL<<60;
constexpr double K=.221654626;
i64 c[26];    // floor(2^60 * exp(-2*K*j)), supplied by phi.py.

struct Sheet {
    int q,n,N;
    vector<uint8_t> b;
    vector<double> d;
    Sheet(int q):q(q),n(q*q),N(1<<(n-1)),b(N),d(N){
        int mask=0;
        for(int k=0;k<q;k++)mask|=1<<(q*k);
        double w[26];
        for(int j=0;j<=n;++j)w[j]=exp(-2*K*j);
        for(int s=0;s<N;++s){
            int ex=((s>>1)&~(mask<<(q-1)))|((s&mask)<<(q-1));
            int ey=(s>>q)|((s&((1<<q)-1))<<(n-q));
            b[s]=__builtin_popcount(s^ex)+__builtin_popcount(s^ey);
            assert(b[s]%2==0);
            d[s]=w[b[s]/2];
        }
    }

    // Enumerate translations composed with square symmetries on the sheet.
    void perm(int g,int *low,int *high){
        low[0]=high[0]=0;
        for(int k=0;k<n-1;++k){
            int x=k%q,y=k/q;
            if(g/n&1)swap(x,y);
            if(g/n&2)x=q-x;
            if(g/n&4)y=q-y;
            x=(x+g%q)%q;y=(y+g/q%q)%q;
            int *a=k>=12?high:low;
            int l=1<<(k%12);
            for(int i=0;i<l;++i)a[l+i]=a[i]|(1<<(y*q+x));
        }
    }

    void traces(){
        i64 counts[51][26]={};
        #pragma omp parallel for reduction(+:counts[:51][:26])
        for(int g=0;g<8*n;g++){
            int low[4096],high[4096];
            perm(g,low,high);
            for(int s=0;s<N;++s){
                int h=__builtin_popcount(s^(low[s&4095]|high[s>>12]));
                counts[b[s]][h]++;
            }
        }
        for(int j=0;j<=2*n;++j)for(int i=0;i<=n;++i) if(counts[j][i])
            cout<<"T,"<<q<<','<<j<<','<<i<<','<<counts[j][i]<<'\n';
    }
    template<class T,class Mul>void kernel(vector<T>& x,int p,Mul mul){
        for(int step=1;step<N;step*=2){
            #pragma omp parallel for if(N>100000)
            for(int j=0;j<N;j+=2*step){
                for(int k=j;k<j+step;k++){
                    T a=x[k],b=x[k+step];
                    x[k]=a+mul(b);
                    x[k+step]=b+mul(a);
                }
            }
        }
        #pragma omp parallel for if(N>100000)
        for(int k=0;k<N/2;k++){
            T a=x[k],b=x[N-1-k];
            x[k]=a+p*mul(b);
            x[N-1-k]=b+p*mul(a);
        }
    }
    // Floating point only proposes a vector and eigenvalue. Their accuracy
    // is determined separately by fixed-point residuals.
    vector<i64> proposal(int p,i64& rho){
        vector<double>x(N);
        double t=exp(-2*K),r=0;
        for(int j=0;j<N;++j)x[j]=d[j]*(p==1 ? 1. : (n-2*__builtin_popcount(j)));
        for(int k=0;k<30;k++){
            for(int j=0;j<N;++j)x[j]*=d[j];
            kernel(x,p,[&](double a){return t*a;});
            double norm=0.;
            #pragma omp parallel for reduction(+:norm)
            for(int j=0;j<N;++j){
                x[j]*=d[j];
                norm+=x[j]*x[j];
            }
            r=sqrt(norm);
            for(auto& a:x)a/=r;
        }
        rho=llround(r*F);
        vector<i64> y(N);
        for(int j=0;j<N;++j)y[j]=llround(x[j]*F);
        return y;
    }
    static i64 mul(i64 x,i64 c) {return (i128(x)*c)>>60;}
    void residual(int p){
        i64 rho;
        auto x=proposal(p,rho);
        i128 norm2=0;
        for(i64 v:x){assert(abs(v)<=F);norm2+=i128(v)*v;}
        // A group element is a product of at most q+3 generators.
        i64 sym=0;
        for(int g:{1,q,n,2*n,4*n}){
            int low[4096],high[4096];
            perm(g,low,high);
            for(int s=0;s<N;++s){
                int t=low[s&4095]|high[s>>12];
                i64 a=t<N?x[t]:p*x[2*N-1-t];
                sym=max(sym,abs(x[s]-a));
            }
        }
        auto y=x;
        for(int j=0;j<N;++j)y[j]=mul(y[j],c[b[j]/2]);
        kernel(y,p,[](i64 a){return mul(a,c[1]);});
        i64 res=0;
        for(int j=0;j<N;++j){
            i64 z=mul(y[j],c[b[j]/2]);
            res=max(res,abs(z-i64((i128(rho)*x[j])>>44)));
        }
        cout<<"V,"<<q<<','<<p<<','<<rho<<','<<x[0]<<','<<i64(norm2/F)<<','<<sym<<','<<res<<endl;
    }
};

int main(){
    for(auto& v:c)if(!(cin>>v))return 1;
    for(int q:{3,4,5}){
        Sheet S(q);
        S.traces();
        S.residual(1);
        S.residual(-1);
    }
}
