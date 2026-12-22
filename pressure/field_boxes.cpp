// Total magnetization in free and plus cuboids by differentiating the transfer.
// We remove a field-independent factor exp(K) per bond.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <tuple>
#include <string>
#include <vector>

struct Layer { double w, m; }; // Boltzmann sum and field derivative
static void propagate(std::vector<Layer>& x, double t) {
    const int size=x.size();
    for(int s=1;s<size;s*=2)
        for(int k=0;k<size;k+=2*s)
            for(int i=k;i<k+s;++i){
                auto a=x[i],b=x[i+s];
                x[i]={a.w+t*b.w,a.m+t*b.m};
                x[i+s]={t*a.w+b.w,t*a.m+b.m};
            }
}

static double total(int a,int b,int c,double K,double h,bool plus) {
    const int n=a*b,N=1<<n;
    int left=0,right=0;
    for(int k=0;k<b;++k) left|=1<<(a*k);
    right=left<<(a-1);
    int top=(1<<a)-1,bottom=top<<(n-a);
    double t=std::exp(-2*K), J[101]={1.0}, B[26];
    for(int k=1;k<=100;++k) J[k]=J[k-1]*t;
    for(int k=0;k<=n;++k) B[k]=std::exp(h*(n-2*k));
    std::vector<double> d(N);
    std::vector<Layer> x(N);
    for(int s=0;s<N;++s){
        int w=__builtin_popcount((s^(s>>1))&~right)+__builtin_popcount((s^(s>>a))&~bottom);
        if(plus) w+=__builtin_popcount(s&left)+__builtin_popcount(s&right)
                  +__builtin_popcount(s&top)+__builtin_popcount(s&bottom);
        int k=__builtin_popcount(s);
        d[s]=J[w]*B[k];
        x[s]={plus?J[k]:1.,0.};
    }
    // Reflect the half slab about its central layer (odd c) or bond (even c).
    long double z=0,dz=0;
    for(int j=0;j<c/2;++j){
        for(int s=0;s<N;++s){
            double a=x[s].w;
            x[s]={a*d[s],(x[s].m+(n-2*__builtin_popcount(s))*a)*d[s]};
        }
        if(c%2==0 && j+1==c/2){
            auto y=x;
            propagate(y,t);
            for(int s=0;s<N;++s){
                z+=x[s].w*y[s].w;
                dz+=2*x[s].m*y[s].w;
            }
            return dz/z;
        }
        propagate(x,t);
    }
    for(int s=0;s<N;++s){
        double u=x[s].w*d[s];
        z+=u*x[s].w;
        dz+=u*(2*x[s].m+(n-2*__builtin_popcount(s))*x[s].w);
    }
    return dz/z;
}

int main(int argc,char** argv){
    using Clock=std::chrono::steady_clock;
    const double K=0.221654626;
    std::cout<<"K,h,cap,a,b,plain,mixed,cube_seconds,four_seconds\n"<<std::setprecision(15);
    std::vector<double> fields;
    for(int i=1;i<argc;++i) fields.push_back(std::stod(argv[i]));
    if(fields.empty()) fields={.01,.05,.1,.2,.5,1.};
    for(double h:fields) for(bool plus:{false,true}){
        using Key=std::tuple<int,int,int>;
        std::map<Key,double> value,seconds;
        for(auto [a,b]:{std::pair{1,2},{2,4},{3,5},{4,5}}){
            double work=0;
            auto compute=[&](int i,int j,int k){
                Key key{i,j,k};
                if(!value.count(key)){
                    auto start=Clock::now();
                    value[key]=total(i,j,k,K,h,plus);
                    seconds[key]=std::chrono::duration<double>(Clock::now()-start).count();
                }
                work+=seconds[key];
                return value[key];
            };
            double cube=compute(b,b,b);
            double ab=compute(a,b,b),aa=compute(a,a,b),small=compute(a,a,a);
            double mixed=(cube-3*ab+3*aa-small)/std::pow(b-a,3);
            std::cout<<K<<','<<h<<','<<(plus?"plus":"free")<<','<<a<<','<<b<<','
                     <<cube/(b*b*b)<<','<<mixed<<','<<seconds[{b,b,b}]<<','<<work<<std::endl;
        }
    }
}
