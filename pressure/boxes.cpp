// Free and plus-boundary cuboids at zero field. Each dimension counts interior spins.
// Only L<=5 is used. Results are ordinary floating point estimates.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>

double box(int a, int b, int c, double K, bool plus) {
    const int n=a*b, size=1<<(plus?n:n-1);
    const double w=std::exp(-2*K);
    int east=0, north=(1<<(n-a))-1;
    for (int i=0; i<n; ++i) if(i%a<a-1) east|=(1<<i);
    int left=0,right=0,front=(1<<a)-1,back=front<<(n-a);
    for(int i=0;i<n;i++){
        if(i%a==0) left |= 1<<i;
        if(i%a==a-1) right |= 1<<i;
    }
    std::vector<double> d(size);
    double powers[61]={1};
    for(int k=1;k<=60;++k) powers[k]=powers[k-1]*w;
    for(int s=0;s<size;++s){
        int t=__builtin_popcount((s^(s>>1))&east)+__builtin_popcount((s^(s>>a))&north);
        if(plus) t+=__builtin_popcount(s&left)+__builtin_popcount(s&right)
                    +__builtin_popcount(s&front)+__builtin_popcount(s&back);
        d[s]=powers[t];
    }
    auto x=d;
    if(plus) for(int i=0;i<size;++i) x[i]*=powers[__builtin_popcount(i)];
    for(int k=1;k<c;++k) {
        for(int step=1;step<size;step*=2)
            for(int i=0;i<size;i+=2*step)
                for(int j=i;j<i+step;++j) {
                    double u=x[j],v=x[j+step];
                    x[j]=u+w*v;
                    x[j+step]=v+w*u;
                }
        // Store one spin orientation, using global reversal for the other.
        if(!plus && n==1) x[0]*=1+w;
        if(!plus) for(int i=0;i<size/2;++i) {
            int j=size-1-i;
            double u=x[i],v=x[j];
            x[i]=u+w*v;
            x[j]=v+w*u;
        }
        for(int i=0;i<size;++i) x[i]*=d[i];
    }
    if(plus) for(int i=0;i<size;++i) x[i]*=powers[__builtin_popcount(i)];
    for(int r=size/2;r>0;r/=2) for(int i=0;i<r;++i) x[i]+=x[i+r];
    const int surface=a*b+b*c+c*a;
    return std::log((plus?1:2)*x[0])+K*(3*a*b*c+(plus?surface:-surface));
}
int main(int argc,char** argv) {
    std::vector<double> grid={.12,.221654626,.32,.5};
    if(argc>1) grid={std::stod(argv[1])};
    std::cout<<"K,boundary,inner,outer,plain_cube,mixed_increment\n"<<std::setprecision(15);
    for(double K:grid) for(bool plus:{false,true}){
        double cube[6]={0};
        for(int b=1;b<=5;++b){
            cube[b]=box(b,b,b,K,plus);
            for(int a=1;a<b;++a){
                double estimate=(cube[b]-3*box(a,b,b,K,plus)
                               +3*box(a,a,b,K,plus)-cube[a])/std::pow(b-a,3);
                std::cout<<K<<","<<(plus?"plus":"free")<<","<<a<<","<<b
                         <<","<<cube[b]/(b*b*b)<<","<<estimate<<std::endl;
            }
        }
    }
}
