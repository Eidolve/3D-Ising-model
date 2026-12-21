// Free cuboids at zero field. Each dimension counts spins.
// Only L<=5 is used. Results are ordinary floating point estimates.
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>

double box(int a, int b, int c, double K) {
    const int n=a*b, size=1<<(n-1);
    const double w=std::exp(-2*K);
    int east=0, north=(1<<(n-a))-1;
    for (int i=0; i<n; ++i) if(i%a<a-1) east|=(1<<i);
    std::vector<double> d(size);
    double powers[51]={1};
    for(int k=1;k<=50;++k) powers[k]=powers[k-1]*w;
    for(int s=0;s<size;++s){
        int t=__builtin_popcount((s^(s>>1))&east)+__builtin_popcount((s^(s>>a))&north);
        d[s]=powers[t];
    }
    auto x=d;
    for(int k=1;k<c;++k) {
        for(int step=1;step<size;step*=2)
            for(int i=0;i<size;i+=2*step)
                for(int j=i;j<i+step;++j) {
                    double u=x[j],v=x[j+step];
                    x[j]=u+w*v;
                    x[j+step]=v+w*u;
                }
        // Store one spin orientation, using global reversal for the other.
        if(n==1) x[0]*=1+w;
        for(int i=0;i<size/2;++i) {
            int j=size-1-i;
            double u=x[i],v=x[j];
            x[i]=u+w*v;
            x[j]=v+w*u;
        }
        for(int i=0;i<size;++i) x[i]*=d[i];
    }
    for(int r=size/2;r>0;r/=2) for(int i=0;i<r;++i) x[i]+=x[i+r];
    return std::log(2*x[0])+K*((3*a*b-a-b)*c-a*b);
}
int main(int argc,char** argv) {
    double K=argc>1?std::stod(argv[1]):.221654626;
    std::cout<<"K,inner,outer,plain_cube,mixed_increment\n"<<std::setprecision(15);
    for(int b=2;b<=5;++b){
        const double q=box(b,b,b,K);
        for(int a=1;a<b;++a){
            double estimate=(q-3*box(a,b,b,K)+3*box(a,a,b,K)-box(a,a,a,K))/std::pow(b-a,3);
            std::cout<<K<<","<<a<<","<<b<<","<<q/(b*b*b)<<","<<estimate<<"\n";
        }
    }
}
