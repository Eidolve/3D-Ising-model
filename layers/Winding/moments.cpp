// Projection-free periodic and spin-twisted traces using finite transfer powers.
// g++ -O3 -std=c++17 -march=native -fopenmp moments.cpp -o moments
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <vector>
using namespace std;
constexpr double K=.221654626;
struct Frame{
    int a,b,n,N;
    vector<double> D;
    vector<int> rep,mul;
    double t=exp(-2*K);

    int bit(int x,int y)const{return 1<<(((x+a)%a)+a*((y+b)%b));}
    Frame(int a,int b,bool twist=false): a(a),b(b),n(a*b),N(1<<n),D(N) {
        vector<int> seen(N,-1);
        for(int i=0;i<N;++i){
            int h=0;
            for(int y=0;y<b;++y)for(int x=0;x<a;++x){
                int s=bool(i&bit(x,y));
                h+=(s^bool(i&bit(x+1,y))^(twist&&x==a-1))+(s^bool(i&bit(x,y+1)));
            }
            D[i]=exp(-K*h);
            if(seen[i]<0){
                for(int u=0;u<(twist?1:a);++u) for(int v=0;v<b;++v)
                for(int f:{1,-1}) for(int g:{1,-1})for(int r=0;r<=(a==b&&!twist);++r){
                    int j=0;
                    for(int y=0;y<b;++y) for(int x=0;x<a;++x)
                        if(i&bit(x,y))j|=bit((twist&&f==-1?-1:u)+f*(r?y:x),v+g*(r?x:y));
                    seen[j]=seen[N-1-j]=rep.size();
                }
                rep.push_back(i); mul.push_back(0);
            }
            ++mul[seen[i]];
        }
    }
    // T/exp(3nK), positive entries
    void apply(const vector<double>& x, vector<double>& y){
        for(int i=0;i<N;++i)y[i]=x[i]*D[i];
        for(int r=1;r<N;r*=2)
            for(int i=0;i<N;i+=2*r){
                #pragma omp simd
                for(int j=i;j<i+r;++j){
                    double l=y[j],h=y[j+r];
                    y[j]=l+t*h;y[j+r]=h+t*l;
                }
            }
        for(int i=0;i<N;++i)y[i]*=D[i];
    }
    void traces(int max_power){
        auto terms=vector<vector<double>>(rep.size(),vector<double>(2*(max_power+1)));
        #pragma omp parallel for
        for(int s=0;s<(int)rep.size();++s){
            vector<double> x(N),y(N);
            x[rep[s]]=1;
            for(int k=1;k<=(max_power+1)/2;++k){
                apply(x,y);
                for(int j=2*k-1;j<=min(2*k,max_power);++j){
                    const auto& z=(j&1)?x:y;
                    double p=0,w=0;
                    #pragma omp simd reduction(+:p,w)
                    for(int i=0;i<N;++i){p+=y[i]*z[i];w+=y[i]*z[N-1-i];}
                    terms[s][2*j]=p*mul[s];
                    terms[s][2*j+1]=w*mul[s];
                }
                x.swap(y);
            }
        }
        for(int j=1;j<=max_power;++j){
            long double p=0,w=0;
            for(auto& row:terms){p+=row[2*j]; w+=row[2*j+1];}
            cout<<a<<','<<b<<','<<j<<','<<rep.size()<<','<<3*n*K*j+log(p)<<','<<w/p<<'\n';
        }
    }
};
int main(int argc,char**argv){
    cout<<setprecision(17)<<"x,y,L,orbits,logZ,A\n";
    if(argc>1){
        Frame(3,3,true).traces(6);
        Frame(4,4,true).traces(8);
        return 0;
    }
    Frame(3,3).traces(12);
    Frame(4,4).traces(16);
    Frame(2,4).traces(8);
    Frame(3,5).traces(10);
}
