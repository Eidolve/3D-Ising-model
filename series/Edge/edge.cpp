// Angular domains on the finite-cycle automaton of cubic walks.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <unordered_map>
#include <vector>

using namespace std;
using W=uint64_t;
using Arc=array<int,6>;
using Word=array<unsigned char,20>;
using U=__uint128_t;
constexpr U S=1000000000000ULL;
constexpr uint64_t DEN=1000000;

// A direction is one of +x,-x,+y,-y,+z,-z. The first step using
// each new axis is made positive, axes sorted by first appearance.
W encode(const Word& a,int k){
    int dirs[6]={},n=0;
    W w=0;
    for(int i=k-1;i>=0;--i){
        int v=a[i];
        if(!dirs[v]){
            dirs[v]=n+1;dirs[v^1]=n+2;n+=2;
        }
        w=w*8+dirs[v];
    }
    return w;
}

struct Automaton {
    int m;
    vector<Arc> next;
    explicit Automaton(int m):m(m){
        vector<W> queue{0};
        unordered_map<W,int> id{{0,0}};
        for(size_t i=0;i<queue.size();++i){
            Word a{};
            int k=0;
            for(W w=queue[i];w;w>>=3)a[++k]=(w&7)-1;
            Arc adj{};
            int count=0;
            for(int d=0;d<6;d++){
                a[0]=d;
                int x[3]={}, dist=0, keep=0;
                bool valid=true;
                for(int j=0;j<=k;++j){
                    int &s=x[a[j]>>1];
                    dist-=abs(s);
                    s+=1-2*(a[j]&1);
                    dist+=abs(s);
                    if(!dist){valid=false;break;}
                    if(j+1+dist>m)break;
                    keep=j+1;
                }
                if(valid){
                    W w=encode(a,keep);
                    auto it=id.emplace(w,int(queue.size()));
                    if(it.second)queue.push_back(w);
                    adj[count++]=it.first->second;
                }
            }
            next.push_back(adj);
        }
    }

    // Initial linearized Perron growth, for scale only.
    double growth() const {
        int n=next.size();
        vector<double> a(n,1),b(n);
        a[0]=0;
        double l=0;
        for(int j=0;j<50;++j){
            for(int i=1;i<n;++i){
                auto &d=next[i];
                b[i]=a[d[0]]+a[d[1]]+a[d[2]]+a[d[3]]+a[d[4]];
            }
            l=b[1];for(int i=1;i<n;++i)b[i]/=l;
            swap(a,b);
        }
        return l;
    }

    // For each chosen v, follow the positive branch of fixed points using
    // the angle at state 1 as parameter. A single step of the recurrence
    // determines the common field from that normalization.
    pair<double,vector<double>> aim(double v,double target)const{
        int n=next.size();
        vector<double> a(n,target),b(n);
        a[0]=0;
        double phi=0;
        for(int j=0;j<80;++j){
            double w=0;
            for(int i=1;i<n;++i){
                auto&d=next[i];
                double t=a[d[0]]+a[d[1]]+a[d[2]]+a[d[3]]+a[d[4]];
                if(i==1)phi=target-t;
                b[i]=atan(v*tan(phi+t));
                w=max(w,abs(b[i]-a[i]));
            }
            swap(a,b);
            if(w<1e-14)break;
        }
        for(int i=1;i<n;++i)a[i]=tan(a[i])/v;
        return {phi,move(a)};
    }
};

uint64_t ceildiv(U a,U b){U y=(a+b-1)/b; if(y>100*S)throw overflow_error("tangent outside working range"); return uint64_t(y);}

// z is ceil(S*tan(phi)). Add each child argument with the exact
// tangent law and round upward. An invalid sum rejects the candidate.
bool prove(const Automaton& g,int p,const vector<double>& t,uint64_t h) {
    vector<uint64_t> a(t.size());
    for(int i=1;i<(int)t.size();++i){
        if(!(t[i]>0 && t[i]<10))return false;
        a[i]=llround(t[i]*double(S));
    }
    for(int i=0;i<(int)g.next.size();++i){
        U z=h;
        for(int j:g.next[i]){
            U b=ceildiv(U(p)*a[j],DEN);
            if(z>100*S || z*b>=S*S)return false;
            z=ceildiv((z+b)*S*S,S*S-z*b);
        }
        if(i>0 && z>a[i])return false;
    }
    return true;
}

// Bound the derivative at zero by a linear path count. Iterate on ratios
// normalized at state 1 and recover their scale at the end.
uint64_t linear(const Automaton& g,int p){
    const int n=g.next.size();
    const double v=p/double(DEN);
    vector<double> a(n,1), b(n);
    a[0]=0;
    double r=0;
    for(int it=0;it<80;++it){
        double change=0;
        for(int i=1;i<n;i++){
            auto&d=g.next[i];
            double s=v*(a[d[0]]+a[d[1]]+a[d[2]]+a[d[3]]+a[d[4]]);
            if(i==1)r=1-s;
            b[i]=s+r;
            change=max(change,abs(b[i]-a[i]));
        }
        a.swap(b);
        if(change<2e-14)break;
    }
    // Integer comparison eliminates all dependence on convergence.
    constexpr uint64_t B=100000000000000ULL;
    vector<uint64_t> z(n);
    for(int i=1;i<n;++i) {
        if(!(a[i]>0 && a[i]<100))throw runtime_error("invalid linear weight");
        z[i]=llround(a[i]*B);
    }
    U minres=U(B)*DEN;
    for(int i=1;i<n;++i){
        U rhs=0;
        for(int j:g.next[i])rhs+=U(z[j])*p;
        U lhs=U(z[i])*DEN;
        if(lhs<=rhs)throw runtime_error("nonpositive linear residual");
        if(lhs-rhs<minres)minres=lhs-rhs;
    }
    // chi <= 1+6 p z[1]/minres, rounded up on a grid of 1e-9.
    U q=U(6)*p*z[1]*1000000000ULL;
    return 1000000000ULL + uint64_t((q+minres-1)/minres);
}
// Bound the adjacency norm of the entire tree of self-avoiding walks.
// a[i] is the trial ratio of a child's weight to its parent's weight.
uint64_t path_bound(const Automaton& g, double rootratio){
    const int n=g.next.size();
    vector<double> a(n,rootratio), b(n);
    a[0]=0;
    for(int it=0;it<65;it++){
        double diff=0, x=1/rootratio;
        for(int j:g.next[1])x+=a[j];
        for(int i=1;i<n;i++){
            double sum=0;
            for(int j:g.next[i])sum+=a[j];
            b[i]=1/(x-sum);
            diff=max(diff,abs(b[i]-a[i]));
        }
        a.swap(b);
        if(diff<5e-14)break;
    }
    vector<uint64_t> z(n);
    for(int i=1;i<n;i++){
        if(!(a[i]>0.01 && a[i]<2))throw runtime_error("invalid path ratio");
        z[i]=llround(a[i]*double(S));
    }
    uint64_t upper=0;
    for(int i=0;i<n;i++){
        uint64_t value=i==0 ? 0 : ceildiv(S*S,z[i]);
        for(int j:g.next[i])value+=z[j];
        upper=max(upper,value);
    }
    return upper;
}

int main(int argc,char** argv){
    if(argc<3)throw invalid_argument("usage: edge cutoff p... or edge cutoff path ratio...");
    int m=stoi(argv[1]);if(m%2 || m<2 || m>18)throw invalid_argument("even cycle cutoff 2..18");
    Automaton g(m);
    if(argc>=3 && string(argv[2])=="path"){
        for(int i=3;i<argc;i++)cout<<m<<","<<argv[i]<<","<<path_bound(g,stod(argv[i]))<<"\n";
        return 0;
    }
    double l=g.growth();
    cerr<<"cutoff "<<m<<" "<<g.next.size()<<" states, growth "<<setprecision(12)<<l<<" v0 "<<1/l<<" K0 "<<atanh(1/l)<<endl;
    for(int i=2;i<argc;++i){
        int p=stoi(argv[i]);double v=p/double(DEN);
        if(v*l>=1)continue;
        double target=atan(sqrt((1-v*l)/(v*(l-v))));
        auto [phi,t]=g.aim(v,target);
        uint64_t h=0;
        if(phi>0 && phi<1.5 && tan(phi)*double(S)>200){
            h=uint64_t(floor(tan(phi)*double(S)))-200;
            if(!prove(g,p,t,h))h=0;
        }
        cerr<<p<<" "<<target<<" "<<phi<<" "<<h<<endl;
        if(h)cout<<m<<","<<g.next.size()<<","<<p<<","<<h<<","<<llround(t[1]*double(S))<<","<<linear(g,p)<<"\n"<<flush;
    }
}
