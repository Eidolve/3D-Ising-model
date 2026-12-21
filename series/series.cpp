// Linked activity coefficients of the infinite simple cubic lattice.
// The states are exact recursion trees with unordered children, merged at equal depth.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <vector>
using namespace std;
using I = __int128_t;
using Poly = vector<I>;
using Series = vector<Poly>;
using Node = array<int,7>;
struct Index{
    size_t operator()(const Node& a) const {
        size_t v=1;
        for(int x:a) v=(v^unsigned(x))*1000003;
        return v;
    }
};
constexpr int maxN=15, B=2*maxN+3;
int dir[]={1,-1,B,-B,B*B,-B*B};
bool deleted[B*B*B];
int shift_[B*B*B];
vector<Node> level[maxN+1];
unordered_map<Node,int,Index> ids[maxN+1];
int build(int v,int n){
    if(n==1)return shift_[v]+1;
    Node a{};
    a[0]=shift_[v];
    int m=0;
    deleted[v]=true;
    for(int d:dir){
        const int u=v+d;
        if(!deleted[u]){
            a[++m]=build(u,n-1);
            ++shift_[u];
        }
    }
    for(int d:dir)if(!deleted[v+d])--shift_[v+d];
    deleted[v]=false;
    for(int i=2;i<=m;++i){
        int j=i;
        while(j>1&&a[j]<a[j-1]){swap(a[j],a[j-1]);--j;}
    }
    auto &slot=ids[n][a];
    if(!slot){level[n].push_back(a);slot=int(level[n].size());}
    return slot;
}
void addproduct(Poly& c,const Poly& a,const Poly& b){
    if(a.empty()||b.empty())return;
    if(c.size()<a.size()+b.size()-1)c.resize(a.size()+b.size()-1);
    for(size_t i=0;i<a.size();i++)if(a[i])
        for(size_t k=0;k<b.size();k++)c[i+k]+=a[i]*b[k];
}
Series expand(const Node& a,const vector<Series>& last,int n){
    // W = w v^b product(1+(1-v)U_i), U = W/(1-W).
    Series W(n+1);
    W[1]=Poly(a[0]+1); W[1].back()=1;
    for(int k=1;k<=6&&a[k];k++){
        const auto& child=last[a[k]-1];
        for(int i=n;i>1;i--){
            Poly c;
            for(int j=1;j<i;j++) addproduct(c,W[j],child[i-j]);
            if(W[i].size()<c.size()+1) W[i].resize(c.size()+1);
            for(size_t j=0;j<c.size();j++){W[i][j]+=c[j];W[i][j+1]-=c[j];}
        }
    }
    Series U=W;
    for(int i=2;i<=n;i++)
        for(int j=1;j<i;j++)addproduct(U[i],U[j],W[i-j]);
    return U;
}
string digits(I x){
    if(x<0)return "-"+digits(-x);
    return (x<10?"":digits(x/10))+char('0'+x%10);
}
int main(int argc,char** argv){
    int n=argc>1?stoi(argv[1]):15;
    if(n<1||n>maxN)return 1;
    for(int i=0;i<7;i++)level[1].push_back(Node{i});
    int root=build(B*B*B/2,n);
    vector<Series> last;
    for(int k=1;k<=n;k++){
        ids[k].clear();
        cerr<<k<<" "<<level[k].size()<<endl;
        vector<Series> next;next.reserve(level[k].size());
        for(const auto& a:level[k])next.push_back(expand(a,last,k));
        last=move(next);
    }
    cout<<"order,power,coefficient\n";
    for(int k=1;k<=n;k++){
        const auto &c=last[root-1][k];
        for(int j=0;j<int(c.size());++j)if(c[j]){
            if(j>3*k)return 2;
            cout<<k<<","<<j<<","<<digits(k%2?-c[j]:c[j])<<"\n";
        }
    }
}
