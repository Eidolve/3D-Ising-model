#pragma once
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <random>
#include <string>
#include <vector>

using namespace std;
using u64=uint64_t;
using u32=uint32_t;
constexpr double K=.221654626;

struct DSU {
    // low three bits give seam crossings along path to parent, modulo 2.
    vector<int> parent,sz;
    explicit DSU(int n):parent(n),sz(n){}
    void reset(){
        for(int i=0;i<(int)parent.size();++i)parent[i]=i<<3;
        fill(sz.begin(),sz.end(),1);
    }
    int find(int i){
        int p=parent[i],j=p>>3;
        if(j==i)return p;
        int t=parent[j];
        if((t>>3)==j)return p;
        return parent[i]=find(j)^(p&7);
    }
    int connect(int i,int j,int seam){
        int a=find(i),b=find(j);
        int w=(a^b^seam)&7;
        a>>=3; b>>=3;
        if(a==b)return w;
        if(sz[a]<sz[b])swap(a,b);
        parent[b]=(a<<3)|w;
        sz[a]+=sz[b];
        return 0;
    }
};

struct Site{int nb[3];};
struct Lattice{
    int a,b,c,N;
    vector<Site> v;
    int m[3];
    Lattice(int a,int b,int c): a(a),b(b),c(c),N(a*b*c),v(N),m{a,b,c}{
        for(int i=0;i<N;++i){
            int stride=1;
            for(int k=0;k<3;++k){
                bool wraps=(i/stride)%m[k]==m[k]-1;
                int j=wraps?i-stride*(m[k]-1):i+stride;
                v[i].nb[k]=j*8+(wraps?(1<<k):0);
                stride*=m[k];
            }
        }
    }
};

