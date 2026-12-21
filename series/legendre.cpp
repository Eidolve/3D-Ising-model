// Formal local-density inversion on rectangular pieces of the cubic lattice.
// generate.py supplies an odd prime < 2^29 and the number of interpolation points.
#include <algorithm>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <array>

#ifndef ORDER
#define ORDER 23
#endif

using Word = std::uint32_t;
using Wide = std::uint64_t;
constexpr int N = ORDER;
#ifdef SQUARE
constexpr bool square = true;
#else
constexpr bool square = false;
#endif
static_assert(2 <= N && N <= (square ? 25 : 23));

Word prime, inverse[N+1];
inline Word add(Word a, Word b) {
    Word sum = a+b;
    return sum >= prime ? sum-prime : sum;
}
inline Word sub(Word a, Word b) { return a>=b ? a-b : a+prime-b; }
inline Word mul(Word a, Word b) { return Wide(a)*b % prime; }

struct Series {
    Word c[N+1] = {};
    Word& operator[](int i) { return c[i]; }
    Word operator[](int i) const { return c[i]; }
};

// Each operation uses just degrees 0,...,d.
inline Series sum(const Series& a, const Series& b, int d) {
    Series r;
    for (int i=0; i<=d; ++i) r[i] = add(a[i],b[i]);
    return r;
}

inline Series scale(const Series& a, Word s, int d) {
    Series r;
    for (int i=0; i<=d; ++i) r[i] = mul(a[i],s);
    return r;
}

inline Series product(const Series& a, const Series& b, int d) {
    Series r;
    for (int i=0; i<=d; ++i) {
        Wide t = 0;
        for (int j=0; j<=i; ++j) t += Wide(a[j])*b[i-j];
        r[i] = t % prime;
    }
    return r;
}

// Here b[0] = 1.
inline Series divide(const Series& a, const Series& b, int d) {
    Series r;
    for (int i=0; i<=d; ++i) {
        Wide t = 0;
        for (int j=1; j<=i; ++j) t += Wide(b[j])*r[i-j];
        r[i] = sub(a[i],t % prime);
    }
    return r;
}

inline Series logarithm(const Series& a, int d) {
    Series b;
    for (int i=1; i<=d; ++i) b[i] = mul(a[i],i);
    Series r = divide(b,a,d);
    for (int i=1; i<=d; ++i) r[i] = mul(inverse[i],r[i]);
    return r;
}

// An unfinished layer has old bits off the scanned prefix, new bits on it.
struct Site {
    int bit, neighbours;
    Site(int i, int area, int a) {
        int pos = i % area;
        bit = 1 << pos;
        neighbours = (pos%a ? bit>>1 : 0) | (pos>=a ? bit>>a : 0);
    }
    int count(int mask) const { return __builtin_popcount(mask & neighbours); }
};

std::vector<Series> solve_small(int a, int b, int c, Word v) {
    const int area = a*b, states = 1<<area, sites = area*c;
    const Word power[] = {1,v,mul(v,v)};
    std::vector<Series> forward((sites+1)*states), adjoint(states), f(sites), u(sites);
    for (auto& e:f) e[0] = 1;
    Series z;
    for (int d=1; d<=N/2; ++d) {
        // u_i = rho f_i/(1-rho)
        for (int i=0; i<sites; ++i)
            for (int k=1; k<=d; ++k) u[i][k] = add(u[i][k-1],f[i][k-1]);
        forward[0][0] = 1;
        for (int i=0; i<sites; ++i) {
            const auto* prev = forward.data()+i*states;
            auto* next = forward.data()+(i+1)*states;
            Site site(i,area,a);
            Series coeff[3];
            for (int s=0; s<3; ++s) coeff[s] = scale(u[i],power[s],d);
            for (int x=0; x<states; ++x) if (!(x & site.bit)) {
                int y = x | site.bit;
                next[x] = sum(prev[x],prev[y],d);
                next[y] = product(sum(prev[x],scale(prev[y],v,d),d),coeff[site.count(x)],d);
            }
        }
        z = {};
        for (int x=0; x<states; ++x) z = sum(z,forward[sites*states+x],d);


        // One reverse pass differentiates z with respect to every local activity.
        Series numerator = z;
        for (int k=1; k<=d; ++k) numerator[k] = sub(z[k],z[k-1]);
        for (auto& e:adjoint) { e = {}; e[0] = 1; }
        for (int i=sites-1; i>=0; --i) {
            const auto* prev = forward.data()+i*states;
            Site site(i,area,a);
            Series derivative;
            for (int x=0; x<states; ++x) if (!(x & site.bit)) {
                int y = x | site.bit;
                Series a1 = scale(adjoint[y],power[site.count(x)],d);
                Series base = sum(prev[x],scale(prev[y],v,d),d);
                derivative = sum(derivative,product(base,a1,d),d);
                Series inc = product(a1,u[i],d);
                adjoint[y] = sum(adjoint[x],scale(inc,v,d),d);
                adjoint[x] = sum(adjoint[x],inc,d);
            }
            f[i] = divide(numerator,derivative,d);
        }
    }
    for (auto& x:f) x = logarithm(x,N/2);
    return f;
}

constexpr int fit = (N/2+1)/2+3;
constexpr int cut = N/2+3;
using Index = std::array<int,3>;
struct Piece {
    Index shape;
    std::vector<Series> log_f;
};

int position(Index i, Index n) {
    return i[0]+n[0]*(i[1]+n[1]*i[2]);
}

// Translate a rooted correction, including all distinct orientations.
void deposit(const Piece& q, Index shape, std::vector<Series>& dest) {
    Index n=q.shape;
    do {
        if (n[0]>shape[0] || n[1]>shape[1] || n[2]>shape[2]) continue;
        Index perm{0,1,2};
        std::sort(perm.begin(),perm.end(),[n](int i, int j) {return n[i]<n[j];});
        Index i,t;
        for (i[2]=0; i[2]<n[2]; ++i[2])
        for (i[1]=0; i[1]<n[1]; ++i[1])
        for (i[0]=0; i[0]<n[0]; ++i[0]) {
            Index j{i[perm[0]],i[perm[1]],i[perm[2]]};
            auto& w=q.log_f[position(j,q.shape)];
            for (t[2]=i[2]; t[2]<=i[2]+shape[2]-n[2]; ++t[2])
            for (t[1]=i[1]; t[1]<=i[1]+shape[1]-n[1]; ++t[1])
            for (t[0]=i[0]; t[0]<=i[0]+shape[0]-n[0]; ++t[0]) {
                auto& out=dest[position(t,shape)];
                for (int k=1; k<=N/2; ++k) out[k]=add(out[k],w[k]);
            }
        }
    } while(std::next_permutation(n.begin(),n.end()));
}

std::vector<Piece> pieces(Word v) {
    std::vector<Piece> out;
    for (int s=4;s<=fit;++s)
    for (int a=1;3*a<=s && (!square || a==1);++a)
    for (int b=a;a+2*b<=s;++b) {
        int c=s-a-b;
        Index m{a,b,c};
        auto f=solve_small(a,b,c,v);
        std::vector<Series> included(a*b*c);
        for (auto& q:out) deposit(q,m,included);
        for (int i=0;i<a*b*c;++i)
            for (int k=1; k<=N/2;++k) f[i][k]=sub(f[i][k],included[i][k]);
        out.push_back({m,std::move(f)});
    }
    return out;
}

Series activity(const Series& logf) {
    Series f;
    f[0]=1;
    for (int k=1;k<=N/2;++k) {
        for(int j=1;j<=k;++j) f[k]=add(f[k],mul(mul(j,logf[j]),f[k-j]));
        f[k]=mul(f[k],inverse[k]);
    }
    // Return f/(1-rho). Each occupied site supplies its own extra power of rho.
    for (int j=1;j<=N;++j) f[j]=add(f[j],f[j-1]);
    return f;
}

// Kronecker product of vertical edge matrices, truncated for final mirror.
void vertical(std::vector<Series>& x, int area, Word v, bool middle=false) {
    int states=1<<area;
    for (int bit=1;bit<states;bit*=2)
        for (int s=0;s<states;s+=2*bit)
            for (int i=s;i<s+bit;++i) {
                int p=__builtin_popcount(i%bit);
                int next=__builtin_popcount(i/bit);
                int low=next;
                int high=middle ? N-p : N;
                for (int j=low;j<=high;++j) {
                    Word f=x[i][j],g=x[i+bit][j];
                    x[i][j]=add(f,g);
                    x[i+bit][j]=add(f,mul(v,g));
                }
            }
}

Series box(int a, int b, int c, Word v, const std::vector<Piece>& fit_data) {
    int area=a*b, states=1<<area;
    std::vector<Series> f(area*c);
    for(auto& q:fit_data) deposit(q,{a,b,c},f);
    // f holds log(f_i) first, then f_i/(1-rho).
    Series logsum;
    for (auto& h:f) {
        h=activity(h);
        logsum=sum(logsum,logarithm(h,N),N);
    }
    std::vector<Series> x(states), layer(states);
    Word power[]={1,v,mul(v,v)};
    Series z;
    for (int i=0;i<(c+1)/2;++i) {
        const bool middle=2*i+1==c;
        if (i) vertical(x,area,v,middle);
        // layer[s] omits the leading power rho^popcount(s).
        layer[0][0]=1;
        for(int s=1;s<states;++s) {
            int t=s&(s-1), j=__builtin_ctz(s);
            int m=__builtin_popcount(s);
            int h=(j%a+1<a && (t&(2<<j)))+(j+a<area && (t&(1<<(j+a))));
            Series& r=layer[s];
            const auto& left=layer[t];
            const auto& right=f[i*area+j];
            for(int k=0;k<=N-m;++k) {
                Wide u=0;
                for(int l=0;l<=k;++l) u+=Wide(left[l])*right[k-l];
                r[k]=mul(u%prime,power[h]);
            }
        }
        if(!i) {
            for(int s=0;s<states;++s) {
                int m=__builtin_popcount(s);
                for(int k=m;k<=N;++k) x[s][k]=layer[s][k-m];
            }
        } else if (!middle) {
            for(int s=1;s<states;++s) {
                int m=__builtin_popcount(s);
                for(int k=N-m;k>=0;--k) {
                    Wide u=0;
                    for(int l=0;l<=k;++l) u+=Wide(x[s][l])*layer[s][k-l];
                    x[s][k+m]=u%prime;
                }
                for(int k=0;k<m;++k)x[s][k]=0;
            }
        } else {
            // Mirror two equal half-cylinders across the middle layer.
            for(int s=0;s<states;++s) {
                int m=__builtin_popcount(s);
                auto sq=product(x[s],x[s],N-m);
                auto contribution=product(sq,layer[s],N-m);
                for(int k=m;k<=N;++k) z[k]=add(z[k],contribution[k-m]);
            }
        }
    }
    if (!(c%2)) {
        // Sum over subsets of occupied vertical bonds at the mirror.
        for(int bit=1;bit<states;bit*=2)
            for(int s=0;s<states;++s) if(!(s&bit))
                x[s]=sum(x[s],x[s|bit],N);
        Word p[N+1]={1};
        for(int k=1;k<=N;++k)p[k]=mul(p[k-1],sub(v,1));
        for(int s=0;s<states;++s) {
            int m=__builtin_popcount(s);
            for(int k=2*m;k<=N;++k) {
                Wide u=0;
                for(int l=m;l<=k-m;++l) u+=Wide(x[s][l])*x[s][k-l];
                z[k]=add(z[k],mul(u%prime,p[m]));
            }
        }
    } else if(c==1) {
        for (auto& e:x) z=sum(z,e,N);
    }
    Series excess=logarithm(z,N);
    for(int k=1;k<=N;++k) {
        excess[k]=sub(excess[k],mul(inverse[k],area*c));
        if (k>1) excess[k]=sub(excess[k],sub(logsum[k-1],mul(inverse[k-1],area*c)));
    }
    return excess;
}

Series bulk(Word v) {
    constexpr int cubic_weights[]={1,-5,10,-10,5,-1};
    constexpr int square_weights[]={1,-3,3,-1};
    const int* weights=square ? square_weights : cubic_weights;
    auto fit_data=pieces(v);
    Series excess;
    for (int a=1;3*a<=cut && (!square || a==1);++a)
        for (int b=a;a+2*b<=cut;++b)
            for (int c=std::max(b,cut-a-b-(square ? 3 : 5));a+b+c<=cut;++c) {
                int multiplicity=square ? (b==c?1:2) : (a==c ? 1 : (a==b||b==c?3:6));
                int w=multiplicity*weights[cut-a-b-c];
                excess=sum(excess,scale(box(a,b,c,v,fit_data),Word(int(prime)+w)%prime,N),N);
            }
    // Lagrange inversion gives [u^n]rho = [t^(n-1)](1-t)^n exp(n E'(t))/n.
    Series density;
    for (int n=1; n<=N; ++n) {
        Series ex;
        ex[0] = 1;
        for (int k=1; k<n; ++k) {
            Wide t = 0;
            for (int j=1; j<=k; ++j)
                t += Wide(sub(mul(excess[j+1],j*(j+1)),1))*ex[k-j];
            ex[k] = mul(mul(t%prime,inverse[k]),n);
        }
        density[n] = mul(inverse[n],ex[n-1]);
    }
    return density;
}

int main(int argc, char** argv) {
    if (argc != 3) return 1;
    prime = std::atoi(argv[1]);
    inverse[1] = 1;
    for (int i=2; i<=N; ++i) inverse[i] = prime-mul(prime/i,inverse[prime%i]);
    for (int v=0; v<std::atoi(argv[2]); ++v) {
        Series result = bulk(v);
        for (int i=1; i<=N; ++i) std::printf("%u%c",result[i],i==N?'\n':' ');
    }
}

