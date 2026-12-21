// Formal local-density inversion on rectangular pieces of the cubic lattice.
// generate.py supplies primes just below 2^29 and the number of transfer evaluations.
#ifdef __BMI2__
#include <immintrin.h>
#endif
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
static_assert(2 <= N && N <= 25);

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

// The moduli in generate.py are 2^29 minus a small positive integer.
// Two folds suffice for a sum of two products, keeping the reduction vectorizable.
inline Word fold2(Wide x) {
    constexpr Word radix=1u<<29;
    Word delta=radix-prime;
    Wide y=(x&(radix-1))+Wide(Word(x>>29))*delta;
    Word z=Word(y&(radix-1))+Word(y>>29)*delta;
    return z>=prime ? z-prime : z;
}
inline int placebits(int index,int mask) {
#ifdef __BMI2__
    return _pdep_u32(index,mask);
#else
    int out=0;
    for(;mask;mask&=mask-1,index>>=1)if(index&1)out|=mask&(-mask);
    return out;
#endif
}

// Adjacent sites differ in their coordinate sum by exactly one. Stop on the
// central plane, leaving out the fields of this plane until the final product.
Series diagonal(Index dims,const std::vector<Series>& f,Word v) {
    std::vector<Index> sites;
    int half=(dims[0]+dims[1]+dims[2]-3)/2;
    for(int d=0;d<=2*half;++d)
        for(int x=dims[0]-1;x>=0;--x)
            for(int y=dims[1]-1;y>=0;--y)
                if(0<=d-x-y && d-x-y<dims[2])sites.push_back({x,y,d-x-y});
    int n=int(sites.size());
    std::vector<int> last(n);
    auto near=[&](int i,int j) {
        int d=0;
        for(int k=0;k<3;k++) d+=std::abs(sites[i][k]-sites[j][k]);
        return d==1;
    };
    for(int i=0;i<n;++i) for(int j=i+1;j<n;++j) if(near(i,j)) last[i]=j;
    std::vector<int> active;
    std::vector<Series> x(1), tmp;
    x[0][0]=1;
    Word powers[]={1,v,mul(v,v),mul(mul(v,v),v)};
    for(int t=0;t<n;++t) {
        Index site=sites[t];
        int depth=site[0]+site[1]+site[2];
        if(depth>half)break;
        bool middle=depth==half;
        int keep=0, nbr=0, d=0, midbits=0;
        std::vector<int> next;
        for(int j=0;j<int(active.size());++j) {
            int a=active[j];
            if(last[a]==t) {++d;continue;}
            int b=1<<next.size();
            if(near(a,t))nbr|=b;
            auto c=sites[a];
            if(c[0]+c[1]+c[2]==half)midbits|=b;
            keep|=1<<j;
            next.push_back(a);
        }
        int end=1<<next.size(), drop=(int(x.size())-1)^keep;
        int extra[8]={};
        for(int i=1;i<(1<<d);++i)extra[i]=placebits(i,drop);
        tmp.resize(end*2);
        const Series& h=f[position(site,dims)];
        for(int i=0;i<end;++i) {
            int old=placebits(i,keep), contacts=__builtin_popcount(i&nbr);
            int lo=__builtin_popcount(i&~midbits),hi=N-__builtin_popcount(i&midbits);
            const Series& a=x[old];
            Series& out0=tmp[i];
            Series& out1=tmp[i+end];
            for(int j=0;j<lo;++j) out0[j]=out1[j]=0;
            Word m0=powers[contacts];
            Series raw;
            Series& out=middle?out1:raw;
            if(d==1) {
                const auto& b=x[old+drop];
                Word m1=powers[contacts+1];
                for(int j=lo;j<=hi;++j) {
                    Word u=a[j],w=b[j];
                    out0[j]=add(u,w);
                    out[j]=fold2(Wide(u)*m0+Wide(w)*m1);
                }
            } else if(d==0) {
                for(int j=lo;j<=hi;++j) {
                    out0[j]=a[j];
                    out[j]=fold2(Wide(a[j])*m0);
                }
            } else {
                for(int j=lo;j<=hi;++j) {
                    Word u=a[j];
                    Wide w=Wide(u)*m0;
                    for(int l=1;l<(1<<d);++l) {
                        Word r=x[old+extra[l]][j];
                        u=add(u,r);
                        w+=Wide(r)*powers[contacts+__builtin_popcount(l)];
                    }
                    out0[j]=u;
                    out[j]=w%prime;
                }
            }
            if(!middle) {
                for(int j=lo+1;j<=N;++j) {
                    Wide s=0;
                    for(int k=lo;k<j;++k) s+=Wide(raw[k])*h[j-1-k];
                    out1[j]=s%prime;
                }
                out1[lo]=0;
            }
        }
        next.push_back(t);
        active.swap(next);
        x.swap(tmp);
    }
    // The middle-plane reflection reverses the index order on the plane.
    // It pairs complementary locations, preserving their spin values.
    std::vector<Series> fields(x.size());
    fields[0][0]=1;
    Series z;
    for(int s=0;s<int(x.size());++s) {
        int k=__builtin_popcount(s);
        if(s)fields[s]=product(fields[s&(s-1)],f[position(sites[active[__builtin_ctz(s)]],dims)],N-k);
        int t=0;
        for(int j=0;j<int(active.size());++j)t=t*2+((s>>j)&1);
        if(t<s) continue;
        auto val=product(product(x[s],x[t],N-k),fields[s],N-k);
        for(int j=k;j<=N;++j)z[j]=add(z[j],t==s ? val[j-k]:add(val[j-k],val[j-k]));
    }
    return z;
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
    Series z;
    if (a*b>=18 && (a+b+c)%2) {
        z=diagonal({a,b,c},f,v);
    } else {
        std::vector<Series> x(states), layer(states);
        Word power[]={1,v,mul(v,v)};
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
    if(prime >= (1u<<29) || prime < (1u<<29)-128) return 2;
    inverse[1] = 1;
    for (int i=2; i<=N; ++i) inverse[i] = prime-mul(prime/i,inverse[prime%i]);
    for (int v=0; v<std::atoi(argv[2]); ++v) {
        // V=1 is the independent-site limit.
        Series result;
        if (v==1) {
            for (int k=1;k<=N;++k) result[k]=k%2 ? 1 : prime-1;
        } else result=bulk(v);
        for (int i=1; i<=N; ++i) std::printf("%u%c",result[i],i==N?'\n':' ');
    }
}

