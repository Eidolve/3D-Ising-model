// Matrix-free T for the periodic 5 x 5 nearest-neighbour layer at zero field.
// Compile with -march=native -O3 -std=c++17 -fopenmp -ffast-math.
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <string>
#include <vector>
using V=std::vector<double>;
using Clock=std::chrono::steady_clock;
constexpr double K=0.221654626;
constexpr int q=5,n=q*q,N=1<<(n-1);
int row_mask=(1<<q)-1,all_mask=(1<<n)-1;
double t=std::exp(-2*K);

V layer(){
    V d(N);
    int left=0;
    for(int k=0;k<q;++k)left|=1<<(q*k);
    int right=left<<(q-1);
    double weights[2*n+1];
    for(int j=0;j<=2*n;++j) weights[j]=std::exp(-K*j);
    #pragma omp parallel for
    for(int s=0;s<N;++s){
        int ex=(s>>1)&~right | (s&left)<<(q-1);
        int ey=(s>>q) | (s&row_mask)<<(n-q);
        d[s]=weights[__builtin_popcount(s^ex)+__builtin_popcount(s^ey)];
    }
    return d;
}

double dot(const V& x,const V& y){
    double z=0;
    #pragma omp parallel for simd reduction(+:z)
    for(int i=0;i<N;++i)z+=x[i]*y[i];
    return z;
}
void axpy(V& x,double y,const V& z){
    #pragma omp parallel for simd
    for(int i=0;i<N;++i)x[i]+=y*z[i];
}
void scale(V& x,double a){
    #pragma omp parallel for simd
    for(int i=0;i<N;++i)x[i]*=a;
}
void apply(const V& x,V& y,const V& d,int parity){
    // Diagonal, then 24 one-bit butterflies. Fuse 12 successive passes in cache.
    constexpr int B=1<<12;
    #pragma omp parallel for
    for(int k=0;k<N;k+=B){
        for(int j=k;j<k+B;++j)y[j]=d[j]*x[j];
        for(int step=1;step<B;step*=2){
            for(int j=k;j<k+B;j+=2*step){
                #pragma omp simd
                for(int i=j;i<j+step;++i){
                    double a=y[i],b=y[i+step];y[i]=a+t*b;y[i+step]=t*a+b;
                }
            }
        }
    }
    // Transpose into small tiles to fit cache for the other 12 passes.
    constexpr int C=64;
    #pragma omp parallel for
    for(int j=0;j<B;j+=C){
        alignas(64) double a[B*C];
        for(int k=0;k<B;++k) std::copy_n(&y[k*B+j],C,a+k*C);
        for(int step=C;step<B*C;step*=2){
            for(int k=0;k<B*C;k+=2*step){
                #pragma omp simd
                for(int i=k;i<k+step;++i){
                    double u=a[i],v=a[i+step];a[i]=u+t*v;a[i+step]=t*u+v;
                }
            }
        }
        for(int k=0;k<B;++k) std::copy_n(a+k*C,C,&y[k*B+j]);
    }
    // Flipping the omitted top bit is complementation in the retained bits.
    #pragma omp parallel for simd
    for(int i=0;i<N/2;++i) {
        double a=y[i], b=y[N-1-i];
        y[i]=(a+parity*t*b)*d[i];y[N-1-i]=(b+parity*t*a)*d[N-1-i];
    }
}

void save(const std::string& path,const V& x){
    std::ofstream(path,std::ios::binary).write((const char*)x.data(),N*sizeof(double));
}
V load(const std::string& path){
    V x(N);
    std::ifstream in(path,std::ios::binary);
    if(!in.read((char*)x.data(),N*sizeof(double)))throw std::runtime_error("missing vector");
    return x;
}

void powers(bool diagonals){
    std::cout<<std::setprecision(16);
    auto T=Clock::now();V d=layer(),x(N),y(N);
    std::cout<<"mode,step,lambda_raw,lambda,relative_residual,seconds\n";
    auto modes=diagonals?std::vector<std::string>{"pc","qc","pd","qd"}:
        std::vector<std::string>{"ground","spin","energy","px","py","qx","qy"};
    for(std::string mode:modes){
        int p=mode=="ground"||mode=="energy"?1:-1;
        auto prev=mode=="ground"||mode=="spin"?V():load(p==1?"ground.vec":"spin.vec");
        int axis=mode=="py"||mode=="qy";
        bool sine=mode[0]=='q';
        double c[q];
        for(int i=0;i<q;++i)c[i]=sine?std::sin(2*M_PI*i/q):std::cos(2*M_PI*i/q);
        int masks[q]={};
        for(int j=0;j<q;++j)for(int k=0;k<q;++k){
            int coord=diagonals?(j+(mode[1]=='c'?k:q-k))%q:(axis?j:k);
            masks[coord]|=1<<(j*q+k);
        }
        #pragma omp parallel for
        for(int i=0;i<N;++i){
            double z=n-2*__builtin_popcount(i);
            if(mode=="ground")x[i]=d[i]*d[i];
            else if(mode=="spin")x[i]=z*d[i];
            else if(mode=="energy")x[i]=z*z*d[i];
            else{
                double s=0;
                for(int j=0;j<q;++j){
                    int mask=masks[j];
                    s+=c[j]*(q-2*__builtin_popcount(i&mask));
                }
                x[i]=s*d[i];
            }
        }
        if(!prev.empty())axpy(x,-dot(x,prev),prev);
        scale(x,1/std::sqrt(dot(x,x)));
        int maxstep=mode=="energy"?24:18;
        for(int k=1;k<=maxstep;++k){
            apply(x,y,d,p);
            if(!prev.empty())axpy(y,-dot(y,prev),prev);
            double r=dot(x,y);
            double res=0;
            #pragma omp parallel for simd reduction(+:res)
            for(int i=0;i<N;++i){double b=y[i]-r*x[i];res+=b*b;}
            res=std::sqrt(res)/r;
            std::cout<<mode<<','<<k<<','<<r<<','<<std::exp(3*n*K)*r<<','<<res<<','<<std::chrono::duration<double>(Clock::now()-T).count()<<std::endl;
            x.swap(y);scale(x,1/std::sqrt(dot(x,x)));
            if(res<5e-9)break;
        }
        save(mode+".vec",x);
    }
}
void basis(bool diagonals){
    V d=layer(),x(N),y(N);
    std::cout<<"parity,mode,lambda,relative_residual\n"<<std::setprecision(17);
    scale(d,1/std::sqrt(18.09492363159444));
    for(int p:{1,-1}){
        std::vector<V> bases;
        std::vector<std::string> names=p==1?std::vector<std::string>{"ground","energy"}:
              std::vector<std::string>{"spin","px","py","qx","qy"};
        if(diagonals&&p==1)continue;
        if(diagonals)for(auto h:{"pc","qc","pd","qd"})names.push_back(h);
        for(auto mode:names){
            x=load(mode+".vec");
            for(auto &a:bases)axpy(x,-dot(a,x),a);
            scale(x,1/std::sqrt(dot(x,x)));
            bases.push_back(x);
            apply(x,y,d,p);
            double lam=dot(x,y);
            axpy(y,-lam,x);
            std::cout<<p<<','<<mode<<','<<lam<<','<<std::sqrt(dot(y,y))/lam<<std::endl;
        }
    }
}
#include <random>
void gaussian(V& x, uint64_t seed){
    #pragma omp parallel for
    for(int block=0;block<N;block+=65536){
        std::mt19937_64 gen(seed+block);
        constexpr int b=1024;
        double u[b],v[b];
        for(int k=block;k<block+65536;k+=2*b){
            for(int i=0;i<b;++i){
                u[i]=((gen()>>12)+.5)*0x1p-52;
                v[i]=((gen()>>12)+.5)*0x1p-52;
            }
            #pragma omp simd
            for(int i=0;i<b;++i){
                double r=std::sqrt(-2*std::log(u[i])),a=2*M_PI*v[i];
                x[k+i]=r*std::cos(a);
                x[k+b+i]=r*std::sin(a);
            }
        }
    }
}

void tail(bool diagonals,int start){
    constexpr int end=128;
    auto t0=Clock::now();
    std::cout<<"parity,sample,m3,m5,m10,seconds\n"<<std::setprecision(16);
    V d=layer(),x(N),y(N);
    // The scale is fixed and divided out of each of the five matrix applications.
    scale(d,1/std::sqrt(18.09492363159444));
    for(int p:{1,-1}){
        std::vector<V> bases;
        std::vector<std::string> names=p==1?std::vector<std::string>{"ground","energy"}:
              std::vector<std::string>{"spin","px","py","qx","qy"};
        if(diagonals&&p==1)continue;
        if(diagonals)for(auto h:{"pc","qc","pd","qd"})names.push_back(h);
        for(auto mode:names){
            x=load(mode+".vec");
            for(auto &a:bases)axpy(x,-dot(a,x),a);
            scale(x,1/std::sqrt(dot(x,x)));
            bases.push_back(x);
        }
        for(int r=(start==0?-int(names.size()):start);r<end;++r){
            if(r<0)x=bases[names.size()+r];
            else {
                gaussian(x,0x9561123482b7ULL*(2*r+(p==1?1:2)+(diagonals?400:0)));
                for(auto &a:bases)axpy(x,-dot(a,x),a);
            }
            apply(x,y,d,p);
            apply(y,x,d,p);
            double m3=dot(x,y);
            apply(x,y,d,p);
            double m5=dot(x,y);
            apply(y,x,d,p);
            apply(x,y,d,p);
            double m10=dot(y,y);
            std::cout<<p<<','<<r<<','<<m3<<','<<m5<<','<<m10<<','<<std::chrono::duration<double>(Clock::now()-t0).count()<<std::endl;
        }
    }
}

int main(int argc,char** argv) {
    if(argc<2||argc>4) throw std::runtime_error("choose powers / basis / tail");
    const std::string mode=argv[1];
    bool diag=argc>=3;
    if (mode=="powers") powers(diag);
    else if (mode=="basis") basis(diag);
    else if (mode=="tail") tail(diag,argc==4?std::stoi(argv[3]):0);
    else throw std::runtime_error("unknown calculation");
}
