"""Generate exact cosine-moment polynomials for the cubic or square Ising ferromagnet."""
import csv
from math import comb,isqrt,prod
from pathlib import Path
import subprocess
import sys
import tempfile
import concurrent.futures

# All primes < 2^29 so even 26 unreduced products fit in 64 bits.
PRIMES = (536870909,536870879,536870869,536870849,536870839,536870837,536870819)



def norm_bound(n,dim):
    """Upper bound for the l1 norm at each order from the deletion tree."""
    def multiply(a,b):
        return [sum(a[j]*b[k-j] for j in range(k+1)) for k in range(n+1)]
    def step(last,d):
        factors=[1]+[0]*n
        for _ in range(d):
            factors=multiply(factors,[1]+[2*x for x in last[1:]])
        out=[0]
        for k in range(n):
            out.append(factors[k]+sum(factors[k-j]*out[j] for j in range(1,k+1)))
        return out
    u=[0]*(n+1)
    for _ in range(n-1):
        u=step(u,2*dim-1)
    return step(u,2*dim)


def projection(m):
    costs=[]
    for cap in range(1,m+1):
        a=[0]
        for t in range(1,m+1):
            a.append(min(a[t-j]+1+isqrt(4*j-1) for j in range(1,min(t,cap)+1)))
        costs.append(cap+a[m])
    return min(costs)


def degree(m,dim):
    return dim*m-(projection(m) if dim==3 else 1+isqrt(4*m-1))


def constraints(known,m,dim):
    """C_m(V) at V=1 up to order m-1, expressed as powers of V-1."""
    # 4^m A_m = binom(2m,m) + 2 sum_j binom(2m,m-j) V^(-dj) C_j(V).
    # A_m is zero modulo (V-1)^m.
    q=[-comb(2*m,m)//2*comb(dim*m,k) for k in range(m)]
    for j,row in enumerate(known,1):
        c=comb(2*m,m-j)
        for i,v in enumerate(row):
            for k in range(m):
                q[k]-=c*v*comb(dim*(m-j)+i,k)
    return q


def from_shifted(q):
    """Change basis from V-1 to V."""
    return [sum((-1)**(j-i)*comb(j,i)*q[j] for j in range(i,len(q))) for i in range(len(q))]


def evalp(row,x):
    r=0
    for a in reversed(row):
        r=x*r+a
    return r


def interpolate(samples,p):
    """Newton interpolation of values at distinct field elements."""
    out=[0]*len(samples)
    basis=[1]
    for x,y in samples:
        scale=(y-evalp(out,x))*pow(evalp(basis,x),-1,p)%p
        for i,c in enumerate(basis):
            out[i]+=c*scale
        basis=[(a-x*b)%p for a,b in zip([0]+basis,basis+[0])]
    return [c%p for c in out]


def recover(tables,n,dim=3):
    """tables[p][V] is a list of densities for orders 1 through n."""
    bounds=norm_bound(n,dim)
    M=prod(tables)
    if M<=2*max(bounds):
        raise ArithmeticError('Need more moduli')
    weights=[(M//p)*pow(M//p,-1,p) for p in tables]
    known=[]
    for m in range(1,n+1):
        r=degree(m,dim)
        # Exactly 52 compact 25-site shapes attain 48 bonds.
        leading=[-1300] if (dim,m)==(3,25) else []
        tail=r+1-m-len(leading)
        if tail<0:
            q=constraints(known,m,dim)
            if any(q[r+1:]):
                raise ArithmeticError((m,'Degree bound'))
            row=from_shifted(q[:r+1])
        else:
            q=constraints(known,m,dim)+[0]*tail+leading
            polys=[]
            for p,T in tables.items():
                xs=sorted(x for x in T if x!=1)
                if len(xs)<tail:
                    raise ArithmeticError((m,'Need more samples'))
                pairs=[]
                for x in xs[:tail]:
                    w=x-1
                    y=(-T[x][m-1]-evalp(q,w))*pow(w,-m,p)
                    pairs.append((w,y%p))
                vals=interpolate(pairs,p)
                polys.append(from_shifted(q[:m]+vals+leading))
            row=[(sum(a*b for a,b in zip(weights,col))+M//2)%M-M//2 for col in zip(*polys)]
        if not sum(map(abs,row))<=bounds[m]:
            raise ArithmeticError((m,'Magnitude bound'))
        if any((evalp(row,x)+vals[m-1])%p for p,T in tables.items() for x,vals in T.items()):
            raise ArithmeticError((m,'Interpolation disagreement'))
        known.append(row)
        for k,x in enumerate(row):
            if x:
                yield m,k,x

def generate(binary,n,jobs,square=False):
    dim=2 if square else 3
    bound=max(norm_bound(n,dim))
    moduli=[]
    for p in PRIMES:
        moduli.append(p)
        if prod(moduli)>2*bound:
            break
    # Recover in increasing order using the Taylor data at V=1.
    samples=max(degree(k,dim)+1-k-int(k==25 and dim==3) for k in range(1,n+1))
    def worker(p):
        output=subprocess.check_output([binary,str(p),str(samples+1)],text=True)
        table={i:list(map(int,row.split())) for i,row in enumerate(output.splitlines())}
        print(f'Finished modulus {p}',file=sys.stderr,flush=True)
        return table
    with concurrent.futures.ThreadPoolExecutor(max_workers=jobs) as pool:
        tables=dict(zip(moduli,pool.map(worker,moduli)))
    yield from recover(tables,n,dim)


def main():
    n = int(sys.argv[1]) if len(sys.argv)>1 else 23
    jobs = int(sys.argv[2]) if len(sys.argv)>2 else 3
    square = len(sys.argv)>3 and sys.argv[3]=='square'
    limit = 25
    if not 2 <= n <= limit:
        raise SystemExit(f"Use orders 2 through {limit}.")
    src = Path(__file__).with_name('legendre.cpp')
    with tempfile.TemporaryDirectory() as folder:
        binary = str(Path(folder)/'coefficients')
        subprocess.run(['g++','-O3','-march=native','-std=c++17',f'-DORDER={n}',
                        *(['-DSQUARE'] if square else []),str(src),'-o',binary],check=True)
        rows = list(generate(binary,n,jobs,square))
    name = 'square' if square else 'order'
    with open(f'{name}{n}.csv','w',newline='') as output:
        writer = csv.writer(output,lineterminator='\n')
        writer.writerow(['order','power','coefficient'])
        writer.writerows(rows)
if __name__=='__main__':
    main()

