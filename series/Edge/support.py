"""Exact support bounds for the bulk Lee-Yang angle distribution.

Inputs v=tanh K=p/10**6. The guaranteed output brackets tan(h_YL).
Only upper-tangent candidates and K values use floating point arithmetic.
"""
from math import comb, atanh
from pathlib import Path
from collections import defaultdict
import csv
import mpmath as mp

D = Path(__file__).resolve().parent
V = 10**6
S = 10**12


def exact(p, terms):
    """Common-denominator moments t^k, t=sin(theta/2)^2."""
    N = max(j for j, _, _ in terms)
    a,b=(V-p)**2,(V+p)**2
    c=[b**(3*N)]+[0]*N
    for j,l,C in terms:
        r=3*j-l
        c[j]+=C*a**r*b**(3*N-r)
    return [4**(N-k)*(comb(2*k,k)*c[0]+2*sum((-1)**j*comb(2*k,k-j)*c[j]
                                                  for j in range(1,k+1)))
            for k in range(N+1)]


def positive(m,n,x):
    # Sylvester positivity of the form for t-x^2(1-t)/S^2 via exact
    # fraction-free elimination. At the first nonpositive pivot stop.
    R=[(S*S+x*x)*m[i+1]-x*x*m[i] for i in range(2*n-1)]
    A=[R[j:j+n] for j in range(n)]
    den=1
    for j in range(n):
        pivot=A[j][j]
        if pivot<=0:return False
        for k in range(j+1,n):
            for ell in range(k,n):
                v,r=divmod(A[k][ell]*pivot-A[j][ell]*A[j][k],den)
                if r: raise ArithmeticError('nonexact elimination')
                A[k][ell]=v
        den=pivot
    return True


def sharp(m,n):
    # A proposal from eigenvalues followed by exact signs on both sides.
    with mp.workdps(115):
        M=mp.matrix([[mp.mpf(m[i+j])/m[0] for i in range(n)] for j in range(n)])
        N=mp.matrix([[mp.mpf(m[i+j+1])/m[0] for i in range(n)] for j in range(n)])
        L=mp.cholesky(M)**-1
        t=mp.eigsy(L*N*L.T,eigvals_only=True)[0]
        y=int(S*mp.sqrt(t/(1-t)))
    if not positive(m,n,y) or positive(m,n,y+1):
        raise ArithmeticError('failed to enclose sharp value')
    return y+1


if __name__=='__main__':
    import sys
    with (Path(sys.argv[1]) if len(sys.argv)>1 else D.parent/'order25.csv').open() as f:
        terms=[tuple(map(int,row)) for row in list(csv.reader(f))[1:]]
    lo=defaultdict(dict)
    with (D/'sectors.csv').open() as f:
        for row in csv.reader(f):
            m,n,p,h,_,_=map(int,row)
            lo[p][m]=h
    with (D/'edge.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['tanhK_times_1e6','K_display','tree','cycle8','cycle12','cycle14',
                    'upper_9','upper_17','upper_25'])
        for p,b in sorted(lo.items()):
            M=exact(p,terms)
            vals=[b.get(m,0) for m in (2,8,12,14)]+[sharp(M,n) for n in (5,9,13)]
            w.writerow([p,f'{atanh(p/V):.12f}',*vals])
