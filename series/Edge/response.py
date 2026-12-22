"""Additional information from the root's response at imaginary field."""
from fractions import Fraction as F
import csv, sys
from pathlib import Path
from support import D, S, V, exact
from inverse import show


def solve(m, init):
    """Minimize the integral of a square with prescribed low coefficients.

    Solve Hankel orthogonality over the rationals. The matrix is the Gram
    matrix after multiplication by t**len(init).
    """
    r=len(init)
    n=(len(m)+1-r)//2
    A=[[m[i+j+r] for j in range(n)] +
       [-sum(c*m[i+j] for j,c in enumerate(init))] for i in range(n)]
    for i in range(n):
        p=A[i][i]
        if p<=0:raise ArithmeticError('nonpositive pivot')
        for k in range(i+1,n):
            scale=A[k][i]/p
            for j in range(i+1,n+1):
                A[k][j]-=scale*A[i][j]
    out=[F(0)]*n
    for i in reversed(range(n)):
        out[i]=(A[i][-1]-sum(c*d for c,d in zip(A[i][i+1:],out[i+1:])))/A[i][i]
    return init+out


def resolvent(m,p,H,A):
    v=F(p,V)
    z=h=F(H,S)
    b=v*F(A,S)
    for _ in range(6):
        if z*b>=1:raise ArithmeticError('phase crossed pi/2')
        z=(z+b)/(1-z*b)
    a=h*h/(1+h*h)
    R=z*(1+h*h)/h
    nu=[R]
    for val in m:
        nu.append(F(val,m[0])+a*nu[-1])
    u=[x-y for x,y in zip(nu,nu[1:])]
    P=solve(u,[F(1)])
    Q=solve(nu,[F(1),-(3+2*a)/(6*a)])
    dot=lambda poly,w:sum(c*d for c,d in zip(poly,w))
    # (1-t)*P^2/t and Q^2/t^2 reduce by orthogonality.
    chi=R+a*(dot(P[1:],u)-R)
    fourth=-2*R+3*a*(dot(Q[2:],nu)+Q[1]*dot(Q[1:],nu))
    return R,chi,fourth


if __name__=='__main__':
    with (Path(sys.argv[1]) if len(sys.argv)>1 else D.parent/'order25.csv').open() as f:
        terms=[tuple(map(int,row)) for row in list(csv.reader(f))[1:]]
    with (D/'sectors.csv').open() as src,(D/'response.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['tanhK_times_1e6','chi_linear','R','chi_resolvent','minus_chi4_over_2_resolvent'])
        for row in csv.reader(src):
            cutoff,n,p,H,A,L=map(int,row)
            if cutoff!=14:continue
            m=exact(p,terms)
            R,chi,fourth=resolvent(m,p,H,A)
            w.writerow([p,*[show(x,True) for x in (F(L,10**9),R,chi,fourth)]])
            f.flush()
