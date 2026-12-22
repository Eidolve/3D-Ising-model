"""Exact proof by integer Bernstein coefficients for the four-site inequality."""
from fractions import Fraction
from math import comb, factorial
import numpy as np
from sympy.polys.rings import ring
from sympy.polys.domains import ZZ
from functools import lru_cache

R,g,d,e=ring("g,d,e",ZZ)
B=1785838

def row(A,T):
    typ=(0,1,1,2,1,3,2,4,1,2,3,4,2,4,4,5)
    u=[R.one,R.zero,g,d,R.zero,e]
    def terms(mask):
        M=[[0]*6 for _ in range(6)]
        for S in range(16):
            M[typ[S]][typ[S^mask]]+=(-1)**(int(S&A).bit_count())
        t=[sum((M[i][j]+M[j][i])*u[j] for j in range(6)) for i in (2,3,5)]
        v=sum(u[i]*u[j]*M[i][j] for i in (0,2,3,5) for j in (0,2,3,5))
        return v,t+[M[1][4]+M[4][1],M[4][4],-M[1][1]]
    N,n=terms(T)
    D,b=terms(0)
    return [D*x-N*y for x,y in zip(n,b)]

def conditions(H,C):
    # Restrict to 1/4 <= g <= 2/5, 4/25 <= d <= 1/3, 1/16 <= e <= 1.
    reject=[5*(g-d)-(1-g)**2,d*(1+d)-2*g*g,e-g*g,
            (1-e)**4-((1+2*d+e)**2-16*g*g)*(1-2*d+e)**2]
    two=(H+B*g)*(1-g)-C*(1+g)
    L=1+d-2*g*g
    Z=d*(1+d-2*g)+2*g*(1-g)
    tri=two*L**2-(H+B*g)*(1-g)*g*(1-d)*(d-g*g)
    rows=[row(3,3),row(7,3),row(15,15)]
    cof=[x[1]*y[2]-y[1]*x[2] for x,y in zip(rows[1:]+rows[:1],rows[2:]+rows[:2])]
    det,_,_,a,b,t=[sum(k*x for k,x in zip(cof,col)) for col in zip(*rows)]
    prove=[*cof,det,b,-a*L-2*b*Z,C*det*L**2-(H+B*g)*(t*L**2-a*Z*L-b*Z**2)]
    return reject+[two,tri],prove

def transform(M,A,i):
    return np.moveaxis(np.tensordot(M,np.moveaxis(A,i,0),axes=(1,0)),0,i)

def coefficients(f):
    degrees=[int(f.degree(x)) for x in (g,d,e)]
    A=np.zeros(tuple(x+1 for x in degrees),dtype=object)
    for monomial,k in f.items():
        A[monomial]=int(k)
    for i,(n,(l,r,q)) in enumerate(zip(degrees,((5,8,20),(12,25,75),(1,16,16)))):
        # Coefficients of x^j in degree-n Bernstein basis on [l/q,r/q],
        # multiplied by n! q^n.
        M=np.zeros((n+1,n+1),dtype=object)
        for k in range(n+1):
            for j in range(n+1):
                M[k,j]=sum(comb(j,t)*l**(j-t)*(r-l)**t*comb(k,t)*(factorial(n)//comb(n,t)) for t in range(min(j,k)+1))*q**(n-j)
        A=transform(M,A,i)
    return A

@lru_cache(None)
def splitmatrix(n,side):
    M=np.zeros((n+1,n+1),dtype=object)
    for k in range(n+1):
        for j in range(k+1):
            M[k,j]=comb(k,j)*2**(n-k)
    return M[::-1,::-1] if side else M

def split(A,i,side):
    return transform(splitmatrix(A.shape[i]-1,side),A,i)

def cover(reject,prove,width=(180,208,1125),depth=0):
    if any(A.max()<0 for A in reject):
        return 1
    prove=[A if A is not None and A.min()<=0 else None for A in prove]
    if not any(A is not None for A in prove):return 1
    if depth>60:
        raise ArithmeticError([i for i,x in enumerate(prove) if x is not None])
    i=width.index(max(width))
    w=list(width)
    w=[2*a if j!=i else a for j,a in enumerate(w)]
    return sum(cover([split(A,i,s) for A in reject],
                     [None if A is None else split(A,i,s) for A in prove],w,depth+1) for s in (0,1))

def bound(H,C):
    sets=conditions(H,C)
    print('Intercept and target:',H,C)
    data=[[coefficients(p) for p in ps] for ps in sets]
    print('Terminal boxes:',cover(*data))
    P,U=1703471429734,2**40
    x=Fraction(P-U,P+U)
    base=sum(x**j/j for j in range(1,32,2))
    lower=base+Fraction(1,6*C)
    print('Decimal floor given corresponding susceptibility input:', '0.%016d'%(lower*10**16//1))

if __name__=='__main__':
    bound(309561,442000)  # ResponseBound.md
    bound(282100,428000)  # Shell.md
