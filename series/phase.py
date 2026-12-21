"""A nonnegative Riesz mean of the bulk Lee-Yang coefficients.

All polynomial and root bracketing operations below use integers. Only
the displayed K values and fixed-coupling samples use decimal arithmetic.
"""
from pathlib import Path
import csv
from math import comb
from decimal import Decimal as D, getcontext

getcontext().prec=80
HERE=Path(__file__).resolve().parent
with (HERE/'order25.csv').open() as f:
    terms=[tuple(map(int,row)) for row in list(csv.reader(f))[1:]]


def poly(n):
    """Low-to-high coefficients of n^2 R_n at X=exp(-4 K)."""
    p=[n*n]+[0]*(3*n-3)
    for j,k,c in terms:
        if j<n:
            p[3*j-k]+=2*(n-j)**2*c
    return p


def at(p,x):
    v=0
    for a in reversed(p):
        v=v*x+a
    return v


def variations(q):
    """Descartes variations of (1+y)^d q(y/(1+y)) for 0<X<1."""
    d=len(q)-1
    c=[sum(q[i]*comb(d-i,k-i) for i in range(k+1)) for k in range(d+1)]
    signs=[x>0 for x in c if x]
    return sum(a!=b for a,b in zip(signs,signs[1:]))


def root_count(q):
    """Descartes' rule and integer affine substitution on dyadic intervals."""
    v=variations(q)
    if v<=1:
        return v
    d=len(q)-1
    left=[c<<(d-i) for i,c in enumerate(q)]
    right=[sum(left[i]*comb(i,k) for i in range(k,d+1)) for k in range(d+1)]
    return root_count(left)+int(right[0]==0)+root_count(right)


def crossing(p,n):
    # p(X)^2 - n^3 = 0. Descartes counts positive roots in y=X/(1-X).
    q=[0]*(2*len(p)-1)
    for i,a in enumerate(p):
        for j,b in enumerate(p):
            q[i+j]+=a*b
    q[0]-=n**3
    v=root_count(q)
    # Opposite endpoint signs hold for all n>=2. One sign-changing
    # bracket always survives, even if Descartes gives several variations.
    l,r=0,1
    den=1
    for _ in range(90):
        m=l+r
        den*=2
        a=0
        z=1
        for c in reversed(p):
            a=a*m+z*c
            z*=den
        if a*a>n**3*den**(2*len(p)-2):
            l,r=m,2*r
        else:
            l,r=2*l,m
    return v,l,r,den,-(D(l+r)/(2*den)).ln()/4


def main():
    grid=['0','0.12','0.2','0.221654626','0.24','0.32','0.5']
    with (HERE/'phase.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['n','degree','roots_in_unit_interval','derivative_roots_in_unit_interval','X_left_num','X_right_num','denominator','K_cross','L_n_approx']+
                   ['R_at_'+k for k in grid])
        for n in range(2,max(j for j,_,_ in terms)+2):
            p=poly(n)
            v,l,r,d,K=crossing(p,n)
            values=[at(p,(-4*D(k)).exp())/n**2 for k in grid]
            rcrit=root_count([i*c for i,c in enumerate(p)][1:])
            low=K*max(D(0),1-D(9)*(n*n+1)/(4*n**3)).sqrt()
            w.writerow([n,len(p)-1,v,rcrit,l,r,d,f'{K:.16f}',f'{low:.16f}']+[f'{u:.16f}' for u in values])
            if n in (3,6,12,24,26):
                print(f'n={n:2d}   K_cross={K:.9f}   R_n(0.221654626)={values[3]:.9f}')


if __name__=='__main__':
    main()
