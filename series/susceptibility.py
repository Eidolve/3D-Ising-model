"""Inverse Lee--Yang moments at the order-23 crossing and two controls.

Put this file next to order23.csv and phase.py. All inequalities used in
the result are evaluated over the rationals. Decimal printouts are labels.
"""
from fractions import Fraction as F
from decimal import Decimal as D, getcontext
from phase import poly, at, terms

getcontext().prec=50
N=24
DIMS=N//2
IND=range(DIMS)
MAX=F(6)
POLY=poly(N)

def decimal(x):
    return D(x.numerator)/x.denominator

def evaluate(x,lower,upper):
    # For X>169/324 the elementary path bound gives chi<6.
    assert x>F(169,324)
    c=[F(1)]+[F(0)]*(2*DIMS-1)
    for j,k,v in terms:
        if j<len(c):
            c[j]+=v*x**(3*j-k)
    b=[j+2*sum((j-k)*c[k] for k in range(1,j)) for j in IND]
    G=[[(c[i+j]+c[abs(i-j)])/2 for j in IND] for i in IND]
    H=[[(G[i][j]-(c[i+j+1]+c[abs(i-j+1)]+c[abs(i+j-1)]+c[abs(i-j-1)])/4)/2
        for j in IND] for i in IND]
    u=trial(H,c[:DIMS])
    low=2*sum(u[j]*c[j] for j in IND)-quadratic(H,u)
    assert low>lower
    v=trial(G,[upper-2*b[j] for j in IND])
    q=quadratic(G,v)
    for z in (upper,MAX):
        # A concave function of the unknown susceptibility z.
        residual=2*sum(v[j]*(z-2*b[j]) for j in IND)-q-(z**4+2*z)/3
        assert residual>0
    print(f'X={decimal(x):.14f}   K={-decimal(x).ln()/4:.14f}   {float(lower):.6f} < chi < {float(upper):.6f}')

def quadratic(A,v):
    return sum(A[i][j]*v[i]*v[j] for i in IND for j in IND)

def trial(A,b):
    # Floating point supplies a convenient approximate test vector only.
    a=[list(map(float,row))+[float(z)] for row,z in zip(A,b)]
    for j in IND:
        row=[entry/a[j][j] for entry in a[j]]
        for k in IND:
            if k!=j:
                a[k]=[p-a[k][j]*q for p,q in zip(a[k],row)]
        a[j]=row
    return [F(round(row[-1]*10**7),10**7) for row in a]

if __name__=='__main__':
    l,r=F(0),F(1)
    for step in range(54):
        x=(l+r)/2
        if at(POLY,x)**2>N**3:
            l=x
        else:
            r=x
    assert at(POLY,l)**2>N**3>at(POLY,r)**2
    evaluate(r,F('4.850000'),F('5.219610'))
    evaluate(l,F('4.850000'),F('5.219610'))
    evaluate(F('0.5391'),F('4.61000'),F('4.89000'))
    evaluate(F('0.532'),F('4.90000'),F('5.31000'))
