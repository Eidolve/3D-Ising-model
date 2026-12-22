"""A full subcritical interval that passes every pairwise slope at order 25."""
from fractions import Fraction as Q
from itertools import product
from math import comb, log
from phase import poly, at, terms

X0=Q(87,200)


def walks(length):
    # Fix the first oriented bond. Each block afterward can ignore all
    # earlier history except that bond, so this counts length-1 new steps.
    used={(0,0,0),(1,0,0)}
    steps=[v for v in product((-1,0,1),repeat=3) if sum(map(abs,v))==1]
    def extend(x,y,z,left):
        if left==0:
            return 1
        count=0
        for i,j,k in steps:
            p=(x+i,y+j,z+k)
            if p not in used:
                used.add(p)
                count+=extend(*p,left-1)
                used.remove(p)
        return count
    return extend(1,0,0,length-1)


def mul(p,q):
    out=[0]*(len(p)+len(q)-1)
    for i,v in enumerate(p):
        for j,w in enumerate(q):
            out[i+j]+=v*w
    return out


def positive(n):
    f,g=poly(n),poly(n+1)
    f,g=mul(f,mul(f,f)),mul(g,mul(g,g))
    p=[v*n**5-(f[i] if i<len(f) else 0)*(n+1)**5 for i,v in enumerate(g)]
    # Coefficients after X=X0*y/(1+y), with positive denominator removed.
    d=len(g)-1
    c=[v*X0.numerator**i*X0.denominator**(d-i) for i,v in enumerate(p)]
    return all(sum(comb(d-i,k-i)*c[i] for i in range(k+1))>0 for k in range(d+1))


if __name__=='__main__':
    count=walks(8)
    t=Q(2053,10000)
    assert ((1-t)/(1+t))**2<X0 and count*t**7<1
    print('extensions, upper factor',count,float(count*t**7))
    N=max(j for j,_,_ in terms)+1
    for n in range(1,N):
        assert positive(n)
    print('adjacent inequalities, all pairs',N-1,N*(N-1)//2)
    a=[at(poly(n),X0)/n**2 for n in range(1,N+1)]
    print('K0',-log(X0)/4)
    print('largest slope at K0, starting n',
          max((log(v/w)/log((n+1)/n),n) for n,(v,w) in enumerate(zip(a,a[1:]),1)))

