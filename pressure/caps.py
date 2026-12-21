"""Two-sided bulk pressure from integer partition sums with 0, 1 or 2 plus caps."""
import csv
from decimal import Decimal, localcontext
from fractions import Fraction as F
from functools import cache, lru_cache
from itertools import combinations_with_replacement
import sys


def logunit(n,d):
    """Lower endpoint of log(n/d) on [1,2]. Remainder below 10^-35."""
    x=F(n-d,n+d)
    s=F(0)
    for i in range(73,0,-2):
        s=x*x*s+F(1,i)
    return 2*x*s


LOG2=logunit(2,1)
SCALE=10**24


@lru_cache(maxsize=2000)
def logint(n):
    j=n.bit_length()-1
    drop=max(j-140,0)
    x=j*LOG2+logunit(n>>drop,1<<(j-drop))
    if j>=10**9:
        raise ArithmeticError("Increase log precision for this input size.")
    return F((x*SCALE)//1,SCALE)


def layer(a,b,p,q):
    """Weights include all transverse interactions and prescribed plus neighbours."""
    (m,c),(n,d)=a,b
    row=(1<<m)-1
    first=sum(1<<(m*j) for j in range(n))
    last=first<<(m-1)
    h=((1<<(m*n))-1)^last
    v=(1<<(m*(n-1)))-1
    faces=([first,last][:c]+[row,row<<(m*(n-1))][:d])
    bonds=2*m*n-m-n+c*n+d*m
    w=[p**(bonds-i)*q**i for i in range(bonds+1)]
    weights=[]
    for x in range(1<<(m*n)):
        i=(((x>>1)^x)&h).bit_count()+(((x>>m)^x)&v).bit_count()
        i+=sum((x&mask).bit_count() for mask in faces)
        weights.append(w[i])
    return weights,bonds


def transfer(x,p,q):
    size=len(x)
    step=1
    while step<size:
        for k in range(0,size,2*step):
            for i in range(k,k+step):
                a,b=x[i],x[i+step]
                x[i],x[i+step]=p*a+q*b,q*a+p*b
        step*=2


def sums(a,b,height,p,q):
    # At length k walk from either cap and close the far face by one dot product.
    w,bonds=layer(a,b,p,q)
    area=a[0]*b[0]
    cap=[p**(area-i)*q**i for i in range(area+1)]
    extra=[cap[i.bit_count()] for i in range(len(w))]
    x=w.copy()
    y=[e*t for e,t in zip(extra,w)]
    for k in range(1,height+1):
        edges=k*bonds+(k-1)*area
        yield k,((sum(x),edges),(sum(y),edges+area),
                 (sum(e*t for e,t in zip(extra,y)),edges+2*area))
        if k==height:
            return
        for u in (x,y):
            transfer(u,p,q)
            for i,t in enumerate(w):
                u[i]*=t


def solve(K,width,height):
    # The choice of a nearby rational affects tightness only.
    with localcontext() as ctx:
        ctx.prec=40
        x=F((2*Decimal(K)).exp()).limit_denominator(800)
    p,q=x.numerator,x.denominator
    lp,lq=logint(p),logint(q)
    err=F(2,SCALE)
    coupling=(lp-lq)/2
    shift=3*(abs(F(K)-coupling)+err)
    ends={}
    for a,b in combinations_with_replacement(
            [(n,c) for n in range(1,width+1) for c in range(3)],2):
        for k,values in sums(a,b,height,p,q):
            for s,(z,e) in enumerate(values):
                f=logint(z)-e*(lp+lq)/2
                ends[a,b,(k,s)]=(f-e*err,f+err)

    @cache
    def reduce(sides):
        if len(sides)==3:
            return ends[sides]
        maximum=height if len(sides)==2 else width
        def interval(k,s):
            return reduce(tuple(sorted(sides+((k,s),))))
        lower=max((interval(b,c)[0]-interval(a,c)[1])/(b-a)
                  for b in range(2,maximum+1) for a in range(1,b) for c in (0,2))
        upper=min((interval(b,1)[1]-interval(a,1)[0])/(b-a)
                  for b in range(2,maximum+1) for a in range(1,b))
        return lower,upper

    for n in range(2,width+1):
        width=n
        reduce.cache_clear()
        lo,hi=reduce(())
        yield K,p,q,n,height,dec(lo-shift),dec(hi+shift,True)


def dec(x,up=False):
    scale=10**12
    n=-((-x*scale)//1) if up else (x*scale)//1
    return str(n//scale)+'.'+str(n%scale).zfill(12)


if __name__=='__main__':
    K,width,height=(sys.argv[1:] or ['0.221654626','4','6'])
    output=csv.writer(sys.stdout,lineterminator='\n')
    output.writerow(['K','p','q','width','height','lower','upper'])
    output.writerows(solve(K,int(width),int(height)))
