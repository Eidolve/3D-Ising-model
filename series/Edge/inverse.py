"""Extremal inverse moments of the admissible angular law."""
from fractions import Fraction as F
import csv
import sys
from pathlib import Path
from support import D, S, exact


def monic(m):
    """Monic orthogonal polynomial of degree n from moments 0..2n-1."""
    n=len(m)//2
    A=[m[i:i+n+1] for i in range(n)]
    den=1
    for i in range(n):
        p=A[i][i]
        if p<=0:raise ArithmeticError('nonpositive moment pivot')
        for k in range(i+1,n):
            for j in range(i+1,n+1):
                num,r=divmod(A[k][j]*p-A[i][j]*A[k][i], den)
                if r: raise ArithmeticError('nonexact elimination')
                A[k][j]=num
        den=p
    out=[F(0)]*n+[F(1)]
    for i in reversed(range(n)):
        out[i]=-sum(c*d for c,d in zip(A[i][i+1:],out[i+1:]))/A[i][i]
    return out


def extremal(m,h=0):
    if h:
        a,b=h*h,h*h+S*S
        out=monic([(a+b)*y-b*z-a*x for x,y,z in zip(m,m[1:],m[2:])])
        padded=[0,0]+out+[0,0]
        q=[a*z-(a+b)*y+b*x for x,y,z in zip(padded,padded[1:],padded[2:])]
    else:
        q=monic(m)
    # Integrate q(t)/t and q(t)/t^2 against the quadrature law.
    m1=-sum(c*d for c,d in zip(q[1:],m))/q[0]
    m2=-sum(c*d for c,d in zip(q[1:],[m1]+m))/q[0]
    return m1/m[0],(3*m2-2*m1)/m[0]


def show(x,upper):
    p=x.numerator*10**9
    d=x.denominator
    n=-(-p//d) if upper else p//d
    return f'{n//10**9}.{n%10**9:09}'


if __name__=='__main__':
    with (Path(sys.argv[1]) if len(sys.argv)>1 else D.parent/'order25.csv').open() as f:
        terms=[tuple(map(int,row)) for row in list(csv.reader(f))[1:]]
    with (D/'edge.csv').open() as src,(D/'inverse.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['tanhK_times_1e6','chi_low','chi_high','minus_chi4_over_2_low','minus_chi4_over_2_high'])
        for row in csv.DictReader(src):
            p=int(row['tanhK_times_1e6'])
            m=exact(p,terms)
            lo=extremal(m)
            hi=extremal(m,int(row['cycle14']))
            w.writerow([p,*[s for x,y in zip(lo,hi) for s in (show(x,False),show(y,True))]])
