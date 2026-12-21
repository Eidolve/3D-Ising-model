"""Exact Lee-Yang support and susceptibility bounds at the polynomial crossings."""
import csv
from fractions import Fraction as F
from math import comb,isqrt
from pathlib import Path

BASE=Path(__file__).resolve().parent


def edge(X):
    # v=(1-sqrt(X))/(1+sqrt(X)); round its upper bound outward.
    q=10**10
    a=isqrt(X.numerator*q*q//X.denominator)
    w=F(q-a,q+a)
    if not 0<w<F(1,5):
        raise ValueError('Need 0<tanh K<1/5')
    # Rational approximation of the tangent at the angle maximizing the gap.
    b=(1-5*w)/(w*(5-w))
    s=min(F(1),F(isqrt(10000*b.numerator//b.denominator),100))
    p=w*s
    r=(5*p-10*p**3+p**5)/(1-10*p**2+5*p**4)
    z=(s-r)/(1+s*r)
    if not (s>0 and 0<p<F(1,5) and z>0):
        raise ValueError('Failed to prove a positive excluded angle')
    return z**2/(1+z**2)


def moments(X,terms,highest):
    p,q=X.numerator,X.denominator
    d=3*highest
    base=q**d
    powers=[p**i*q**(d-i) for i in range(d+1)]
    cos=[base]+[0]*highest
    for j,l,a in terms:
        if j<=highest:
            cos[j]+=a*powers[3*j-l]
    m=[]
    for k in range(highest+1):
        n=comb(2*k,k)*base+2*sum((-1)**j*comb(2*k,k-j)*cos[j] for j in range(1,k+1))
        m.append(n*4**(highest-k))
    return m


def schur(A):
    # Last diagonal entry after eliminating all preceding variables.
    old=1
    for k in range(len(A)-1):
        pivot=A[k][k]
        if pivot<=0:
            raise ArithmeticError('Singular lower moment block')
        for i in range(k+1,len(A)):
            for j in range(i,len(A)):
                A[i][j]=A[j][i]=(A[i][j]*pivot-A[i][k]*A[k][j])//old
        old=pivot
    return F(A[-1][-1],old)


def limits(X,terms,nodes):
    a=edge(X)
    # m[0] stands for the unknown scaled susceptibility, initially set to zero.
    m=[0]+moments(X,terms,2*nodes-1)
    num,den=a.numerator,a.denominator
    lo=range(nodes,-1,-1)
    hi=range(nodes-1,-1,-1)
    bottom=-schur([[m[i+j] for j in lo] for i in lo])/m[1]
    top=schur([[(num+den)*m[i+j+1]-den*m[i+j+2]-num*m[i+j] for j in hi] for i in hi])/(num*m[1])
    return bottom,top


def rounded(x,up=False,digits=10):
    p,q=x.numerator*10**digits,x.denominator
    v=-(-p//q) if up else p//q
    return str(v//10**digits)+'.'+str(v%10**digits).zfill(digits)


def main():
    with (BASE/'order25.csv').open() as f:
        terms=[tuple(map(int,r)) for r in list(csv.reader(f))[1:]]
    for x in ('0.536625','0.532098'):
        lo,hi=limits(F(x),terms,12)
        print(x,rounded(lo),rounded(hi,True))
    with (BASE/'phase.csv').open() as f, (BASE/'gap.csv').open('w',newline='') as out:
        w=csv.writer(out,lineterminator=chr(10))
        w.writerow(['n','order','X_lower','X_upper','support_lower','chi_lower','chi_upper'])
        for row in csv.DictReader(f):
            n=int(row['n'])
            if n not in (6,12,18,24,26):
                continue
            # GKS lets us replace the endpoints with small outward rationals.
            scale=10**9
            D=int(row['denominator'])
            L=F(int(row['X_left_num'])*scale//D,scale)
            R=F(-(-int(row['X_right_num'])*scale//D),scale)
            for r in sorted({n//2,12,13}):
                lo=limits(R,terms,r)[0]
                hi=limits(L,terms,r)[1]
                # Use the smaller support bound over the entire X interval.
                w.writerow([n,2*r-1,str(L),str(R),rounded(edge(L)),rounded(lo),rounded(hi,True)])


if __name__=='__main__':
    main()
