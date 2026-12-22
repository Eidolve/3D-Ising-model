"""Bounds on the normalized second layer eigenfunction at K=0.221654626.
g++ -O3 -std=c++20 -march=native -fopenmp phi.cpp -o phi
OMP_NUM_THREADS=2 python phi.py
"""
import csv
from fractions import Fraction as R
from math import factorial,isqrt
from pathlib import Path
import subprocess

DIR=Path(__file__).resolve().parent
C=1<<60
F=1<<44


def weights():
    x=R(-443309252,10**9)
    lo=sum(x**j/factorial(j) for j in range(40))
    hi=lo+x**40/factorial(40)
    coeff=[int(C*lo**j) for j in range(26)]
    assert coeff==[int(C*hi**j) for j in range(26)]
    return coeff


def radius(a):  # Upper rational square root.
    return R(isqrt(int(a*F**2))+1,F)


def bound(q,p,rows,t):
    n=q*q
    N=1<<(n-1)
    hist=[a[1:] for k,a in rows if k=='T' and a[0]==q]
    assert sum(count for i,j,count in hist)==N*8*n
    lo=R(t,C)
    hi=R(t+1,C)
    tr=sum(count*(hi**(i+j)+p*(hi if p>0 else lo)**(i+n-j))
           for i,j,count in hist)/(8*n)
    [(r,origin,m,sym,res)]=[a[2:] for k,a in rows if k=='V' and a[:2]==[q,p]]
    mu=R(r,F)
    # Bound error in units of the least integer bit of the vector.
    size=F
    err=0
    for a in [1]+[R(165,100)]*n+[1]:
        e=1+R(size,C)
        err=a*err+e
        size=a*size+e
        assert size<2**63-100*F
    # Orthogonal projection onto the space of geometric invariants.
    minimum=R(isqrt(m*F),F)-R((q+3)*sym,F)*radius(N)
    maximum=R(isqrt((m+1)*F)+1,F)
    assert minimum>0 and 0<mu<100
    residual=(res+err+1)*radius(N)/F/minimum
    # The sector is positive definite. Its trace bounds every eigenvalue
    # other than the one found by the residual.
    other=tr-(mu-residual)
    assert 0<=other<mu-residual
    dist=R(3,2)*residual/(mu-other)
    lower=R(origin,F)/maximum-dist
    upper=R(origin,F)/minimum+dist
    assert lower>0
    return lower,upper,mu,residual,tr


def output(rows,t):
    with (DIR/'phi.csv').open('w') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(['q','parity','raw_mu','residual_bound','sector_trace_bound',
                    'origin_lower','origin_upper','max_phi_lower','max_phi_upper'])
        def up(x): return f'{(int(x*10**10)+1)/10**10:.10f}'
        def down(x): return f'{int(x*10**10)/10**10:.10f}'
        for q in (3,4,5):
            a,b=[bound(q,p,rows,t) for p in (1,-1)]
            low=b[0]/a[1]
            high=b[1]/a[0]
            assert high*high<3
            for p,(x,y,mu,res,tr) in ((1,a),(-1,b)):
                w.writerow([q,p,float(mu),up(res),up(tr),down(x),up(y),down(low),up(high)])
            print(q,down(low),up(high))


if __name__=='__main__':
    coeff=weights()
    table=subprocess.check_output([str(DIR/'phi')],input=' '.join(map(str,coeff)),text=True)
    rows=[(k,list(map(int,a))) for k,*a in csv.reader(table.splitlines())]
    output(rows,coeff[1])
