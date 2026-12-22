"""Integer brackets for the two-scale roots and numerical observations at their midpoint."""
import csv
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import isqrt
from pathlib import Path
from phase import at, poly, root_count, terms

getcontext().prec=70


def crossing(n, a, b):
    # U_n=a/b, U_n=R_{2n}/R_n. The supplied table has one root for each case.
    p=[b*x for x in poly(2*n)]
    for j,c in enumerate(poly(n)):
        p[j]-=4*a*c
    if root_count(p)!=1:
        raise ValueError("Isolate all roots before choosing an extreme.")
    l,r,d=0,1,1
    for _ in range(90):
        m=l+r
        d*=2
        if at(p,F(m,d))>0:
            l,r=m,2*r
        else:
            l,r=2*l,m
    return l,r,d,-(D(l+r)/(2*d)).ln()/4


def ratio(n,k):
    x=(-4*k).exp()
    return at(poly(2*n),x)/(4*at(poly(n),x))


def main():
    with Path(__file__).with_name('window.csv').open('w',newline='') as out:
        w=csv.writer(out,lineterminator='\n')
        w.writerow(['n','max_order','XL_lo_num','XL_hi_num','XH_lo_num','XH_hi_num',
                    'X_den','K_low','K_high','width','midpoint','inner_scale',
                    'p_inner','U_at_reference'])
        for n in range(2,(max(j for j,_,_ in terms)+1)//2+1):
            l,r,d,low=crossing(n,3,4)
            u,v,_,high=crossing(n,9,10)
            mid=(low+high)/2
            m=isqrt(n)
            a=-ratio(m,mid).ln()/D(2).ln()
            t=ratio(n,D('0.221654626'))
            w.writerow([n,2*n-1,l,r,u,v,d,*(f'{x:.15f}' for x in (low,high,high-low,mid)),
                        m,f'{a:.15f}',f'{t:.15f}'])


if __name__=='__main__':
    main()
