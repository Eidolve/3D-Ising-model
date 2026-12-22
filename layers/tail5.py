"""Residual trace intervals for A = T_5 / (18.09492363159444 * exp(75K))."""
import csv
from pathlib import Path
from math import exp,log,sqrt
from statistics import mean,stdev

D=Path(__file__).resolve().parent


def rows(name):
    with open(D/name) as f:
        return list(csv.DictReader(f))


def samples(name,p,n):
    data=[r for r in rows(name) if int(r['parity'])==p]
    proj=[float(r['m'+str(n)]) for r in data if int(r['sample'])<0]
    random={int(r['sample']):float(r['m'+str(n)]) for r in data if int(r['sample'])>=0}
    return proj,[random[k] for k in range(128)]


def summary():
    lam=exp(75*.221654626)*18.09492363159444
    r=rows('rotated.csv')
    print('A = T /',lam, 'rotated tr(A^3)', float(r[-1]['tr_T3'])/lam**3)
    output={}
    for n in [3,5,10]:
        even,x=samples('tail.csv',1,n)
        odd,y=samples('tail2.csv',-1,n)
        proj=sum(even+odd)
        sample=[a+b for a,b in zip(x,y)]
        t=mean(sample)
        l,r=(.7,1.55) if n==10 else (.6,1.55)
        val=proj+t
        lo=proj+t/r
        hi=proj+t/l
        err=stdev(sample)/sqrt(len(sample))
        prob=sum(exp(-len(sample)*(u-1-log(u))/2) for u in (l,r))
        print(n,'11 modes',proj,'estimate',val,'SE',err,'interval',lo,hi,'failure',prob)
        output[n]=(val,lo,hi)
        if n==5:print('log S5 (up to scale rounding)',*map(log,output[n]))
    # Trace of (I-P) A^10 using the projection onto the specified modes.
    for count in [2,7]:
        ne,no=(1,1) if count==2 else (2,5)
        missed=sum(even[ne:]+odd[no:])+t/l
        print(count,'modes upper relative error',sqrt(missed/output[10][1]))
    print('lower error at 1 mode',(.7742878)**5/sqrt(output[10][2]))
    print('lower error at 6 modes',(.3074600)**5/sqrt(output[10][2]))


if __name__=='__main__':
    summary()
