"""Independent two-sided bounds from exact bond ordering and periodic transfer.

All matrix operations use nonnegative binary64 numbers. The two small
arithmetic expressions at the end use mpmath intervals. See Pressure.md.
"""
from functools import lru_cache
import numpy as np
from mpmath import iv
from pressure import I, floorval, output_num
import csv, argparse

@lru_cache(maxsize=12)
def counts(a,b,periodic):
    s=np.arange(2**(a*b),dtype=np.uint32)
    e=np.zeros_like(s,dtype=np.uint8)
    for x in range(a):
        for y in range(b):
            i=x+a*y
            if x+1<a or (periodic and a>1):
                j=(x+1)%a+a*y
                e+=((s>>i)^(s>>j))&1
            if y+1<b or (periodic and b>1):
                j=x+a*((y+1)%b)
                e+=((s>>i)^(s>>j))&1
    down=np.zeros_like(e)
    for i in range(a*b):down+=(s>>i)&1
    return e,down

def powers(z,n):
    v=[1.0]
    for _ in range(n): v.append(v[-1]*z)
    return np.array(v)

def weights(a,b,periodic,w,l):
    e,d=counts(a,b,periodic)
    return powers(w,int(e.max()))[e]*powers(l,a*b)[d]

def transfer(f,w,weights_,cut=None):
    # Earlier sites have a vertical bond. A missing bond has weight 1 in both states.
    m=len(f).bit_length()-1
    x=f.copy()
    for i in range(m):
        u=x.reshape(-1,2,2**i)
        p,q=u[:,0],u[:,1]
        t=w if cut is None or i<cut else 1.
        p[:],q[:]=p+t*q,q+t*p
    return x*weights_

def total(x):
    while x.size>1: x=x[::2]+x[1::2]
    return float(x[0])

def normal(x):
    if not (np.min(x)>1e-240 and np.max(x)<1e240):
        raise ArithmeticError('Use moderate couplings and fields')

def upper(a,b,K,h,w,l):
    d=weights(a,b,True,w,l)
    x=d.copy()
    for _ in range(90):
        x=transfer(x,w,d)
        x/=x.max()
    normal(x)
    q=transfer(x,w,d)
    normal(q)
    ratio=q/x
    normal(ratio)
    return 3*K+h+iv.ln(I(float(np.max(ratio)))*(1+I('1e-10')))/(a*b)

def gain(a,b,K,h,w,l,depth):
    d=weights(a,b,False,w,l)
    x=d.copy()
    for _ in range(depth-1):
        x=transfer(x,w,d)
        normal(x)
    cut=a//2+a*(b//2)
    vals=[]
    for m in (cut,cut+1):
        y=transfer(x,w,d,m)
        normal(y)
        vals.append(I(total(y)))
    return K+iv.ln((vals[1]/vals[0])*(1-I('1e-10')))

def both(k,field,depth=9):
    K,h=I(k),I(field)
    if not (K>=0 and K<=1 and h>=0 and h<=1 and 1<=depth<=18):
        raise ValueError('Use 0<=K,h<=1 and 1<=depth<=18')
    w,l=float(iv.exp(-2*K).mid),float(iv.exp(-2*h).mid)
    if not (abs(I(w)-iv.exp(-2*K))<I('1e-15')*w and
            abs(I(l)-iv.exp(-2*h))<I('1e-15')*l):raise ArithmeticError()
    # Exact pressure of an infinite chain with uniform field.
    p=K+iv.ln((1+iv.exp(-2*h))/2+
              iv.sqrt(((1-iv.exp(-2*h))/2)**2+iv.exp(-4*K-2*h)))+h
    p+=gain(14,1,K,h,w,l,depth)+gain(4,4,K,h,w,l,depth)
    return floorval(p),-floorval(-upper(4,4,K,h,w,l))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',default='bounds.csv')
    parser.add_argument('--output',default='combined.csv')
    args=parser.parse_args()
    with open(args.input) as f:
        rows=list(csv.DictReader(f))
    n=max(int(row['nodes']) for row in rows)
    with open(args.output,'w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['K','h','nodes','bond_lower','strip_upper','p_lower','p_upper','m_lower','m_upper'])
        for row in rows:
            if int(row['nodes'])!=n:continue
            k,h=row['K'],row['h']
            low,high=map(output_num,both(k,h))
            a=max(row['p_lower'],low,key=float)
            b=min(row['p_upper'],high,key=float)
            if not float(a)<=float(b):raise ArithmeticError('Inconsistent inputs')
            out.writerow([k,h,n,low,high,a,b,row['m_lower'],row['m_upper']])
            print(k,h,low,high,a,b,flush=True)
if __name__=='__main__':main()
