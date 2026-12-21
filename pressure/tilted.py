"""A graph cover bound using a square turned 45 degrees and a layer of 18 sites."""
from functools import lru_cache
import csv
import argparse
import numpy as np
from mpmath import iv
from pressure import I, floorval, output_num
from strip import powers, transfer, normal

@lru_cache(maxsize=1)
def counts():
    state = np.arange(1<<18, dtype=np.uint32)
    edges = np.zeros_like(state, dtype=np.uint8)
    down = np.zeros_like(edges)
    for y in range(3):
        for x in range(6):
            i = x+6*y
            down += (state>>i)&1
            east = (x+1)%6+6*y
            north = i+6 if y<2 else (x+3)%6
            for j in (east, north):
                edges += ((state>>i)^(state>>j))&1
    return edges, down

def tilted(k,field):
    K,h=I(k),I(field)
    if not (K>=0 and K<=1 and h>=0 and h<=1):
        raise ValueError('Use 0<=K,h<=1')
    w,l=float(iv.exp(-2*K).mid),float(iv.exp(-2*h).mid)
    if not (abs(I(w)-iv.exp(-2*K))<I('1e-15')*w and
            abs(I(l)-iv.exp(-2*h))<I('1e-15')*l):raise ArithmeticError()
    e,m=counts()
    d=powers(w,36)[e]*powers(l,18)[m]
    x=d.copy()
    for j in range(75):
        x=transfer(x,w,d)
        x/=x.max()
        if j in (14,29,44,59):
            ratio=transfer(x,w,d)/x
            if ratio.max() < (1+1e-12)*ratio.min(): break
    normal(x)
    q=transfer(x,w,d)
    normal(q)
    ratio=q/x
    normal(ratio)
    result=3*K+h+iv.ln(I(float(np.max(ratio)))*(1+I('1e-10')))/18
    return output_num(-floorval(-result))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input',default='combined.csv')
    parser.add_argument('--output',default='tilted.csv')
    parser.add_argument('--workers',type=int,default=3)
    args=parser.parse_args()
    from concurrent.futures import ProcessPoolExecutor
    with open(args.input) as f:
        rows=list(csv.DictReader(f))
    with open(args.output,'w',newline='') as f, ProcessPoolExecutor(args.workers) as pool:
        fields=list(rows[0])+['tilted_upper']
        out=csv.DictWriter(f,fieldnames=fields)
        out.writeheader()
        futures=[pool.submit(tilted,row['K'],row['h']) for row in rows]
        for row,job in zip(rows,futures):
            upper=job.result()
            row['tilted_upper']=upper
            row['p_upper']=min(row['p_upper'],upper,key=float)
            if float(row['p_lower'])>float(row['p_upper']): raise ArithmeticError()
            out.writerow(row)
            print(row['K'],row['h'],row['p_lower'],row['p_upper'],flush=True)
if __name__=='__main__':main()
