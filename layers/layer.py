"""Perron vector of the transfer matrix and its in-plane singular values.

The array basis is the row-by-row spin ordering. The real symmetric matrix
is applied as a diagonal, a tensor power of two-by-two matrices, and a diagonal.
"""
import csv
from math import cosh, exp, sqrt, log
import numpy as np
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'pressure'))
from strip import counts, transfer

def exponent(K,h=0):
    d=(exp(2*K)-1)/(2*(exp(2*K)*cosh(10*K+2*abs(h))+1))
    return -log((1+sqrt(1-4*d*d))/2)

def perron(L,K):
    walls,_ = counts(L,L,True)
    edge=exp(-2*K)
    a=np.exp(-K*walls.astype(np.float64))
    v=a / np.linalg.norm(a)
    for _ in range(250):
        y=transfer(v*a,edge,a)
        y/=np.linalg.norm(y)
        if np.linalg.norm(v-y)<3e-15: break
        v=y
    else: raise ArithmeticError("No convergence")
    return y

def cuts():
    for L in (3,4):
        for K in (.12,.20,.221654626,.24,.32,.50):
            v=perron(L,K)
            rows=L//2
            for name,first in [('band', list(range(L*rows))),
                               ('checker', [i for i in range(L**2) if (i//L+i%L)%2==1])]:
                remaining=[i for i in range(L**2) if i not in first]
                M=v.reshape([2]*(L*L)).transpose(first+remaining).reshape(1<<len(first),-1)
                s=np.linalg.svd(M,compute_uv=False)
                t=np.cumsum(s[::-1]**2)[::-1]
                ranks=[int(np.count_nonzero(t>eps*eps*t[0])) for eps in (1e-2,1e-3,1e-4,1e-6)]
                # For L=3 both cuts have matchings saturating the smaller side.
                matching=min(len(first),2*L) if name=='band' else len(first)
                yield [L,K,name,matching,format(exp(-matching*exponent(K)),'.12f'),
                       format(s[0]**2,'.12f'),*ranks]

if __name__=='__main__':
    with open('layer.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['L','K','cut','matching','bound_s1_sq','observed_s1_sq',
                      'rank_1e-2','rank_1e-3','rank_1e-4','rank_1e-6'])
        for row in cuts():
            print(*row)
            out.writerow(row)
