"""Loss of a trial state obtained by successive SVDs of the exact small-layer Perron vector.

The input vector requires exponential storage. This probes representation
error at known finite widths. It does not compute the best variational MPS.
"""
import csv
from math import exp, log
import numpy as np
from layer import perron, counts, transfer

def truncated(v, order, D):
    n=len(order)
    y=v.reshape([2]*n).transpose(order)
    pieces=[]
    for j in range(n-1):
        U,s,V=np.linalg.svd(y.reshape(-1,2**(n-j-1)), full_matrices=False)
        pieces.append(U[:,:D])
        y=s[:D,None]*V[:D]
    for U in reversed(pieces):
        y=U@y.reshape(U.shape[1],-1)
    x=y.reshape([2]*n).transpose(np.argsort(order)).ravel()
    return x/np.linalg.norm(x)

def trials(L=4,K=.221654626):
    v=perron(L,K)
    walls,_=counts(L,L,True)
    a=np.exp(-K*walls.astype(np.float64))
    def ray(x):return np.dot(x,transfer(x*a,exp(-2*K),a))
    top=ray(v)
    ids=list(range(L*L))
    paths={'row':ids,
           'checker':sorted(ids,key=lambda i:(i//L+i%L)%2),
           'snake': [j*L+(i if j%2==0 else L-1-i) for j in range(L) for i in range(L)]}
    for label,path in paths.items():
        for D in (1,2,4,8,16,32,64,128):
            x=truncated(v,path,D)
            yield [L,K,label,D, np.linalg.norm(x-v), log(top/ray(x))/(L*L)]

if __name__=='__main__':
    with open('variational.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['L','K','order','D','euclidean_error','cylinder_pressure_loss'])
        out.writerows(trials())
