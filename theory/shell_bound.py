"""Refit the source in Hübner's odd witness. Only the final integer sums matter.

Run with the location of the upstream lower/run.py as the sole argument.
Its embedded data are read without executing the upstream program.
"""
import ast
import base64
import csv
import json
import lzma
import sys
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from pathlib import Path

import numpy as np

B = sorted((v for v in product(range(-2, 3), repeat=3) if sum(map(abs,v)) <= 2),
           key=lambda v:(sum(map(abs,v)),v))
GROUP = [[B.index(tuple(a[k]*x[p[k]] for k in range(3))) for x in B]
         for p in permutations(range(3)) for a in product([-1,1], repeat=3)]
N = 1 << 18
U = 1 << 40
P = 1703471429734
M = 12383483290
H = 282099
BETA = 1785838


def sites(m):
    return [j for j in range(m.bit_length()) if m>>j & 1]


def diameter(a,b):
    return sum(abs(i-j) for i,j in zip(a,b))


def source(path):
    obj, = [node.value for node in ast.parse(Path(path).read_bytes()).body
            if isinstance(node,ast.Assign) and getattr(node.targets[0],"id",None)=="WITNESS"]
    z = base64.b85decode(''.join(ast.literal_eval(obj).split()))
    p,m,congruent,mirrors,*_ = json.loads(lzma.decompress(z))
    assert (p,m)==(P,M)
    F = Counter({1:-M})
    for i,j,w in congruent:
        F[j]+=w
        F[i]-=w
    pairs = []
    for i,(x,y,z) in enumerate(B):
        r=(y+1,x-1,z)
        if x-y<1 and r in B:
            pairs.append((1<<i)|(1<<B.index(r)))
    assert len(pairs)==3
    for t,a,v,w in mirrors:
        if t<2:
            continue
        assert t==4
        for m in range(8):
            h=a
            for j in sites(m):
                h^=pairs[j]
            F[h]-=w*(-1)**((m&v).bit_count())
    G = Counter({0:-M*H, 3:-M*BETA})
    for m,w in F.items():
        for j in range(7):
            G[m^(1<<j)]-=w
    return G


def shape(mask):
    def relative(g):
        x=[B[g[i]] for i in sites(mask)]
        low=list(map(min,zip(*x)))
        return tuple(sorted(tuple(u-v for u,v in zip(a,low)) for a in x))
    return min(map(relative,GROUP))


def shells():
    seq=np.arange(N)
    orbit=seq.copy()
    for g in GROUP:
        a=seq*0
        for i,j in enumerate(g[7:]):
            a[1<<i:2<<i]=a[:1<<i]+(1<<(j-7))
        orbit=np.minimum(orbit,a)
    # Spin configurations are also identified with their global flips.
    reps,index=np.unique(np.minimum(orbit,orbit[::-1]),return_inverse=True)
    masks=np.unique(orbit[np.bitwise_count(seq)%2==0])
    return reps,index,masks,np.searchsorted(masks,orbit)


def walsh(a):
    step=1
    while step<a.shape[-1]:
        z=a.reshape((-1,2,step))
        h=z[:,0].copy()
        z[:,0]+=z[:,1]
        z[:,1]=h-z[:,1]
        step*=2


def coefficients(G,reps,index,masks,orbit):
    with Path(__file__).with_name('shell_weights.csv').open() as f:
        for i,j,w in list(csv.reader(f))[1:]:
            i,j,w=map(int,(i,j,w))
            assert shape(i)==shape(j)
            G[i]+=w
            G[j]-=w
    # Project every monomial onto its cubic orbit.
    groups=defaultdict(Counter)
    for m,w in G.items():
        assert m.bit_count()%2==0
        for g in GROUP:
            x=sum(1<<g[i] for i in sites(m))
            groups[x&127][x>>7]+=w
    core=1-2*((np.arange(128)[:,None]>>np.arange(7))&1)
    shell=1-2*((reps[:,None]>>np.arange(18))&1)
    bonds=np.array([[int(diameter(y,x)==1) for x in B[1:7]] for y in B[7:]])
    energy=(shell@bonds)@core[:,1:].T+core[:,0]*core[:,1:].sum(1)
    q=np.array([P**k*U**(36-k) for k in range(37)],dtype=object)
    tab=q[(energy+36)//2]
    walsh(tab)
    values=np.zeros(len(reps),dtype=object)
    for k,row in groups.items():
        poly=np.zeros(len(reps),dtype=object)
        for i,w in row.items():
            sign=1-2*(np.bitwise_count(i&reps).astype(int)%2)
            poly+=w*sign.astype(object)
        values+=poly*tab[:,k]
    all_values=values[index]
    walsh(all_values)
    coeff=np.zeros(len(masks),dtype=object)
    even=np.flatnonzero(np.bitwise_count(np.arange(N))%2==0)
    np.add.at(coeff,orbit[even],all_values[even])
    return coeff,48*128*N*M*(P*U)**18


def edges(masks,orbit):
    # A direct two-step path and an edge-disjoint detour of length four.
    S=B[7:]
    pairs=[]
    for i,j in combinations(range(18),2):
        if diameter(S[i],S[j])!=2:continue
        a,b=np.array(S[i]),np.array(S[j])
        if np.any(a*b<0):continue
        v=np.where(np.abs(a)>=np.abs(b),a,b)
        k=int(np.flatnonzero(a==b)[0])
        u=np.zeros(3,dtype=int)
        u[k]=1 if a[k]>=0 else -1
        path=[a,v,b,b+u,v+u,a+u]
        assert len(set(map(tuple,path)))==6
        assert all(sum(abs(x))>=2 and sum(abs(x-y))==1 for x,y in zip(path,path[1:]+path[:1]))
        pairs.append((1<<i)|(1<<j))
    # rho=97/2000 lies below (t^2+t^4)/(1+t^6).
    l,h=P-U,P+U
    assert 2000*(l*l*h**4+l**4*h*h)>97*(h**6+l**6)
    m=len(masks)
    a=np.arange(m)[:,None]
    b=orbit[masks[:,None]^np.array(pairs)]
    return np.divmod(np.unique(a*m+b),m)


def verify(path):
    reps,index,masks,orbit=shells()
    coeff,den=coefficients(source(path),reps,index,masks,orbit)
    i,j=edges(masks,orbit)
    allowed=set(zip(masks[i],masks[j]))
    scale=10**6
    with Path(__file__).with_name("shell_flow.csv").open() as f:
        trial=[tuple(map(int,row)) for row in list(csv.reader(f))[1:]]
    R=[int(v)*2000*scale for v in coeff]
    for a,b,w in trial:
        assert w>=0 and (a,b) in allowed
        R[orbit[a]]+=2000*w*den
        R[orbit[b]]-=97*w*den
    excess=sum(max(v,0) for v in R)
    divisor=den*2000*scale
    assert excess<divisor
    print('Shell orbits',len(masks),'paired comparisons',len(trial))
    print('Excess below', (excess*10**6//divisor+1),'millionths')
    print('Source intercept at most',H+1)


if __name__=='__main__':
    verify(sys.argv[1])
