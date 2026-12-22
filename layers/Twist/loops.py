"""Three calculations of the weak-transverse-bond limit on a 3 by 3 section."""
from itertools import combinations
import csv
import numpy as np
from long import HERE, parity_spectrum


def spectrum(particles):
    states = list(combinations(range(9), particles))
    index = {x:i for i,x in enumerate(states)}
    H = np.zeros((len(index), len(index)))
    for i,x in enumerate(states):
        for v in x:
            a,b = divmod(v,3)
            for d in (-1,1):
                for w in (3*((a+d)%3)+b,3*a+(b+d)%3):
                    if w not in x:
                        y = tuple(sorted((set(x)-{v}) | {w}))
                        H[i,index[y]] += 1
    return np.linalg.eigvalsh(H)


def finite(s,u,axial):
    # Divide all terms by the leading odd power before forming the difference.
    e,o = parity_spectrum(u/s, axial)
    r=o[0]
    z=r**s
    E=(e/(r*r))**s
    O=(o/r)**s
    a,b=O.sum(), E.sum()
    diff=(O@O + (z*z)*(E@E) - 2*b - (z*b)**2 + a*a)
    t=diff/((1+z*z*b)**2-(z*a)**2)
    g=np.log1p(z*z*t)/(z*z) if z*z > 1e-100 else t
    return g*(1+z*z*b+z*a)**2/(2*a*a)


def bridges(u,count,rng):
    # Continuous-time walks with rate one per neighbour, conditional on return.
    # Generate zero-based paths. A uniform initial offset is integrated exactly.
    steps=np.array([[1,0],[-1,0],[0,1],[0,-1]])
    kept=[]
    have=0
    while have<2*count:
        lengths=rng.poisson(4*u,size=8192)
        moves=steps[rng.integers(4,size=lengths.sum())]
        ends=lengths.cumsum()
        walk=np.vstack((np.zeros((1,2),dtype=int),moves.cumsum(0)))
        valid=np.flatnonzero(np.all((walk[ends]-walk[ends-lengths])%3==0,axis=1))
        for i in valid:
            kept.append(moves[ends[i]-lengths[i]:ends[i]].copy())
        have+=len(valid)
    scores=[]
    for j in range(count):
        merged=np.concatenate((kept[2*j],-kept[2*j+1]))
        # Interleave preserving both internal orders. The negative moves are
        # indexed by the second walker, including when its step has the same sign.
        m=len(kept[2*j])
        order=rng.permutation(len(merged))<m
        merged[order]=kept[2*j]
        merged[~order]=-kept[2*j+1]
        offsets=merged.cumsum(0)%3
        visited=set((offsets[:,0]*3+offsets[:,1]).tolist())
        scores.append((len(visited) or 1)/9)
    return np.mean(scores),np.std(scores,ddof=1)/np.sqrt(count)


if __name__=='__main__':
    rng=np.random.default_rng(181702)
    w1,w2=spectrum(1),spectrum(2)
    with (HERE/'loops.csv').open('w') as f:
        out=csv.writer(f,lineterminator='\n')
        out.writerow('u heat_trace bridges SE axial s full_transfer difference'.split())
        for u in (0.25,0.5,1.,2.,4.):
            a=np.exp(u*w1).sum()
            exact=(a*a+np.exp(2*u*w1).sum()-2*np.exp(u*w2).sum())/(2*a*a)
            estimate,se=bridges(u,40000,rng)
            for k in (0.18,0.6):
                for s in (64,256,1024,4096):
                    observed=finite(s,u,k)
                    out.writerow([u,exact,estimate,se,k,s,observed,observed-exact])
