"""All eigenvalues of the q x q periodic zero-field transfer for q=3,4.

Use NumPy 2 and SciPy. OPENBLAS_NUM_THREADS=2 python spectrum.py
"""
from pathlib import Path
from itertools import product
from collections import Counter
import csv
import numpy as np
from scipy.linalg import eigvalsh

K=0.221654626
HERE=Path(__file__).resolve().parent
ERRORS=(.1,.01,.001)


if hasattr(np, "bitwise_count"):
    popcount = np.bitwise_count
else:
    byte_counts = np.unpackbits(np.arange(256, dtype=np.uint8)[:, None], axis=1).sum(1, dtype=np.uint8)

    def popcount(bits):
        return sum(byte_counts[(bits >> i) & 255] for i in range(0, 32, 8))


def square(q,ny=None,K=K):
    # Spin configurations as bitmasks. Each sheet counts 2*q*q bonds.
    ny=ny or q
    n=ny*q
    states=np.arange(1<<n,dtype=np.uint32)
    grid=np.arange(n).reshape(ny,q)
    rank=states[:,None]>>grid.ravel()&1
    shift=[]
    for i,j in product(range(ny),range(q)):
        perm=np.roll(grid,(i,j),(0,1)).ravel()
        shift.append((rank[:,perm]<<grid.ravel()).sum(axis=1,dtype=np.uint32))
    shift=np.array(shift)
    bad=sum(popcount(states^shift[i]) for i in (1,q))
    d=np.exp(K*(n-bad.astype(float)))
    return d,shift


def direct_traces(q,d):
    # tr(T^2)=v^t W(2K)^(tensor n) v, v=d^2. No symmetry reduction here.
    v=d*d
    x=v.copy()
    W=np.exp(2*K*np.array([[1.,-1.],[-1.,1.]]))
    for i in range(q*q):
        pair=x.reshape(-1,2,1<<i)
        pair[:]=W@pair
    return np.exp(K*q*q)*v.sum(),v@x


def spectrum(q,d,shift,write_sector,ny=None,K=K):
    ny=ny or q
    n=q*ny
    full=(1<<n)-1
    # Columns of 'images' enumerate each representative under translations.
    reps=np.flatnonzero(np.minimum(shift,full^shift).min(axis=0)==shift[0]).astype(np.uint32)
    images=shift[:,reps]
    same=images==reps[None,:]
    flipped=images==(reps^full)[None,:]
    sizes=2*n//(same|flipped).sum(axis=0)
    scale=d[reps]*np.sqrt(sizes/(2*n))
    coordinates=np.array(list(product(range(ny),range(q))))
    # Exchange the momentum coordinates only on squares.
    counts=Counter()
    for i,j in coordinates:
        k=(min(i,ny-i),min(j,q-j))
        counts[tuple(sorted(k)) if q==ny else k]+=1
    period=np.lcm(q,ny)
    values=[]
    for (px,py),mult in sorted(counts.items()):
        powers=coordinates@[px*(period//ny),py*(period//q)]%period
        roots=np.exp((2j*np.pi/period)*powers)
        roots.real[np.abs(roots.real)<1e-14]=0
        roots.imag[np.abs(roots.imag)<1e-14]=0
        if np.all(roots.imag==0):
            roots=roots.real
        for parity in (1,-1):
            # Only characters trivial on this orbit's stabilizer survive.
            good=((~same | (powers[:,None]==0)) &
                  (~flipped | ((2*powers[:,None])%(2*period)==(0 if parity==1 else period)))).all(axis=0)
            r=reps[good]
            amp=scale[good]
            W=np.exp(K*(n-2*np.arange(n+1)))
            folded=W+parity*W[::-1]
            block=np.zeros((len(r),len(r)),dtype=roots.dtype,order='F')
            for phase,img in zip(roots,images[:,good]):
                hamming=popcount(r[:,None]^img[None,:])
                block+=phase*folded[hamming]
            block*=amp[:,None]
            block*=amp[None,:]
            if np.max(np.abs(block-block.conj().T))>1e-11*abs(block).max():
                raise ArithmeticError('non-Hermitian block')
            w=eigvalsh(block,driver='evd',overwrite_a=True,check_finite=False)
            if w[0]<=0:
                raise ArithmeticError('nonpositive eigenvalue')
            write_sector([q,px,py,parity,mult,len(r),w[0],w[-1]])
            values.extend([w]*mult)
    vals=np.sort(np.concatenate(values))
    if len(vals)!=len(d):
        raise ArithmeticError('incomplete decomposition')
    return vals


def ranks(lam,n):
    # Sorted in ascending order. Stable for nearly rank-one powers.
    a=(lam/lam[-1])**n
    logtrace=np.log1p(np.sum(a[:-1]))
    sq=np.cumsum(a*a)
    rank=[len(lam)-np.searchsorted(sq,eps**2*sq[-1],side='right') for eps in ERRORS]
    return [n,logtrace,sq[-1],*rank]


def run():
    with (HERE/'spectrum.csv').open('w') as f,(HERE/'sectors.csv').open('w') as g,(HERE/'traces.csv').open('w') as t:
        w=csv.writer(f,lineterminator='\n')
        b=csv.writer(g,lineterminator='\n')
        a=csv.writer(t,lineterminator='\n')
        b.writerow(['q','px','py','parity','multiplicity','dimension','minimum','maximum'])
        w.writerow(['q','K','lambda1','gap','n','log_normalized_trace','stable_rank','rank_1e-1','rank_1e-2','rank_1e-3'])
        a.writerow(['q','n','trace_direct','trace_spectral','relative_difference'])
        for q in [3,4]:
            d,shift=square(q)
            lam=spectrum(q,d,shift,b.writerow)
            gap=np.log(lam[-1]/lam[-2])
            for m,x in enumerate(direct_traces(q,d),start=1):
                y=np.sum(lam**m)
                a.writerow([q,m,x,y,(y-x)/x])
            for n in range(1,2*q+1):
                line=[q,K,lam[-1],gap,*ranks(lam,n)]
                w.writerow(line)
                print(*line,flush=True)
            f.flush();g.flush();t.flush()


if __name__=='__main__':
    run()
