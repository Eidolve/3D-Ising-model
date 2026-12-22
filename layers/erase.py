"""Compare two losses of information on one side of the cylinder, q=3."""
import csv
from math import expm1, log1p, sqrt
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from spectrum import K, square, popcount

ROOT = Path(__file__).resolve().parent


def run():
    d, shift = square(3)
    x = np.arange(len(d), dtype=np.uint32)
    T = d[:,None]*np.exp(K*(9-2.*popcount(x[:,None]^x)))*d
    w, U = eigh(T,driver='evd')
    pi = U[:,-1]**2
    pi /= pi.sum()
    phi = U[:,:-1]/U[:, -1:]
    phi *= np.sqrt(pi)[:,None]
    keep = {}
    # Group averaging projects onto invariant eigenfunctions, including
    # the appropriate fraction of every degenerate eigenspace.
    for name, action in [('translation',shift), ('flip',np.stack([x,511-x]))]:
        size = len(action)/(action==x).sum(axis=0)
        bits = pi @ np.log2(size)
        avg = phi[action].mean(axis=0)
        retain = np.sum(avg**2, axis=0)
        drop = np.sum((phi-avg)**2, axis=0)
        keep[name] = (bits,retain,drop)
    with (ROOT/'crossover.csv').open() as f, (ROOT/'erase.csv').open('w') as g:
        out = csv.writer(g,lineterminator='\n')
        out.writerow(['s','k','action','bits_lost','tv_full','chi2_kept_per_pair',
                      'tv_independence_upper','tv_refill_upper','tv_independence_lower'])
        for row in csv.DictReader(f):
            if not 0.9 < float(row['v']) < 1.1:
                continue
            s,k = int(row['s']),int(row['k'])
            val = float(row['tv_product'])
            err = float(row['grid_wrap_bound'])
            v = (w[:-1]/w[-1])**(2*s)
            for name,(bits,keep_w,drop_w) in keep.items():
                a,b = v @ keep_w, v @ drop_w
                upper = .5*sqrt(expm1(k*log1p(a)))
                refill = .5*sqrt(np.exp(k*log1p(a))*expm1(k*log1p(b/(1+a))))
                out.writerow([s,k,name,bits,val,a,min(upper,val+err),refill,max(0,val-err-refill)])


if __name__=='__main__':
    run()
