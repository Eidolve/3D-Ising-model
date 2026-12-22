"""Lee-Yang estimates on periodic cubes. One independent run per jackknife unit.
Run line_runs.sh, or reanalyse line_chains.csv via python line.py.
"""
from pathlib import Path
import csv
import sys
import numpy as np
from scipy.optimize import brentq


def observables(L, n, sample, half_v):
    m2, m4 = sample[:2]
    p = sample[2:]/sum(sample[2:])
    k = 2*np.arange(p.size)
    v = p @ (k**2)
    d4 = 3*v*v - p @ (k**4)
    d6 = (p @ (k**6)) - 15*(p @ (k**4))*v + 30*v**3
    s = np.sqrt(m2)/L**2
    def cf(x):
        return np.cos(x*k) @ p
    grid = np.linspace(0,np.pi/2,32*n+1)
    changes = np.flatnonzero(np.cos(grid[:,None]*k) @ p <= 0)
    if not len(changes):
        raise ValueError("No real sign change resolved in the empirical transform")
    j = changes[0]
    # |cf''| <= v. The nearest grid node covers every half step after the
    # first interval, on which every nonconstant cosine decreases.
    minus_slope = np.sin(grid[1:j+1,None]*k) @ (p*k)
    if min(minus_slope) <= v*grid[1]/2:
        raise ValueError("Refine the angle grid to resolve earlier extrema")
    a = brentq(cf,grid[j-1],grid[j])
    h = 1/s
    def P(t):
        return np.log(p @ np.cosh(t*k))
    cross = .5*v-half_v
    return np.array([s,v/n,a,a*s,a*np.sqrt(v),cross,a*np.sqrt(cross),a*(d4/12)**.25,
                     a*np.sqrt(d6/(20*d4)),d4/s**4,d6/s**6,
                     2*P(h)-P(np.sqrt(2)*h),3-m4/m2**2])


def read(path):
    files = sorted(path.glob("L*-*.csv"))
    rows = []
    if not files:
        with (path/'line_chains.csv').open() as f:
            for row in csv.reader(f):
                if row[0] != 'L':
                    rows.append([float(x) for x in row if x])
        return rows
    for file in files:
        runs = np.loadtxt(file,delimiter=',',ndmin=2)
        L,seed = map(int,runs[0,:2])
        samples = int(sum(runs[:,3]))
        offset = 8
        for h in range(4):
            n = L >> h
            bins = n//2 + 1
            hist = runs[:,offset:offset+bins].sum(0).astype(np.int64)
            offset += bins
            if not hist.sum():
                continue
            assert n%2 == 0 and hist.sum()==(3 if h==0 else 2**h)*L*L*samples
            rows.append([L,n,seed,samples,int(runs[0,4]),int(sum(runs[:,5])),
                         *runs[:,6:8].mean(0),*hist])
    with (path/'line_chains.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        max_n = max(r[1] for r in rows)
        w.writerow(['L','n','seed','samples','stride','spins_flipped','bulk_m2','bulk_m4',
                    *[f'abs_line_{k}' for k in range(0,1+max_n,2)]])
        for r in rows:
            w.writerow(r+['']*((max_n-r[1])//2))
    return rows


def main(path):
    rows = read(path)
    keys = ('bulk_sd_over_L2','line_var_over_n','a1','a1_bulk_sd_over_L2',
            'a1_line_sd','half_cov','a1_sqrt_cov','a1_fourth','a1_ratio','minus_k4_over_s4','k6_over_s6',
            'quadratic_cancel','bulk_binder3')
    with (path/'line.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(['L','n','runs','samples_per_run']+
                   [label for key in keys for label in (key,key+'_se')])
        for L,n in sorted({(int(r[0]),int(r[1])) for r in rows}):
            group = np.array([r for r in rows if r[0]==L and r[1]==n])
            x = group[:,6:]
            assert (group[:,3]==group[0,3]).all()
            smaller = {r[2]:r[8:] for r in rows if r[0]==L and r[1]*2==n}
            if smaller:
                counts = np.array([smaller[seed] for seed in group[:,2]])
                half_v = counts @ (2*np.arange(counts.shape[1]))**2 / counts.sum(1)
            else:
                half_v = np.full(len(x),np.nan)
            full = observables(L,n,x.mean(0),half_v.mean())
            runs = len(x)
            loo = np.array([observables(L,n,(x.sum(0)-item)/(runs-1),
                            (half_v.sum()-v)/(runs-1)) for item,v in zip(x,half_v)])
            err = loo.std(0)*np.sqrt(runs-1)
            print(L,n,' '.join(f'{u:.6g}({v:.2g})' for u,v in zip(full[2:7],err[2:7])))
            values = np.column_stack((full,err)).ravel()
            w.writerow([L,n,runs,int(group[0,3]),*[f'{a:.10g}' if np.isfinite(a) else '' for a in values]])


if __name__=='__main__':
    main(Path(sys.argv[1]) if len(sys.argv)>1 else Path(__file__).parent)
