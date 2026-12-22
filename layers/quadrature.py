"""Positive quadrature on one actual 3 x 3 middle layer. Run with NumPy and SciPy."""
import csv
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from scipy.fft import dct
from scipy.linalg import eigh
from spectrum import K, square, popcount

ROOT = Path(__file__).resolve().parent
q = 3


def quadrature(U, r):
    # Integrate all pairs of low-mode eigenfunctions under the stationary law.
    v = U[:, 0]
    phi = U[:, :r] / v[:, None]
    i, j = np.triu_indices(r)
    moments = (phi[:, i] * phi[:, j]).T
    # Choosing a basic solution with modest high-mode diagonal contribution.
    cost = np.sum((U[:, r:r+12] / v[:, None])**2, axis=1)
    sol = linprog(cost, A_eq=moments, b_eq=(i == j).astype(float),
                  method='highs-ds', options={'primal_feasibility_tolerance': 1e-9})
    if not sol.success:
        raise RuntimeError(sol.message)
    idx = np.flatnonzero(sol.x > 0)
    return idx, sol.x[idx]


def main():
    d, _ = square(q)
    x = np.arange(len(d), dtype=np.uint32)
    T = d[:, None] * np.exp(K*(q*q-2.*popcount(x[:, None]^x))) * d
    lam, U = eigh(T, driver='evd')
    U = U[:, ::-1]
    lam = lam[::-1]/lam[-1]
    T /= np.linalg.norm(T @ U[:, 0])
    powers = {1:T}
    for n in range(2, 10):
        powers[n] = powers[n-1] @ T
    U *= np.where(U[0, :] < 0, -1, 1)
    v = U[:, 0]
    with (ROOT/'rotation.csv').open('w') as f:
        table = csv.writer(f, lineterminator='\n')
        table.writerow(['steps','eps','rank','all_ranks_bound','min_factor','max_relative','relative_fro'])
        for n, target in powers.items():
            half = U*lam**(n/2)
            bound = np.sqrt(2)*np.max(np.abs(half[:, 1:]).sum(1)/v)
            tail = np.cumsum(lam[::-1]**(2*n))
            for eps in (.1,.01,.001):
                r = len(lam)-np.searchsorted(tail,eps**2*tail[-1], side="right")
                B = dct(half[:, :r], type=3, axis=1, norm='ortho')
                diff = B@B.T-target
                table.writerow([n,eps,r,bound,B.min(),np.max(abs(diff/target)),
                                np.linalg.norm(diff)/np.linalg.norm(target)])
    with (ROOT/'bridge.csv').open('w') as f, (ROOT/'bridge_nodes.csv').open('w') as g:
        out = csv.writer(f, lineterminator='\n')
        nodes = csv.writer(g, lineterminator='\n')
        nodes.writerow(['modes','state','probability'])
        out.writerow(['q','K','h','steps','modes','nodes','positive_max_relative',
                      'positive_relative_fro','unweighted_max_relative',
                      'spectral_max_relative','spectral_relative_fro'])
        for r in (2,3,7,11,12):
            idx, w = quadrature(U, r)
            for j, p in zip(idx, w):
                nodes.writerow([r, j, p])
            for n in (3,4,5,6,8,9):
                target = powers[n]
                u = n//2
                left = powers[u][:, idx] / v[idx]
                right = powers[n-u][idx, :] / v[idx, None]
                approx = (left*w) @ right
                uniform = left @ right / len(idx)
                h = len(idx)
                trunc = (U[:, :h]*lam[:h]**n) @ U[:, :h].T
                def err(a):
                    return np.max(np.abs(a/target-1)), np.linalg.norm(a-target)/np.linalg.norm(target)
                out.writerow([q,K,0,n,r,h,*err(approx),err(uniform)[0],*err(trunc)])


if __name__=='__main__':
    main()
