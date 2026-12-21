"""Select the bottom boundary using two finite-slab ratios per spin.

Run with OPENBLAS_NUM_THREADS=1 python greedy.py. No Perron vector, eigenvalue
or orbit search is used in the selection. The comparison at the end uses
the small cylinder eigenvalue and optional exhaustive data from columns.py.
"""
import csv
import math
from pathlib import Path
import numpy as np
from layer import perron, counts, transfer


def powers(apply, x, depth):
    for _ in range(depth):
        x = apply(x)
    return x


def choose(apply, start, bits, n):
    # The omitted factors in 'apply' are scalar multiples of the transfer
    # and cancel in every comparison. The deeper unpinned part has depth n^2.
    z = start.copy()
    for _ in range(n*n):
        z = apply(z)
        z /= np.linalg.norm(z)
    site = np.arange(z.size)
    selected = 0
    for i in range(bits):
        scores = []
        for b in (0, 1):
            restricted = z * ((site >> i) & 1 == b)
            u = powers(apply, restricted, n)
            w = powers(apply, u, n)
            scores.append((w @ w)/(u @ u))
        b = int(scores[1] > scores[0])
        selected |= b << i
        z *= ((site >> i) & 1 == b)
    return selected


def run(L, K, n):
    N = L**2
    walls, _ = counts(L, L, True)
    d = np.exp(-K*walls.astype(float))

    def apply(x):
        return transfer(d*x, math.exp(-2*K), d)

    s = choose(apply, d, N, n)
    bottom = np.zeros(1 << N)
    bottom[s] = 1
    x = powers(apply, bottom, 2*n)
    # The free bottom contributes its own in-plane weight. One fewer step
    # matches the upper bound 2^(2n) on the virtual dimension.
    free = powers(apply, d, 2*n-1)
    v = perron(L,K)
    lam = v @ apply(v)

    def loss(y):
        return math.log(lam * (y @ y)/(y @ apply(y))) / N

    return [L,K,2*n,1 << (2*n),format(s,f'0{N}b'),loss(x),loss(free)]


if __name__ == '__main__':
    best = {}
    if Path('columns.csv').exists():
        with open('columns.csv') as f:
            for a in csv.DictReader(f):
                best[int(a['L']),float(a['K']),int(a['depth'])] = a['best_loss']
    with open('greedy.csv','w',newline='') as f:
        out = csv.writer(f)
        out.writerow(['L','K','depth','D_cap','boundary','greedy_loss','free_loss_same_cap','best_pinned_loss'])
        for side in (3,4):
            for n in range(1,5):
                row = run(side,.221654626,n)
                row.append(best.get(tuple(row[:3]),''))
                print(*row,flush=True)
                out.writerow(row)
