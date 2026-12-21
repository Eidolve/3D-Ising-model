"""Enumerate boundary columns for the two-dimensional variational construction.

Floating-point illustration, at zero field and periodic cross-section. A single
boundary assignment s gives x=T^depth e_s. All inequivalent assignments are
included using translations, dihedral transformations, and global spin reversal.
Run in this directory with OPENBLAS_NUM_THREADS=1 python columns.py .
"""
import argparse
import csv
import math
import numpy as np
from layer import perron, counts, transfer


def representatives(side):
    N = side**2
    states = np.arange(1 << N, dtype=np.uint32)
    bits = ((states[:, None] >> np.arange(N, dtype=np.uint32)) & 1).astype(np.uint32)
    bits = bits.reshape(-1, side, side)
    remaining = states
    powers = np.uint32(1) << np.arange(N, dtype=np.uint32)
    for turn in range(4):
        for reflect in (False, True):
            for dx in range(side):
                for dy in range(side):
                    b = np.rot90(bits[remaining], turn, axes=(1, 2))
                    if reflect:
                        b = b[:, :, ::-1]
                    b = np.roll(b, (dx, dy), axis=(1, 2))
                    y = b.reshape(-1, N) @ powers
                    remaining = remaining[remaining <= np.minimum(y, (1 << N)-1-y)]
    return remaining


def measure(L, K, depths):
    N = L*L
    walls, _ = counts(L, L, True)
    weight = np.exp(-K*walls.astype(float))
    edge = math.exp(-2*K)

    def apply(x):
        return transfer(weight*x, edge, weight)

    v = perron(L, K)
    lam = v @ apply(v)
    reps = representatives(L)
    trials = {d: [] for d in depths}
    free = {}
    for s in [*map(int,reps), None]:
        if s is None:
            x = weight.copy()
        else:
            x = np.zeros(1 << N)
            x[s] = 1
        for depth in range(1, max(depths)+1):
            x = apply(x)
            x /= np.linalg.norm(x)
            if depth not in trials:
                continue
            q = x @ apply(x)
            loss = math.log(lam/q) / N
            if s is None:
                free[depth] = loss
            else:
                trials[depth].append((loss, s, v @ x))
    for depth in depths:
        results = trials[depth]
        loss, state, overlap = min(results)
        yield [L,K,depth,len(reps),format(state,f'0{N}b'),loss,overlap,
               results[0][0],max(results)[0],free[depth]]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--L', nargs='+', type=int, default=[3,4],choices=[3,4])
    parser.add_argument('--K', type=float, default=.221654626)
    parser.add_argument('--depths',nargs='+',type=int,default=[1,2,3,4,6,8])
    args = parser.parse_args()
    with open('columns.csv','w',newline='') as f:
        out = csv.writer(f)
        out.writerow(['L','K','depth','orbits','boundary','best_loss','overlap',
                      'aligned_loss','worst_loss','free_loss'])
        for L in args.L:
            for row in measure(L,args.K,args.depths):
                print(*row,flush=True)
                out.writerow(row)


if __name__=='__main__':
    main()
