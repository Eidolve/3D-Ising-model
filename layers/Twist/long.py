"""Long cylinders with and without transverse coupling, using both spin parities."""
from pathlib import Path
import sys
import csv
import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from spectrum import K, square, popcount


def parity_spectrum(k_inside, axial=K):
    d, _ = square(3, K=k_inside)
    x = np.arange(512, dtype=np.uint32)
    t = d[:,None]*np.exp(axial*(9-2.*popcount(x[:,None]^x)))*d
    a, b = t[:256,:256], t[:256,511:255:-1]
    even, odd = (np.linalg.eigvalsh(a + sign*b)[::-1] for sign in (1,-1))
    return even[1:]/even[0], odd/even[0]


def levels(even, odd, s):
    e, o = (even**s).sum(), (odd**s).sum()
    nxt = (even**(2*s)).sum() + (odd**(2*s)).sum()
    # Retain the second-order signal without subtracting logs of O(1) traces.
    g = np.log1p(nxt) - np.log1p(2*e + e**2 - o**2)
    loss = 2*o/(1+e+o)
    return g, g/(2*odd[0]**(2*s)), 2*g/loss**2


if __name__ == '__main__':
    with (HERE/'long.csv').open('w') as f:
        out = csv.writer(f,lineterminator='\n')
        out.writerow('K_transverse s lambda_odd lambda_even log_B_over_A scaled ratio'.split())
        for inside in [K, K/10, 0.]:
            e,o = parity_spectrum(inside)
            for s in (3,4,6,8,12,16,24,32,64,96):
                out.writerow([inside, s, o[0], e[0], *levels(e,o,s)])
