"""Lower bounds on the cubic path-tree norm from dimer coefficients."""
import csv
from pathlib import Path

S = 10**12


def above(m, n, t):
    # Positive definite t^2 H0 - S^2 H1 means t/S exceeds the Ritz value.
    data = [t*t*x-S*S*y for x, y in zip(m,m[1:])]
    a = [data[j:j+n] for j in range(n)]
    den = 1
    for j in range(n):
        p = a[j][j]
        if p <= 0:
            return False
        for i in range(j+1,n):
            for k in range(i,n):
                a[i][k], rem = divmod(p*a[i][k]-a[j][i]*a[j][k], den)
                if rem:
                    raise ArithmeticError('nonintegral pivot')
        den = p
    return True


if __name__ == "__main__":
    with (Path(__file__).resolve().parent.parent/'dimers.csv').open() as f:
        m = [1]+[2*abs(int(row['density'])) for row in csv.DictReader(f)]
    for n in (5,9,12,13,14):
        lo, hi = 0, 6*S
        while hi-lo > 1:
            mid = (lo+hi)//2
            if above(m,n,mid):
                hi = mid
            else:
                lo = mid
        print(2*n-1, lo, sep=',')
