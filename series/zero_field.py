"""Recover the three low-temperature series in Guttmann and Enting, Table 2.

Source https://arxiv.org/pdf/hep-lat/9212032, Eqs. (9)-(11) and p. 21.
Here chi equals one fourth of the second field derivative in the main notes.
"""
import csv
from fractions import Fraction
from math import isqrt
from pathlib import Path

def projection_bound(size):
    """Minimum half-boundary bound over all choices of a projection size."""
    def sliced(cap):
        cost = [0]
        for n in range(1, size+1):
            # ceil(2 sqrt(j)) = 1 + floor(sqrt(4j-1)).
            cost.append(min(cost[n-j] + 1 + isqrt(4*j-1)
                            for j in range(1, min(n, cap)+1)))
        return cap + cost[size]
    return min(sliced(a) for a in range(1, size+1))

def low_temperature(top):
    log_z = [Fraction(0)] * (top+1)
    mag = [1] + [0] * top
    chi = [0] * (top+1)
    with Path(__file__).with_name("order23.csv").open() as f:
        for row in csv.DictReader(f):
            k,j,c = (int(row[x]) for x in ("order","power","coefficient"))
            n = 3*k-j
            if n <= top:
                log_z[n] -= Fraction(c,k)
                mag[n] += 2*c
                chi[n] -= k*c
    z = [Fraction(1)]
    for n in range(1, top+1):
        z.append(sum(j*log_z[j]*z[n-j] for j in range(1,n+1))/n)
    return list(zip(range(top+1),z,mag,chi))

if __name__=='__main__':
    top = projection_bound(24)-1
    rows = low_temperature(top+1)
    print("n lambda_n M_n chi_n")
    for values in rows[:top+1]:
        print(*values)
    # At n=26, k=24 can contribute but k>=25 cannot.
    if top==25 and projection_bound(25)>26:
        _,z,m,chi = rows[26]
        print('n=26, combinations independent of k=24')
        print('M + 48 lambda:',m+48*z)
        print('chi - 576 lambda:',chi-576*z)
