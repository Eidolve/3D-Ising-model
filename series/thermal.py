"""Convert exact high-field polynomials to the high-temperature field expansion."""
import csv
from math import comb, factorial, fsum
from pathlib import Path


def coefficients(path, degree=None):
    """A[k][r] is [v**r y**k] m/tanh(h), v=tanh(K), y=sech(h)**2.

    All supplied Lee-Yang moments are retained. Taking degree higher than
    the number of moments gives only the known rows of the wider triangle.
    """
    with Path(path).open() as f:
        terms = [tuple(map(int, row)) for row in list(csv.reader(f))[1:]]
    n = max(j for j, _, _ in terms)
    degree = n if degree is None else degree
    cosine = [[0]*(degree+1) for _ in range(n+1)]
    cosine[0][0] = 1
    powers = {}
    for j, l, weight in terms:
        p = 3*j-l
        if p not in powers:
            # (1-v^2) df/dv = -4p f for f = exp(-4p K).
            f = [1]
            for r in range(degree):
                a = ((r-1)*f[r-1] if r else 0) - 4*p*f[r]
                f.append(a//(r+1))
            powers[p] = f
        for r, value in enumerate(powers[p]):
            cosine[j][r] += weight*value
    out = []
    for k in range(n+1):
        row = [comb(2*k, k)] + [0]*degree
        for j in range(1, k+1):
            scale = 2*comb(2*k, k-j)
            for r, value in enumerate(cosine[j]):
                row[r] += scale*value
        for r, value in enumerate(row):
            row[r], rem = divmod(value, 4**k)
            if rem or (r<k and row[r]):
                raise ArithmeticError(f'Invalid integer or order at k={k}, r={r}')
        out.append(row)
    return out


def responses(a):
    # Orders above the last magnetic row require unknown data.
    n = min(len(a), len(a[0]))
    chi = [sum(a[k][r] for k in range(r+1)) for r in range(n)]
    fourth = [sum((1+3*k)*a[k][r] for k in range(r+1)) for r in range(n)]
    return {'chi': chi, 'minus_chi4_over_2': fourth}


def dlog(values):
    # Each response has constant coefficient 1.
    out = []
    for i in range(len(values)-1):
        out.append((i+1)*values[i+1] -
                   sum(out[j]*values[i-j] for j in range(i)))
    return out


def pade(v, m, n, min_exponent):
    """Report first pole, then first pole passing the exponent lower estimate."""
    import numpy as np
    import mpmath as mp
    with mp.workdps(90):
        p, q = mp.pade(list(map(mp.mpf, v[:m+n+1])), m, n)
        p.reverse()
        q.reverse()
        # Solve the small companion matrix in binary64, then refine the
        # positive real candidates by high-precision Newton iteration.
        r = np.roots(list(map(float, q)))
        first = (None,None)
        for t in sorted(a.real for a in r if a.imag == 0 and 0 < a.real < 1):
            t = mp.mpf(t)
            for _ in range(6):
                f, df = mp.polyval(q, t, derivative=True)
                t -= f/df
            if 0 < t < 1:
                g = -mp.polyval(p,t)/mp.polyval(q,t,derivative=True)[1]
                pole = float(mp.atanh(t)), float(g)
                if first[0] is None:
                    first = pole
                if pole[1]>=min_exponent:
                    return first + pole
        return first + (None,None)


def beta_derivatives(values):
    """Repeated d/dK = (1-v**2) d/dv, keeping exact derivatives at zero."""
    out = []
    c = values
    while c:
        out.append(c[0])
        c = [(i+1)*c[i+1] - ((i-1)*c[i-1] if i else 0) for i in range(len(c)-1)]
    return out


def ratio(c, j):
    """Modified ratio estimate of the singularity in the supplied variable."""
    import mpmath as mp

    def s(r):
        return sum(1/mp.log(c[i-2]**2/(c[i]*c[i-4])) for i in (r,r-1))/2

    a, b = s(j), s(j-2)
    x = (c[j-2]*c[j-3]/(c[j]*c[j-1]))**mp.mpf('.25')
    x *= mp.exp((a+b)/(2*a*(a-b)))
    return x, 1+2*(a+b)/(a-b)**2


def modified(values, j):
    import mpmath as mp
    with mp.workdps(60):
        v, _ = ratio(list(map(mp.mpf, values)), j)
        c = [mp.mpf(a)/factorial(i) for i, a in enumerate(beta_derivatives(values))]
        est = ratio(c,j)
        out = [float(mp.atanh(v)), *map(float,est)]
        if j<9:
            return out+[None,None]
        prev = ratio(c,j-2)
        for i in (0,1):
            power = mp.mpf('1.504')-i
            a, b = j**power, (j-2)**power
            out.append(float((a*est[i]-b*prev[i])/(a-b)))
        return out


def estimate(values, order, min_exponent):
    from statistics import median
    v = dlog(values[:order+1])
    mid = (order-1)//2
    fits = [pade(v, i, order-1-i,min_exponent) for i in range(mid-2, mid+3)]
    out = modified(values[:order+1],order)
    for k in (0,2):
        t = [r[k] for r in fits if r[k] is not None]
        g = [r[k+1] for r in fits if r[k+1] is not None]
        out.extend([median(t), median(g), len(t)] if t else [None, None, 0])
    return out + [a for fit in fits for a in fit]


def write(path, extend):
    if extend:
        from complete import completed
        a = completed(path)
    else:
        a = coefficients(path)
    data = responses(a)
    root = Path(__file__).resolve().parent
    with (root/'thermal.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        w.writerow(['order',*data,'chi_float_terms','chi_sum_abs']+[f'A{k}' for k in range(len(a))])
        for r in range(len(a)):
            col = [b[r] for b in a]
            w.writerow([r]+[v[r] for v in data.values()]+[fsum(map(float,col)),sum(map(abs,col))]+col)
    with (root/'thermal_fits.csv').open('w',newline='') as f:
        w = csv.writer(f,lineterminator='\n')
        fields = ['K','exponent','K_by_residue','exponent_by_residue']
        w.writerow(['order','series','K_ratio_v','K_ratio_K','exponent_ratio_K',
                    'K_pair_K','exponent_pair_K','K_median','exponent_median','num_poles',
                    'K_by_residue','exponent_by_residue','num_by_residue']+
                   [f'{key}_{shift:+d}' for shift in range(-2,3) for key in fields])
        for j in range(8,len(a)):
            for label,values in data.items():
                obs = estimate(values,j,1 if label=="chi" else 2)
                w.writerow([j,label,*obs])
                print(j, label, *obs[:11])
    return data


if __name__=='__main__':
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('path',nargs='?',default=Path(__file__).with_name('order23.csv'))
    parser.add_argument('--field-only',action='store_true',
                        help='Use just the specified table, omitting external orders.')
    args = parser.parse_args()
    write(args.path, not args.field_only)
