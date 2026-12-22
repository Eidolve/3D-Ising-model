"""Finite arithmetic bounds for the two 3 x 3 transfer examples in Budget.md.

SciPy proposes eigenpairs. Integer inequalities certify the residual and the
fourth trace, then rational bounds give the entropy cost. Run without -O.
"""
import math
from fractions import Fraction as F
import numpy as np
from scipy.linalg import eigh

K = F(221654626, 10**9)
N = 512
S = 10**15
V = 10**12
SPINS = np.array([[1 - 2*((i >> j) & 1) for j in range(9)] for i in range(N)])
GRID = SPINS.reshape(N, 3, 3)
M = SPINS.sum(1)
E = sum((GRID*np.roll(GRID, 1, axis=d)).sum((1, 2)) for d in [1, 2])
BONDS2 = 2*(SPINS @ SPINS.T)+E[:, None]+E
FIELD2 = M[:, None]+M


def exponential(x):
    """Return an integer approximating S exp(x) with error at most one."""
    assert abs(x) <= 7
    p = F(1)
    for j in range(80, 0, -1):
        p = 1+x*p/j
    assert S*3**7*7**81*2 < math.factorial(81)
    return round(S*p)


# Closed intervals with outward rounding to the grid 10^-16.
D0 = 10**16


class I:
    def __init__(self, lo, hi=None):
        self.lo = lo
        self.hi = lo if hi is None else hi
        assert self.lo <= self.hi

    @staticmethod
    def of(x):
        if isinstance(x, I):
            return x
        assert isinstance(x, (int, F))
        return I(math.floor(x*D0), math.ceil(x*D0))

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __add__(self, x):
        x = I.of(x)
        return I(self.lo+x.lo, self.hi+x.hi)

    __radd__ = __add__

    def __sub__(self, x):
        return self + (-x)

    def __rsub__(self, x):
        return -self + x

    def __mul__(self, x):
        x = I.of(x)
        t = [a*b for a in (self.lo,self.hi) for b in (x.lo,x.hi)]
        return I(min(t)//D0, -(-max(t)//D0))

    __rmul__ = __mul__

    def __truediv__(self, x):
        x = I.of(x)
        assert x.lo > 0
        return self * I(D0**2//x.hi, -(-D0**2//x.lo))

    def sq(self):
        a, b = sorted((abs(self.lo),abs(self.hi)))
        return I(0 if self.lo <= 0 <= self.hi else a*a//D0, -(-b*b//D0))

    def log(self):
        assert self.lo > 0
        def point(a):
            j = 0
            while a < D0:
                a *= 2
                j -= 1
            b = D0
            while a > 2*b:
                b *= 2
                j += 1
            return unit_log(a,b)+j*unit_log(2,1)
        return I(point(self.lo).lo, point(self.hi).hi)

    def exp(self):
        # Taylor expansion on [-1,1] and four squarings.
        assert max(abs(self.lo),abs(self.hi)) <= 16*D0
        def point(a):
            x = I.of(F(a,16*D0))
            p = I.of(1)
            for j in range(20,0,-1):
                p = 1+x*p/j
            assert 3*D0 < math.factorial(21)
            p = p + I(-1,1)
            for _ in range(4):
                p = p.sq()
            return p
        return I(point(self.lo).lo, point(self.hi).hi)

    def __repr__(self):
        return f'[{self.lo}/{D0}, {self.hi}/{D0}]'


def unit_log(a,b):
    assert b <= a <= 2*b
    z = I.of(F(a-b, a+b))
    p = I.of(0)
    for i in range(16,-1,-1):
        p = I.of(F(1,2*i+1))+p*z.sq()
    assert 18*D0 < 8*35*3**35
    return 2*z*p + I(0,1)


def dual(u,v):
    def coord(x):
        z = I.of(F(x,S))
        return z+I(-D0//V, D0//V)
    atoms = [(coord(x).sq(),coord(y)/coord(x)) for x,y in zip(u,v)]
    def derivative(t):
        return sum(p*(2+t*f)*(1+t*f).log() for p,f in atoms)

    lo = I.of(F(-147445739,100000000))
    hi = I.of(F(-147445737,100000000))
    d1, d2 = derivative(lo), derivative(hi)
    print('stationarity',d1,d2)
    assert d1.hi < 0 < d2.lo or d2.hi < 0 < d1.lo
    t = I(lo.lo,hi.hi)
    Z = [(p,(1+t*f).log()) for p,f in atoms]
    D = -sum(p*z for p,z in Z)
    cost = 2*D/t.sq()
    print('D',D,'critical cost',cost)
    assert 58021637*D0 < 10**8*cost.lo and 10**8*cost.hi < 58021642*D0
    terms = [(p*z.sq()*(z.sq()-6*D)*((z+D).sq()/(4*D)).exp(),z)
             for p,z in Z]
    edge = I.of(F(6,5))
    tail = sum(max(a.hi,0) for a,z in terms)
    tail_upper = I(tail)-edge.sq().sq()-6*D*edge.sq()
    print('tails',tail_upper)
    assert tail_upper.hi < 0
    for i in range(-4,4):
        m = I(3*i*D0//10,3*(i+1)*D0//10)
        b = -m.sq().sq()-6*D*m.sq()
        for a,z in terms:
            b += a*(-((m-z).sq()/(4*D))).exp()
        print('interval',i,'upper endpoint',b.hi,'/',D0)
        assert b.hi < 0


def solve(h):
    # Build all transfer entries from integer bond and spin counts.
    code = (BONDS2+54)*40+FIELD2+18
    lookup = {int(c): exponential((K*(int(c)//40-54)+h*(int(c)%40-18))/2)
              for c in np.unique(code)}
    A = np.array([[lookup[int(c)] for c in row] for row in code], dtype=object)
    vals, vecs = eigh(A.astype(float)/S, driver='evd')
    modes = []
    for i in (-1, -2):
        # Both are oriented to be positive on the all-plus state.
        v = [int(round(S*float(x)*np.sign(vecs[0, i]))) for x in vecs[:, i]]
        l = round(S*float(vals[i]))
        norm2 = sum(x*x for x in v)
        assert (S-10)**2 < norm2 < (S+10)**2
        r = A @ np.array(v, dtype=object)-l*np.array(v, dtype=object)
        # ||(A/S-l/S)v||/||v|| < 5e-11. The matrix rounding costs <=512/S.
        assert sum(x*x for x in r)*4*10**20 < norm2*S*S
        modes.append((l, v))
    (l1, u), (l2, v) = modes
    a, b = l1//S, l2//S
    assert l1-a*S > S//100 and l2-b*S > S//100
    assert a > b+102 and b > 102
    # Positive-entry upper bound on tr(T^4) by direct integer products.
    U = A+1
    trace4 = sum(x*x for x in (U @ U).flat)
    assert trace4 < S**4*(a**4+b**4+(b-101)**4)
    # Each eigenvector coordinate differs from the rounded one by <1/V.
    assert min(u) > S//250
    print(f'h={h}   eigenvalues at least {a}, {b}')
    if h == 0:
        assert v[0] > S//100 and v[-1] < -S//100
        assert all(2*(abs(y)+S//V) < 3*(x-S//V) for x,y in zip(u,v))
        print('odd second mode, sup norm < 3/2')
        return
    dual(u,v)


if __name__ == '__main__':
    if not __debug__:
        raise ValueError("Integer comparisons require Python assertions.")
    for field in (F(0), F(1,10)):
        solve(field)
