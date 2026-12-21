"""Low-temperature series through y^30 using order25.csv and compact sets.

chi equals one fourth of the second field derivative in the main notes.
"""
import csv
from collections import Counter, defaultdict
from fractions import Fraction
from functools import lru_cache, reduce
from operator import or_
from itertools import combinations_with_replacement, permutations, product
from math import isqrt
from pathlib import Path


def planar(size):
    """Smallest half-boundary of size sites in the plane."""
    return 1+isqrt(4*size-1)


@lru_cache(None)
def sliced(m, cap, r):
    """Minimum sum of planar costs over r nonempty slices of size at most cap."""
    if r == 0:
        return 0 if m == 0 else float('inf')
    return min((sliced(m-j, cap, r-1) + planar(j)
                for j in range(1, min(cap, m)+1)), default=float('inf'))


def projection_bound(m):
    return min(a + sliced(m, a, r) for a in range(1,m+1)
               for r in range((m+a-1)//a,m+1))


def profiles(m, n):
    """Take a smallest coordinate projection of size a; q lists slice sizes."""
    for a in range(1,n//3+1):
        for r in range((m+a-1)//a, 1+(n-a)//2):
            if a + sliced(m,a,r) > n:
                continue
            for q in combinations_with_replacement(range(1,a+1),r):
                if sum(q) != m:
                    continue
                slack = n - a - sum(map(planar,q))
                if slack >= 0:
                    yield a, q, slack


def connected(stack,w,h,cols,rows):
    """Flood fill on a cuboid. Block wraps in both the x and y directions."""
    area = w*h
    offsets = range(0,area*len(stack),area)
    occupied = sum(t[0]<<i for t,i in zip(stack,offsets))
    mask = occupied & -occupied
    left = sum(cols[0]<<i for i in offsets)
    right = left<<(w-1)
    bottom = sum(rows[0]<<i for i in offsets)
    top = bottom<<(w*(h-1))
    while True:
        new = occupied & (mask | ((mask & ~top)<<w) | ((mask & ~bottom)>>w)
                          | ((mask & ~left)>>1) | ((mask & ~right)<<1)
                          | (mask<<area) | (mask>>area))
        if new == mask:
            return new == occupied
        mask = new


def compact(m, n):
    """Contribution from a single connected set to c[m,3*m-d] through d=n."""
    twice = Counter()
    for a,q,slack in profiles(m,n):
        # Start with a largest slice and add cells until its projection is complete.
        limit = planar(q[-1]) + slack//q.count(q[-1]) + a-q[-1]
        for w in range(1,limit):
            for h in range(w,limit-w+1):
                if h*w < a:
                    continue
                cols = [sum(1<<(i+j*w) for j in range(h)) for i in range(w)]
                rows = [((1<<w)-1)<<(j*w) for j in range(h)]

                def perimeter(p):
                    # Count runs along the two axes; no wrap to the next row.
                    return (p & ~(p<<w)).bit_count() + (p & ~((p<<1) & ~cols[0])).bit_count()

                for p in range(1,1<<(w*h)):
                    if p.bit_count()!=a or not all(z&p for z in cols+rows):
                        continue
                    if q[-1]==a and perimeter(p)>limit:
                        continue
                    opts = defaultdict(list)
                    s = p
                    while s:
                        k = s.bit_count()
                        if k in q:
                            diff = perimeter(s)-planar(k)
                            if diff <= slack:
                                opts[k].append((s,diff,sum(bool(z&s) for z in cols),
                                               sum(bool(z&s) for z in rows)))
                        s = (s-1)&p
                    for sizes in set(permutations(q)):
                        for stack in product(*(opts[k] for k in sizes)):
                            if q[-1]!=a and p!=reduce(or_,(t[0] for t in stack)):
                                continue
                            x = sum(t[2] for t in stack)
                            y = sum(t[3] for t in stack)
                            if min(x,y)<a:
                                continue
                            runs = sum((t[0]&~u[0]).bit_count()
                                       for u,t in zip([(0,)]+list(stack),stack))
                            d = n-slack+sum(t[1] for t in stack)+runs-a
                            if d<=n and connected(stack,w,h,cols,rows):
                                # 3 directions, symmetry of the rectangle, ties.
                                twice[d] += (6 if w==h else 12)//(1+(a==x)+(a==y))
    return {d:-m*(k//2) for d,k in twice.items()}


def low_temperature():
    top = 30
    bound = [0]+[projection_bound(m) for m in range(1,top+1)]
    splits = {(m,i) for m in range(26,top) for i in range(1,m//2+1)
              if bound[i]+bound[m-i]<=top}
    if bound[top]<=top or splits!={(26,1),(27,1),(28,1)}:
        raise ArithmeticError('Boundary bounds insufficient')
    log_z = [Fraction(0)] * (top+1)
    mag = [1] + [0] * top
    chi = [0] * (top+1)

    def add(m,n,c):
        if n<=top:
            log_z[n] -= Fraction(c,m)
            mag[n] += 2*c
            chi[n] -= m*c

    with Path(__file__).with_name('order25.csv').open() as f:
        for row in csv.DictReader(f):
            m,j,c = (int(row[x]) for x in ('order','power','coefficient'))
            add(m,3*m-j,c)
    for m in range(26,top):
        for d,c in compact(m,top).items():
            add(m,d,c)
    # At d=30 subtract the incompatible singleton placements in log Z.
    # The other cluster is a 3x3x3 cube, possibly missing one or two sites.
    for m,placements in [(26,28*75+24*76), (27,8*78), (28,81)]:
        add(m,30,m*placements)
    z = [Fraction(1)]
    for n in range(1,top+1):
        z.append(sum(j*log_z[j]*z[n-j] for j in range(1,n+1))/n)
    return list(zip(range(top+1),z,mag,chi))


if __name__=='__main__':
    print('n lambda_n M_n chi_n')
    for values in low_temperature():
        print(*values)
