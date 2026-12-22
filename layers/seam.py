"""Sum over spins directly for the signed sheet, ordinary graph and double cover.

An edge (u,v,a,b,d) has tanh K=a/b, and d=1 reverses the edge.
Each factor b + (-1)^d a sigma_u sigma_v removes the same constant on both
sides of the comparison. All arithmetic, including cycle bounds, is exact.
"""
from fractions import Fraction as F
from itertools import combinations, permutations, product
from math import prod


def partition(n, edges):
    total = 0
    for spin in product((-1, 1), repeat=n):
        total += prod(b + (-1)**d * a * spin[u] * spin[v]
                      for u, v, a, b, d in edges)
    return total


def ratio(n, edges):
    cover = [(u+n*j, v+n*(j^d), a, b, 0)
             for u, v, a, b, d in edges for j in (0, 1)]
    plain = [(u, v, a, b, 0) for u, v, a, b, d in edges]
    return F(partition(n, plain)*partition(n, edges), partition(2*n, cover))


def odd_cycles(n, edges):
    table = {(u, v): (F(a, b), d) for u, v, a, b, d in edges}
    for k in range(3, n+1):
        for nodes in combinations(range(n), k):
            for tail in permutations(nodes[1:]):
                if tail[0] > tail[-1]:
                    continue
                path = (nodes[0], *tail, nodes[0])
                cycle = frozenset(tuple(sorted(e)) for e in zip(path, path[1:]))
                if cycle <= table.keys() and sum(table[e][1] for e in cycle) % 2:
                    sq = prod(table[e][0]**2 for e in cycle)
                    yield cycle, (1-sq)/(1+sq)


def best_bound(cycles, taken=frozenset()):
    if not cycles:
        return F(1)
    (edges, cost), *rest = cycles
    ans = best_bound(rest, taken)
    if not taken & edges:
        ans = min(ans, cost*best_bound(rest, taken | edges))
    return ans


if __name__ == '__main__':
    # All absent/plain/reversed assignments on four labelled vertices.
    pairs = list(combinations(range(4), 2))
    cases = strict = 0
    for types in product((-1, 0, 1), repeat=len(pairs)):
        edges = [(u, v, j+1, j+4, int(t < 0))
                 for j, ((u, v), t) in enumerate(zip(pairs, types)) if t]
        cycles = list(odd_cycles(4, edges))
        r = ratio(4, edges)
        assert r <= best_bound(cycles)
        assert (r < 1) == bool(cycles)
        cases += 1
        strict += int(r < 1)
    print(f'{cases} signed graphs, {strict} strict comparisons with 1')

    # Two frustrated triangles may share a vertex, but no edge.
    for offset in (2, 3):
        n = offset+3
        edges = [(i+u, i+v, j+1, j+3, int(j == 0))
                 for i in (0, offset)
                 for j, (u, v) in enumerate(combinations(range(3), 2))]
        r = ratio(n, edges)
        bound = best_bound(list(odd_cycles(n, edges)))
        assert r <= bound and (offset == 2 or r == bound)
        print(f'{n} sites, ratio {r}, bound {bound}')

    # Three paths of length two between the same terminals. One is twisted.
    # Counting both frustrated circuits multiplies the cost of a shared edge twice.
    for k in (2, 4, 8, 32, 128):
        edges = [(u, v, k-1, k, int(u == 0 and v == 2))
                 for v in (2, 3, 4) for u in (0, 1)]
        r = ratio(5, edges)
        cycles = list(odd_cycles(5, edges))
        wrong = prod(c for _, c in cycles)
        assert r <= best_bound(cycles)
        if r > wrong:
            print(f'overlapping cycles fail at tanh K={k-1}/{k}: {r} > {wrong}')
            break
    else:
        raise AssertionError('no counterexample')
