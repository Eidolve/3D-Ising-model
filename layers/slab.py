"""Full finite cross-section spectra. Run with OPENBLAS_NUM_THREADS=3 python slab.py.

Requires NumPy and SciPy. Uses float64/complex128. The largest block at L=4 has
dimension 2108. Memory costs grow exponentially in L squared.
"""
from itertools import product

import numpy as np
from scipy.linalg import eigvalsh


def spectrum(L, K):
    """Return all eigenvalues of the symmetric transfer matrix divided by exp(3*K*L**2)."""
    n = L * L
    N = 2**n
    base = np.arange(N, dtype=np.uint32)
    bits = (base[:, None] >> np.arange(n, dtype=np.uint32)) & 1
    cfg = bits.reshape(-1, L, L)
    walls = sum((cfg != np.roll(cfg, 1, axis=k)).sum((1, 2)) for k in (1, 2))

    # Choose the smallest integer in each translation and flip orbit.
    translations = np.array(list(product(range(L), repeat=2)))
    images = np.asarray([
        (np.roll(cfg, (x, y), axis=(1, 2)).reshape(-1, n) @
         (1 << np.arange(n))).astype(np.uint32)
        for x, y in translations
    ])
    mask = base == np.minimum(images, N-1-images).min(0)
    reps = base[mask]
    images = images[:, mask]
    fixed = images == reps
    flipped = images == N-1-reps
    sizes = 2*n / (fixed | flipped).sum(0)

    # Distances from each orbit representative to all translates of every other.
    edge = np.exp(-2*K*np.arange(n+1))
    pop = bits.sum(1).astype(np.uint8)
    distances = np.empty((n, len(reps), len(reps)), dtype=np.uint8)
    for j, row in enumerate(images):
        distances[j] = pop[reps[:, None] ^ row[None, :]]

    values = []
    max_block = 0
    sectors = 0
    for sign in (1, -1):
        bond = edge + sign*edge[::-1]
        for i in range(L//2+1):
            for j in range(i+1):
                phases = (translations @ np.array([i, j])) % L
                if np.all(2*phases % L == 0):
                    ph = (-1)**(2*phases//L)
                else:
                    ph = np.exp(2j*np.pi*phases/L)
                # Keep orbits where the character is trivial on the stabilizer.
                char_sum = (ph[:, None]*(fixed + sign*flipped)).sum(0)
                valid = np.abs(char_sum) > .5
                weight = np.sqrt(sizes[valid]/(2*n)) * np.exp(-K*walls[reps[valid]])
                dtype = complex if np.iscomplexobj(ph) else float
                block = np.zeros((len(reps), len(reps)), dtype=dtype)
                for a, z in enumerate(ph):
                    block += z*bond[distances[a]]
                block = block[valid][:, valid].copy(order="F")
                block *= weight[:, None]
                block *= weight[None, :]
                w = eigvalsh(block, overwrite_a=True, check_finite=False, driver="evd")
                # Restore all momenta related by symmetries of the square.
                mult = len({(a*x % L, b*y % L) for a, b in product((-1, 1), repeat=2)
                            for x, y in ((i, j), (j, i))})
                values.extend([w]*mult)
                max_block = max(max_block, len(w))
                sectors += 1
    eig = np.sort(np.concatenate(values))[::-1]
    assert len(eig) == N
    print(f"L={L}, sectors computed={sectors}, max block={max_block}, total={N}")
    return eig


def summarize(L, K):
    eig = spectrum(L, K)
    relative = (eig / eig[0])**L
    p_cylinder = 3*K + np.log(eig[0])/L**2
    F = np.log(np.sum(relative))
    print("p_L", p_cylinder + F/L**3, "p_cyl", p_cylinder,
          "scaled_gap", -L*np.log(eig[1]/eig[0]), "F_L", F)
    # Sum from the smallest to avoid subtracting two close large numbers.
    tails = np.cumsum(relative[::-1]**2)[::-1]
    for eps in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
        print(eps, "rank_op", np.count_nonzero(relative > eps),
              "rank_fro", np.count_nonzero(tails > eps**2*tails[0]))


if __name__ == "__main__":
    for side in (3, 4):
        summarize(side, .221654626)

