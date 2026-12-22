"""Middle-layer quadrature without transfer eigendata. Run with NumPy 2.x."""
import os
os.environ["OPENBLAS_NUM_THREADS"] = "2"
import csv
from pathlib import Path
import numpy as np

Q, K = 4, 0.221654626
N, SIZE = Q**2, 1 << (Q**2)
ALL = SIZE-1
STATES = np.arange(SIZE, dtype=np.uint32)
BITS = np.bitwise_count(STATES).astype(int)


def layer():
    # Each undirected bond of the square torus occurs once.
    e = np.zeros(SIZE, dtype=int)
    cells = np.arange(N).reshape(Q, Q)
    for direction in (0, 1):
        for i, j in zip(cells.flat, np.roll(cells, 1, direction).flat):
            e += 1-2*(((STATES >> int(i)) ^ (STATES >> int(j))) & 1).astype(int)
    return np.exp((K/2)*e)


def bonds(rows, coupling):
    # Multiply by W(coupling) tensor-powered 16 times. Process four bits
    # together and rotate them to the front. Four rotations restore order.
    b = np.arange(16, dtype=np.uint32)
    w = np.exp(coupling*(4-2*BITS[b[:, None] ^ b]))
    for _ in range(4):
        rows = (rows.reshape(-1, 16) @ w).reshape(-1, SIZE//16, 16)
        rows = rows.transpose(0, 2, 1).copy()
    return rows.reshape(-1, SIZE)


def endpoints():
    # Include aligned layers, checkerboards, stripes, bands and isolated flips.
    base = [0, 0x5a5a, 0x5555, 0x00ff, 0x3333, 0x0505, 0x0033, 0x0001]
    seen = set(base)
    rng = np.random.default_rng(913)
    while len(base) < 64:
        z = int(rng.integers(SIZE))
        if z not in seen and ALL-z not in seen:
            base.append(z)
            seen.add(z)
    x = np.array(base, dtype=np.uint32)
    return np.concatenate((x, ALL-x))


def draw(rng, p, count, paired, stratified):
    n = count//2 if paired else count
    if stratified:
        # A uniform jitter in each equiprobable stratum, ordered by |M|.
        order = np.argsort(np.abs(2*BITS-N), kind="stable")
        cdf = np.cumsum(p[order])
        cdf[-1] = 1
        z = order[np.searchsorted(cdf, (np.arange(n)+rng.random(n))/n)]
    else:
        z = rng.choice(SIZE, n, p=p)
    if paired:
        z = np.concatenate((z, ALL-z))
    return z


def run():
    d = layer()
    diag = d*d*bonds(d*d, 2*K).ravel()
    trace = diag.sum()
    p = diag/trace
    end = endpoints()
    rows = d[end, None]*np.exp(K*(N-2*BITS[end[:, None] ^ STATES]))*d
    assert np.allclose((rows*rows).sum(axis=1), diag[end], rtol=5e-13, atol=0)
    for u in (2, 3, 4):
        rows = bonds(rows*d, K)*d
        reference = rows @ rows.T
        for budget in (64, 256, 1024, 4096, 16384):
            for repeat in range(12):
                for law in ("uniform", "diagonal", "paired", "strata", "both"):
                    stratified = law in ("strata", "both")
                    paired = law in ("paired", "both")
                    rng = np.random.default_rng([7391, budget, repeat])
                    if law == "uniform":
                        z = rng.integers(SIZE, size=budget)
                        inv = SIZE
                    else:
                        z = draw(rng, p, budget, paired, stratified)
                        inv = trace/diag[z]
                    factors = rows[:, z]*np.sqrt(inv/budget)
                    ratio = (factors @ factors.T)/reference
                    raw = np.max(np.abs(ratio-1))
                    calibrated = ratio/ratio[0, 0]-1
                    error = np.abs(calibrated)
                    i, j = np.unravel_index(error.argmax(), error.shape)
                    yield [2*u, budget, repeat, law, len(np.unique(z)),
                           f"{raw:.10g}", f"{error.max():.10g}",
                           f"{np.sqrt(np.mean(error**2)):.10g}",
                           f"{abs(calibrated[0,64]):.10g}",
                           f"{end[i]:04x}", f"{end[j]:04x}"]


if __name__ == "__main__":
    with Path(__file__).with_suffix(".csv").open("w", newline="") as output:
        writer = csv.writer(output, lineterminator="\n")
        writer.writerow(["s","terms","repeat","law","distinct","raw_max",
                         "calibrated_max","calibrated_rms","opposite","x","y"])
        writer.writerows(run())
