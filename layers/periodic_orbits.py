"""Compress invariant middle-layer sums, and evaluate all entries at q=s=4."""
from periodic_sample import Q, N, STATES, BITS, SIZE, ALL, K, layer, bonds
from pathlib import Path
import csv
import numpy as np
from scipy.optimize import nnls


def orbit_index():
    smallest = STATES.copy()
    lattice = np.arange(N).reshape(Q,Q)
    for face in (lattice, lattice.T):
        for rot in range(4):
            for i in range(Q):
                for j in range(Q):
                    perm = np.roll(np.rot90(face, rot), (i,j), (0,1))
                    z = np.zeros_like(STATES)
                    for start, finish in enumerate(perm.flat):
                        z |= ((STATES >> start) & 1) << int(finish)
                    smallest = np.minimum(smallest, np.minimum(z, ALL-z))
    return np.unique(smallest, return_inverse=True, return_counts=True)


def orbit_nodes(gram, weights, limit):
    # Nonnegative orthogonal matching pursuit on the orbit-averaged projectors.
    # Work in Gram coordinates, independent of the transfer eigenbasis.
    basis = np.linalg.cholesky(gram).T
    goal = basis @ weights
    residual = goal.copy()
    norms = np.linalg.norm(basis,axis=0)
    active = []
    for t in range(1,limit+1):
        gains = (basis.T @ residual)/norms
        gains[active] = -np.inf
        active.append(int(gains.argmax()))
        beta, _ = nnls(basis[:,active],goal)
        coeff = np.zeros_like(weights)
        coeff[active] = beta
        residual = goal - basis @ coeff
        yield t, coeff / coeff.sum()


def transfer(x, d):
    return bonds(x*d,K)*d


def evaluate(weights_out):
    roots, label, count = orbit_index()
    d = layer()
    x = d[roots,None]*np.exp(K*(N-2*BITS[roots[:,None] ^ STATES]))*d
    rows = transfer(x,d)
    del x
    diag = rows[np.arange(len(roots)), roots]
    measure = diag*count
    measure /= measure.sum()
    sums = np.array([np.bincount(label, weights=row**2) for row in rows])
    gram = sums / (diag[:,None]*diag*count)
    assert np.max(np.abs(gram-gram.T)) < 1e-12
    exact = transfer(transfer(rows,d),d)
    diagonal = (np.arange(len(roots)), roots)
    trace = count @ exact[diagonal]
    pressure = np.log(trace) / (Q*N)
    # 1 is the weight at each middle spin in the uncompressed sum.
    for t, coeff in orbit_nodes(gram,measure,64):
        if t not in (4,8,16,32,64):
            continue
        approx = transfer(transfer(rows*(coeff/measure)[label],d),d)
        ratio = approx/exact
        for idx in np.flatnonzero(coeff):
            # Each configuration z in this orbit contributes
            # multiplier * T^2(:,z) * T^2(z,:).
            multiplier = coeff[idx]/(measure[idx]*ratio[0,0])
            weights_out.writerow([t, f"{roots[idx]:04x}", count[idx],
                                  f"{coeff[idx]:.17g}", f"{multiplier:.17g}"])
        trace_ratio = (count @ approx[diagonal]) / trace
        # Sum in the opposite order, closing on the weighted middle layer.
        middle = (count*(coeff/measure)) @ exact[diagonal]
        assert abs(middle/trace - trace_ratio) < 1e-12
        dp_raw = np.log(trace_ratio) / (Q*N)
        dp_cal = np.log(trace_ratio/ratio[0,0]) / (Q*N)
        raw = np.max(np.abs(ratio-1))
        err = np.abs(ratio/ratio[0,0]-1)
        i,j = np.unravel_index(err.argmax(),err.shape)
        rms = np.sqrt(np.sum(count*(err*err).sum(axis=1)))/SIZE
        yield [len(roots),t,int(np.count_nonzero(coeff)),int(count[coeff>0].sum()),
               f"{raw:.10g}",f"{err.max():.10g}",f"{rms:.10g}",f"{err[0,ALL]:.10g}",
               f"{roots[i]:04x}",f"{j:04x}",f"{pressure:.15g}",
               f"{trace_ratio:.15g}", f"{ratio[0,0]:.15g}",
               f"{dp_raw:.10g}", f"{dp_cal:.10g}"]


if __name__ == "__main__":
    with (Path(__file__).with_suffix(".csv").open("w",newline="") as out,
          Path(__file__).with_name("periodic_weights.csv").open("w",newline="") as w):
        weights_out = csv.writer(w, lineterminator="\n")
        weights_out.writerow(["rounds","representative","size","mass","multiplier"])
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(["total_orbits","rounds","orbits","terms","raw_max",
                         "calibrated_max","calibrated_rms","opposite","x","y","pressure",
                         "raw_trace_ratio","raw_plus_ratio","dp_raw","dp_calibrated"])
        for line in evaluate(weights_out):
            writer.writerow(line)
            out.flush()
