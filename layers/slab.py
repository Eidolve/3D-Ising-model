"""Full spectra normalized by exp(3*K*L**2), and square-cylinder summaries."""
import numpy as np
if __package__:
    from .spectrum import square, spectrum as diagonalize
else:
    from spectrum import square, spectrum as diagonalize


def spectrum(L, K):
    """Preserve the original descending normalized spectrum interface."""
    dims = []
    d, shift = square(L, K=K)
    vals = diagonalize(L, d, shift, lambda r: dims.append(r[5]), K=K)
    print(f"L={L}, sectors computed={len(dims)}, max block={max(dims)}, total={len(vals)}")
    return vals[::-1] * np.exp(-3*K*L**2)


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


