# Aligned boundary planes in the ordered phase

At $K>K_c$ and zero field, the free two-point function does not decay to zero. The connected correlation in the plus phase does. It gives an exponentially accurate trial state with an aligned boundary at depth $n$.

Let $S$ be an $L\times L$ square with $N=L^2$ sites. In the infinite cylinder $S\times\mathbb Z$ fix the exterior lateral neighbours to plus. Each site $i\in S$ acquires field $h_i=K$ times its number of missing in-plane neighbours. Write
$$
 d(s)=\exp\left(\frac K2\sum_{\langle i,j\rangle\subset S}s_i s_j+
                 \frac12\sum_{i\in S} h_i s_i\right),
 \qquad T_{st}=d(s)e^{K s\cdot t}d(t).
$$
Let $v$ be the positive unit eigenvector for the top eigenvalue $\lambda$, and let $e_+$ denote the coordinate vector of the all-plus layer. For $x_n=T^n e_+$ and $n\ge1$,
$$
 \boxed{\displaystyle
 0\le\frac1N\log\lambda-
 \frac1N\log\frac{x_n^\mathsf{T}T x_n}{x_n^\mathsf{T}x_n}
 \le\sum_{u\in\mathbb Z^2}
 \operatorname{Cov}_{K,0}^{+}(\sigma_0,\sigma_{(u,2n)})
 \le C_K e^{-c_K n}.}
 \tag{1}
$$
The covariance is in the infinite-volume plus state. The constants are uniform in $L$ for each fixed $K>K_c$.

## Correlation of two pinned planes

The stationary law of a layer of the cylinder is $v_s^2$ and the transition probabilities are $T_{st}v_t/(\lambda v_s)$. These formulas follow by sending the two end layers to infinity in the transfer representation. Let $A,B$ be the events that the layers at positions $0,2n$ are entirely plus. The transition law implies
$$
 \frac{\Pr(A\cap B)}{\Pr(A)\Pr(B)}
 =\frac{e_+^\mathsf{T}T^{2n}e_+}{\lambda^{2n}v_+^2}
 =\frac{\|x_n\|_2^2}{(v^\mathsf{T}x_n)^2}. \tag{2}
$$
Since $T/\lambda$ is positive semidefinite and its Perron direction has eigenvalue one, the right side of (2) bounds the inverse normalized Rayleigh quotient from above.

To bound the log of (2), order the spins in each plane. Telescope the log probabilities over the two prefixes by taking one mixed difference for every pair $i,j$ in opposite planes. Each summand is
$$
 \log\frac{\Pr_C(\sigma_i=+,\sigma_j=+)}
 {\Pr_C(\sigma_i=+)\Pr_C(\sigma_j=+)}
 =\log\left(1+\frac{\operatorname{Cov}_C(\sigma_i,\sigma_j)}
 {4\Pr_C(\sigma_i=+)\Pr_C(\sigma_j=+)}\right),
$$
where $C$ imposes all preceding plus spins in each prefix. The covariance is nonnegative by positive association and each marginal plus probability is at least $1/2$. The summand is therefore at most $\operatorname{Cov}_C(\sigma_i,\sigma_j)$.

GHS monotonicity of covariance in nonnegative fields [1] gives
$$
 \operatorname{Cov}_C(\sigma_i,\sigma_j)
 \le \operatorname{Cov}_{K,0}^{+}(\sigma_i,\sigma_j).
$$
Indeed start with a large plus-boundary box containing the finite cylinder. Pin the shell around that cylinder to plus and add the prefix pins using fields tending to positive infinity. These operations decrease covariances. The shell isolates the cylinder. Send the outer box to infinity, then both cylinder caps to infinity. For each fixed $L$ the positive transfer gives the stationary law above, also under the finite conditioning $C$.

Summing over the $N$ locations of $i$ and enlarging the sum over $j$ to the entire opposite plane proves the covariance bound in (1). Duminil-Copin, Goswami and Raoufi [2] give exponential decay of the truncated two-point function in the ordered pure phase. Since $\|(u,2n)\|_\infty\ge (\|u\|_\infty+2n)/2$, its sum over the transverse plane is exponentially small in $n$.

## Pressure and representation

The Rayleigh quotient is the ratio of partition functions for axial lengths $2n+1$ and $2n$ in bonds with both end planes pinned plus. The half weights at the two ends cancel in this ratio. The trial vector is a projected entangled pair state with virtual dimension at most $2^n$. There are $n$ unfixed spins per column, including the physical layer. Each of their in-plane bonds factors through one binary virtual index, and the bottom plus plane contributes local fields and a scalar.

The lateral fields and the difference between free and periodic transverse edges change every transfer entry by a factor $e^{O(KL)}$. The same multiplicative comparison holds for the positive trial quotient and for the Perron eigenvalue. These contributions disappear in the pressure per site as $L\to\infty$. Thus the periodic bulk problem also admits error $O_K(D^{-c_K/\log 2})$ for the two-dimensional variational class by choosing $n=\lfloor\log_2 D\rfloor$. No uniform decay rate as $K\downarrow K_c$ is claimed.

## References

1. R. B. Griffiths, C. A. Hurst and S. Sherman, [Concavity of magnetization of an Ising ferromagnet in a positive external field](https://doi.org/10.1063/1.1665211), J. Math. Phys. 11 (1970), 790–795.
2. H. Duminil-Copin, S. Goswami and A. Raoufi, [Exponential decay of truncated correlations for the Ising model in any dimension for all but the critical temperature](https://arxiv.org/abs/1808.00439), for the ordered pure phase.
