# First excited eigenfunction of the zero-field transfer matrix

Let $T$ be the symmetric Ising transfer matrix of a periodic $q$ by $q$ transverse layer with all nearest-neighbour couplings $K>0$ and zero field. Write $v_1,v_2$ for unit vectors of its largest and second largest eigenvalues, $v_1>0$, and $\pi(s)=v_1(s)^2$. Then $\phi=v_2/v_1$ has mean zero and variance one under $\pi$.

**Finite-size result.** At the fixed rational coupling $K=0.221654626$, integer computations give these enclosures for $\|\phi\|_\infty$.

| $q$ | Lower | Upper |
|---:|---:|---:|
| 3 | 1.4122607265 | 1.4122607285 |
| 4 | 1.5096943374 | 1.5096952321 |
| 5 | 1.5711877231 | 1.5766161137 |

In particular all three distributions obey
$$
 \log\mathbb E_\pi e^{u\phi}<\tfrac12u^2\qquad (u\ne0).
$$
Indeed the symmetry proved below eliminates odd moments. With $B=\|\phi\|_\infty<\sqrt3$ and $j\ge2$ we have
$\mathbb E_\pi\phi^{2j}\le B^{2j-2}<3^{j-1}\le(2j-1)!!$.
Comparing the power series proves the claim for every real argument. The value of $K$ here is a specified input. No equality to the exact infinite-volume critical point is assumed.

## Why a single coordinate suffices at any size

The stochastic matrix
$$
 P(s,x)=\frac{T(s,x)v_1(x)}{\lambda_1 v_1(s)}
$$
is self-adjoint in $L^2(\pi)$ and has eigenfunctions $v_j/v_1$. A row of $P$ as a measure on $x$ is proportional to
$$
 d(x)v_1(x)\exp(K s\cdot x),\qquad
 d(x)=\exp\big(\tfrac K2\sum_{i\sim j}x_i x_j\big).
$$
The Perron vector $v_1$ is log-supermodular. Apply powers of $T$ to the constant function, use closure of log-supermodularity under products and summation over spins, and take the normalized limit. Thus each row, and each interpolation in its external fields, satisfies FKG, even after conditioning on spins. Adjacent spins have strictly positive covariance. Given all other spins, the odds ratio on their edge is strictly greater than one by the factor from $d$. The covariance of their conditional means is nonnegative by monotonicity and FKG.

For a nonconstant increasing $f$, there exists a coordinate $j$ for which $\operatorname{Cov}(f,x_j)>0$. Condition on all other coordinates, use full support and a strictly positive edge increment of $f$, then use the same conditional-mean argument. For a neighbour $i$ of $j$, conditioning on $x_j$ gives
$$
 \operatorname{Cov}(f,x_i)\ \ge \frac{\operatorname{Cov}(f,x_j)\operatorname{Cov}(x_i,x_j)}{\operatorname{Var}(x_j)}>0.
$$
Connectedness propagates this to all sites. Hence flipping any entry of $s$ from minus to plus strictly increases $Pf(s)$ by integrating this covariance in the corresponding field.

On mean-zero functions the closed cone of increasing functions is pointed and has nonempty interior. The preceding calculation shows that $P$ maps every nonzero element of this cone into its interior. The finite-dimensional Perron theorem for a strongly positive cone map gives a simple leading eigenvalue on this subspace, with strictly increasing eigenfunction. It is $\lambda_2/\lambda_1$ since the one-site transfer factors are positive definite. Choose $\phi$ increasing. Every geometric symmetry of the square layer preserves $\phi$ by uniqueness, and $-\phi(-s)$ is another normalized increasing eigenfunction, so $\phi$ is odd. Consequently
$$
 \|\phi\|_\infty=\phi(+)=v_2(+)/v_1(+).
$$
The argument needs only positive axial couplings and a connected ferromagnetic layer with positive couplings on its edges. At nonzero field the increasing-eigenfunction conclusion persists, while the spin-flip argument uses zero field.

## Integer enclosures

Put $n=q^2$, $N=2^{n-1}$, $t=e^{-2K}$. If $b(s)$ counts disagreeing in-plane bonds and $H$ is Hamming distance, use
$$
 A=e^{-3nK}T,\qquad A_{sx}=t^{b(s)/2+H(s,x)+b(x)/2}.
$$
The exponents $b/2$ are integers because the plane has even degrees. In each parity $p=\pm1$ retain states where one spin is positive, using normalized sums or differences of a state and its complement. The retained all-plus coordinate of a unit eigenvector is $\sqrt2$ times its original value. This factor cancels in the ratio.

Let $G$ consist of translations and the eight square symmetries. On its invariant subspace at parity $p$, the trace is
$$
 \tau_p=\frac1{8n}\sum_{g\in G}\sum_{s\text{ retained}}
 t^{b(s)}\big(t^{H(s,gs)}+p\,t^{n-H(s,gs)}\big).
$$
This is the trace of $A$ times the two commuting group projections. Both $s$ and its complement give the same summand in the full-space trace. The program counts occurrences of each pair $(b,H)$ with integers.

Floating-point iteration only generates a proposed vector $x$ and scalar $\mu$, rounded to multiples of $1/F$ with $F=2^{44}$. All subsequent bounds use integers and rational arithmetic. The 39th and 40th degree alternating Taylor polynomials at $-2K$ enclose $t$. For each $0\le j\le25$ they determine the same integer $c_j=\lfloor 2^{60}t^j\rfloor$ after taking powers and rounding down. In the trace formula directed bounds on each signed term give an upper bound $U_p$ on $\tau_p$.

To bound $Ax$, perform diagonal scaling, $n$ one-bit transformations and diagonal scaling again. Each of the first $n-1$ transformations combines a pair by $a+tb,b+ta$. For the last spin, pair each configuration with the complement on the retained bits and use $pt$ in place of $t$. Each multiplication by $t^j$ uses $\lfloor m c_j/2^{60}\rfloor$ on an integer input $m$. For an integer magnitude bound $M$ this costs at most $1+M/2^{60}$ units of absolute error. Start with $M=F,E=0$. At each stage replace
$$
 (M,E)\longmapsto (aM+e,aE+e),\qquad e=1+M/2^{60},
$$
where $a=1$ for the diagonals and $a=1.65>1+t$ otherwise. These bounds also keep every stored signed integer within 64 bits. Products and sums of squares use signed 128-bit integers. With $r$ the maximum observed absolute integer residual after flooring the proposed $\mu x$, the true residual norm is at most $(r+E+1)\sqrt N/F$.

Project $x$ onto the $G$-invariants, obtaining $y$. The residual cannot increase, and the origin coordinate is unchanged. If $d$ bounds the coordinate discrepancy in integer units for each of the five generators (two unit translations, exchange of axes, two reflections), then
$\|y-x\|_2\le(q+3)d\sqrt N/F$.
The same discrepancy holds for inverse generators. Each axis needs at most $\lfloor q/2\rfloor$ translations. This and the integer sum of squares bound $\|y\|$ above and below. The observed generator discrepancies were zero in all six cases.

Let $\delta$ bound the residual norm of $y/\|y\|$. Some eigenvalue in the sector lies within $\delta$ of $\mu$. By positive definiteness every other eigenvalue is at most $b=U_p-\mu+\delta$. In all six cases $b<\mu-\delta$, identifying the sector leader. The cone argument identifies these leaders with the first two eigenvectors of the full transfer matrix. Projecting the residual orthogonally to the sector leader bounds the sine of the angle by $\delta/(\mu-b)$. Thus the distance to a suitably signed unit eigenvector is at most $3\delta/[2(\mu-b)]$ since $\sqrt2<3/2$. The resulting origin intervals are positive. Dividing the odd interval by the even one gives the table.

## Reproduction

Run in the directory containing phi.cpp and phi.py with GCC and Python 3.

```sh
g++ -O3 -std=c++20 -march=native -fopenmp phi.cpp -o phi
OMP_NUM_THREADS=2 python phi.py
```

The column raw_mu in phi.csv is for orientation. The residual and sector traces are rounded upwards. The origin and ratio bounds are rounded outwards.

## Coupling dependence

The inequality $\|\phi\|_\infty<\sqrt3$ persists throughout $|K-0.221654626|\le4\cdot10^{-6}$ for these three widths. For $\delta=4\cdot10^{-6}$ set $z=6n\delta$. Each entry of the scaled matrix $A$ is an exponential with slope in $[-6n,0]$ in its log. Consequently the entrywise absolute change is bounded by $z/(1-z)$ times the original entry. Applying the Rayleigh bound to the coordinatewise absolute vector gives an operator norm change at most
$$
 d=\frac z{1-z}(\mu_++\delta_+),
$$
where $\delta_p$ denotes the residual bound in parity $p$. Within the geometric invariants in that parity the spectral separation is at least $g_p=2(\mu_p-\delta_p)-U_p$. The new eigenvalue is within $d$ of the old one by the variational principle. Projecting its eigenvector equation onto the old complementary space bounds the change of the unit vector by $3d/[2(g_p-d)]$ after choosing its sign. Increase the odd origin upper bound by this amount in its sector and decrease the even lower bound by the analogous amount. The resulting ratio bounds are $1.415,1.521,1.722$ respectively, each rounded up. This interval statement does not locate $K_c$.

For any fixed square side $q\ge3$, the unit Gaussian moment bound also holds for sufficiently large and sufficiently small positive $K$ at zero field. At large $K$ the scaled matrix $A$ tends to the projector onto the two aligned states. Each parity leader converges to the corresponding normalized sum or difference. Monotonicity then gives $\|\phi\|_\infty\to1$.

At small $K$ consider $2^{-n}T$ on functions under the uniform spin law. Its limit projects onto constants. On the odd translation-invariant sector the first derivative at zero is the projection onto $M/\sqrt n$, where $M$ is the total spin. The in-plane terms vanish there by parity and the inter-plane derivative has kernel $\sum_i s_i x_i$. Thus $\phi\to M/\sqrt n$ entrywise and $\pi$ tends to the uniform law. The limiting moment generating function is $\cosh(u/\sqrt n)^n<e^{u^2/2}$ for $u\ne0$. The limiting fourth cumulant is $-2/n$, which gives the strict inequality uniformly near zero by symmetry, unit variance and bounded sixth moments. The bounded supports cover large $|u|$, and on intermediate compact intervals the strict inequality persists by continuity. Here $\|\phi\|_\infty\to q$ illustrates that the simple supremum bound is only sufficient.

See [the limiting cost of positive mixtures](../theory/Budget.md) for how these moment inequalities determine a full error curve.
