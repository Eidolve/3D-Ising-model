# Which positive mixture costs survive a change of lattice spacing?

A critical transfer gap sets the length of the cylinder needed for a weak signal. The cost of reproducing that signal also depends on the probability law of the slow mode. Here we take the simultaneous width and copy limit of [Budget.md](Budget.md), and give a different limit at fixed aspect. All widths below are square. We use the critical coupling and $h_q=t_q/s_q$, $t_q\to t$, with the normalization and conditional bulk inputs of [Torus.md](Torus.md), [Modes.md](Modes.md) and, for the single-mode result, [Simple.md](Simple.md). The finite-width numbers at a fixed decimal coupling in Budget.md are separate.

## 1. Stability under transport

Use $\mathcal B_c$ and $\Psi$ from [Budget.md, Section 1](Budget.md). On any standard probability space take bounded probability densities in its definition before $L^2$ closure. For a bounded centred unit variable $X$ define
$$
 C_*(X)=\inf\{c:X\otimes X\in\mathcal B_c\},\qquad
 d_c(A,X)=\operatorname{dist}_2(A X\otimes X,\mathcal B_c),\qquad A\ge0.
$$
Only the law of $X$ matters. Projecting onto $X$ contracts the entropy of each density and the error by conditional expectation. Lifting densities that depend only on $X$ preserves costs and norms. The two operations prove equality, also on closures.

For any bounded centred $f,g$ we have
$$
 f\otimes g\in\mathcal B_{\|f\|_2\|g\|_2}.
$$
For nonzero norms take densities $1+\delta f/\|f\|_2$ and $1+\delta g/\|g\|_2$, and coefficient $\|f\|_2\|g\|_2/\delta^2$. The cost tends to the claimed value by Taylor expansion. Scale down the coefficient if necessary to stay within the budget and use closure. This argument applies to either sign. For any coupling of $X,Y$, expand
$$
 X\otimes X-Y\otimes Y=(X-Y)\otimes X+Y\otimes (X-Y).
$$
Adding representations adds their costs. The same expansion bounds the Hilbert norm. Minimize over couplings to get
$$
 \boxed{\begin{aligned}
 |C_*(X)-C_*(Y)|&\le 2W_2(\mathcal L(X),\mathcal L(Y)),\\
 |d_c(A,X)-d_c(A,Y)|&\le 2A W_2(\mathcal L(X),\mathcal L(Y)).
 \end{aligned}} \tag{1}
$$
Here $W_2$ is quadratic Wasserstein distance. In particular $\|X\|_\infty^{-2}\le C_*(X)\le1$. For the lower bound pair a representation with $X\otimes X$ and use Pinsker on each factor. Membership holds at the infimum by scaling down representations and using closure. No compactness of an entropy ball in the infinite-dimensional space is needed.

## 2. Growing sections and a growing number of copies

Put $E_{i,q}=\log(\lambda_{1,q}/\lambda_{i,q})$. Write $\phi_q$ for the increasing first excitation normalized in the stationary law $\pi_q$. By [Simple.md, (1)](Simple.md), $q(E_{3,q}-E_{2,q})\ge b>0$. By [Modes.md, Section 5](Modes.md) the law of $\phi_q$ converges to the increasing orientation of the first excitation $\phi_t$ of the limiting section. The functions are uniformly bounded by the time-$q$ diagonal bound. Thus the convergence of laws holds in $W_2$. In particular
$$
 \lim_{q\to\infty} C_*(\phi_q)=C_\infty(t):=C_*(\phi_t)\in(0,1].
$$
This is an even continuous function of $t$. Spin reversal negates the oriented variable and diagonal selection using arbitrary $t_q\to t$ proves continuity.

Let $q,k\to\infty$, $s/q\to\infty$ and
$$
 \sqrt k\,e^{-sE_{2,q}}\to A\in(0,\infty),\qquad
 \log r/\sqrt k\to c\in[0,\infty).
$$
Then the optimal total variation error for a mixture of $r$ products between the two sides of $k$ independent layer pairs satisfies
$$
 \boxed{\lim e_k(r)=\Psi(d_c(A,\phi_t)),\qquad
         \lim e_k(r)=0\ \Longleftrightarrow\ c\ge A C_\infty(t).} \tag{2}
$$
Indeed, after extracting the constant and the first excited mode from the normalized density $R_s$, the remaining kernel has sup norm at most $C e^{-(s-q)E_{3,q}}$, by Cauchy–Schwarz on the time-$q$ diagonal. After multiplying by $\sqrt k$ this is $O(e^{-bs/q})$ since $qE_{3,q}$ is bounded. The positive semidefinite kernel $\sqrt k(R_s-1)$ therefore has bounded diagonal and differs uniformly from $A\phi_q\otimes\phi_q$ by $o(1)$. Apply [Budget.md, (1)](Budget.md) and then (1) above. The threshold uses homogeneity and attainment of the budget infimum. The gap in the signal normalization is the **lattice gap**. Replacing it by $\omega_2(t)/q$ would require an error $o(1/s)$.

Equation (2) is unchanged by forgetting the transverse translation of the first layer in each pair. The leading mode is translation invariant, so averaging over this group removes only the uniformly negligible remainder. This completes the growing-width case of [Orientation.md](Orientation.md). At zero field forgetting the global sign still removes the entire leading mode.

An alternative observable is the conditional expectation of centred layer magnetization $M$ after $\lfloor Lq\rfloor$ steps, normalized in $L^2(\pi_q)$. By [Simple.md, (2)](Simple.md) and its overlap lower bound, this differs from $\phi_q$ in sup norm by $O(e^{-b' L})$ for large $L$. By (1) the resulting budget error has the same order uniformly in width. This is an approximation statement about the **exact** conditional expectation. A noisy estimate divided by an exponentially small norm can be expensive.

## 3. Fixed aspect and all ranks

Take instead $s/q\to a>0$. On the section probability space of [Modes.md](Modes.md) define the density with respect to two independent sections
$$
 R^a(x,y)=\sum_{i\ge1} e^{-a\omega_i}u_i(x)u_i(y).
$$
The series converges in $L^2$ by the trace bound. It is the joint density at separation $a$ by conditional translation. Equivalently one may use the standard Borel space of the countable vector of mode values with its induced law. Define $e^a(r)$ as the infimum of TV distance to mixtures of $r$ product probability measures on this space, allowing either factor to be arbitrary. If $e_{q,s}(r)$ is the corresponding single-pair lattice error, then
$$
 \sup_{r\ge1}|e_{q,s}(r)-e^a(r)|\to0 . \tag{3}
$$
This statement needs no simplicity input.

To prove it, start with any subsequence and extract joint convergence of the modes as in Modes.md. For each fixed finite list, couple a lattice section with a continuum section so that the corresponding coordinates converge in mean square. This is possible by boundedness and weak convergence of the vectors, followed by conditional filling. Basis rotations in a limiting cluster do not change $R^a$. Choose the cutoff at a cluster end. On two independent copies of the coupling, the two truncated kernels differ by $o(1)$ in $L^2$. The discarded squared norms are sums of $e^{-2sE_{i,q}}$ or $e^{-2a\omega_i}$ and tend uniformly to zero as the cutoff increases. The lifted target laws therefore have arbitrarily small TV distance. Lifting any product mixture by independent conditional filling preserves its number of terms and the error to its own lifted target. Project to the other side of the coupling. This gives both inequalities with the same additive error for every $r$ and proves (3).

For example the mutual information of two full layers tends to $\mathbb E R^a\log R^a$ under independent section draws by the same coupling and the fixed-aspect density bounds. The continuum mixture problem uses the distribution of the eigenfunctions as well as the energy levels. No solution of that optimization is assumed in (3).
