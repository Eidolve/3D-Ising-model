# Periodic pressure and the transfer spectrum of the cubic Ising model

*Research note · 21 December 2026*

For the nearest-neighbour ferromagnet, one ratio of slab partition functions bounds the trace of the normalized transfer matrix. A finite cube with pinned spins gives a computable upper bound on the periodic pressure error. Under the lattice estimates specified in Section 3, the error at criticality is of order one per cube, the inverse correlation length in an infinite cylinder is of order $1/L$, and the logarithm of the number of transfer levels below scaled energy $E$ is of order $E^{2/3}$. The last statement follows from comparing a trace with the information shared by two cross-sections. None of the arguments requires the numerical value of a critical exponent.

The finite inequalities in Sections 1 and 2 use classical ferromagnetic inequalities, including the boundary-influence theorem of Ding, Song and Sun. The asymptotic results use estimates from a recent preprint by Huang as explicit assumptions. They are conditional on those estimates. A comparison up to constants does not determine a limiting amplitude.

[Spectrum.md](../Spectrum.md) derives the necessary conditional odds from the pair and shell estimates and extends the spectral laws to nonzero fields in a bounded critical window. [PeriodicMass.md](../PeriodicMass.md) treats the massive tail. [The finite computation](../../layers/Power5.md) extends the table to width five with an estimated spectral remainder.

## 1. Bounding a trace by two face assignments

Let $K\ge0$ be the common bond coupling, $h\in\mathbb R$ the site field, and $S$ a rectangular periodic cross-section. All finite side lengths of tori are at least three. For a spin row $s\in\{-1,1\}^S$ set

$$
 D(s)=\exp\left\{K\sum_{xy\in E(S)}s_xs_y+h\sum_{x\in S}s_x\right\},
 \qquad T_{st}=D(s)^{1/2}\,e^{K\sum_xs_xt_x}\,D(t)^{1/2}.
$$

The transfer matrix $T$ is symmetric and positive semidefinite by the tensor product of the two-state bond matrices. It has strictly positive entries. Write its eigenvalues as $\lambda_1>\lambda_2\ge\cdots\ge0$ and its positive unit Perron vector as $v$. Let $A=T^k$, $k\ge1$. The entry $A_{st}$ is the partition function of a slab of length $k$ with ends fixed to $s,t$ and half weights on the end layers. Let $+$ and $-$ denote the two constant rows. Define

$$
 B_k=\log\frac{A_{++}A_{--}}{A_{+-}^2},
 \qquad F_k=\log\operatorname{Tr}[(T/\lambda_1)^k].
$$

**Proposition 1.** For all such slabs,

$$
 0\le F_k\le\log\frac{1+e^{B_k/2}}2\le B_k/2.
 \tag{1}
$$

The transfer eigenvalues also satisfy

$$
 (\lambda_2/\lambda_1)^k\le1-e^{-2B_k}.
 \tag{2}
$$

**Proof.** The entries of $A$ are log-supermodular on the two rows. This is the FKG lattice condition after summing over interior spins. Equivalently, the odds of each spin increase as any other assigned spins are raised, by ferromagnetic monotonicity. Applying this to the configurations $(+, -)$ and $(s,s)$ gives $A_{ss}A_{+-}\le A_{+,s}A_{s,-}$. Summing over $s$ yields

$$
 A_{+-}\operatorname{Tr} A\le (A^2)_{+-}.
$$

The spectrum of $2A/\lambda_1^k-I$ lies in $[-1,1]$. Sandwiching it by $A^{1/2}$ and applying Cauchy–Schwarz to the two constant rows gives

$$
 2(A^2)_{+-}/\lambda_1^k-A_{+-}\le\sqrt{A_{++}A_{--}}.
$$

This proves (1).

For any $b$, the function $g_b(s)=\log A_{sb}-\log A_{s,-}$ is increasing in $s$. Its range is at most $B_k$ by increasing $b$ to $+$. Subtracting $g_{b'}$ shows that every absolute log cross ratio of $A$ is at most $2B_k$. The stochastic matrix $P_{st}=A_{st}v_t/(\lambda_1^k v_s)$ has the same cross ratios and invariant law $\pi_s=v_s^2$. Comparing two rows and summing over a column variable gives $P_{st}\ge e^{-2B_k}P_{s't}$ for all $s,s',t$. Hence $P_{st}\ge e^{-2B_k}\pi_t$. Subtract this multiple of the projection to constants. The remainder is nonnegative with row sum $1-e^{-2B_k}$. On the mean-zero space it agrees with $P$, proving (2). This is a spectral gap for transfer in a spatial direction, distinct from the relaxation gap of a spin-update algorithm.

## 2. A finite, unconditional pressure interval

Let $Q_R=[-R,R]^3\cap\mathbb Z^3$, with outermost shell $\partial Q_R$ in the maximum norm. For $1\le a<R$ put $U_a=\{0,\ldots,a-1\}^2\times\{0\}$. In the cube with zero field let $Z_{\epsilon,\tau}$ denote the partition function with all spins on $U_a$ fixed to $\epsilon$ and all spins on $\partial Q_R$ fixed to $\tau$. Define

$$
 \delta_K(a,R)=\log\frac{Z_{+,+}Z_{-,-}}{Z_{+,-}Z_{-,+}}.
$$

This uses four finite partition functions, with just two distinct values by spin reversal. A smaller patch contained in $U_a$ has no larger constant-sign log cross ratio. To see this, wire that patch to a single auxiliary spin and the shell to another by couplings sent to infinity. In zero field the log cross ratio is four times the inverse hyperbolic tangent of the correlation of the two auxiliary spins. Strengthening the wiring increases that correlation by Griffiths' inequality.

**Lemma 2.** Suppose $k>R$, both side lengths of $S$ exceed $2R+1$, and $S$ can be tiled by $M$ rectangles with each side at most $a$. Then

$$
 B_k\le M\delta_K(a,R).
 \tag{3}
$$

**Proof.** Telescope the log odds of the two constant first-face assignments, changing one rectangle from all minus to all plus at a time, once for each sign of the far face. The difference of the two sums is $B_k$. In each term all other first-face spins have identical prescribed values in both experiments.

Draw a cube of radius $R$ about a corner of the rectangle, with axes oriented so the rectangle lies inside the translate of $U_a$. The cube lifts without wrapping and the far face lies outside it. In the slab only the half of the cube on the interior side of the first face occurs. Condition on its outer shell, meaning the sites of the lifted cube at maximum distance $R$ that belong to the slab. By the spatial Markov property the probability of each patch assignment is a mixture over the shell. Its odds between all plus and all minus lie between the smallest and largest conditional odds over shell assignments. By ferromagnetic monotonicity these extrema occur with every free shell spin minus or plus, respectively. Indeed the all-plus probability is increasing and the all-minus probability decreasing.

Here is the comparison to zero field, following Huang [2, §14.4.1]. Delete common pins, retaining the fields they induce. Contract the patch to a single spin $o$ by restricting to its two constant assignments. Its two weights have exactly the desired odds. Call the log odds under the two shell signs $l_+,l_-$. Adding the common field $-(l_++l_-)/4$ to $o$ centers the two log odds at zero. The difference of the new means is $2\tanh((l_+-l_-)/4)$. Theorem 1.1 of Ding, Song and Sun [1] bounds this by the difference with all common fields set to zero. In this zero-field comparison, the two shell choices give opposite spin means. Wiring the free shell spins to a second auxiliary spin realizes the positive mean as a zero-field correlation. Restoring any deleted vertices and missing edges, completing the cube, raising weakened bonds to $K$ and enlarging the wired sets can only increase it by Griffiths' inequality. The half weights on the first layer only weaken bonds. This gives $l_+-l_-\le\delta_K(a,R)$, and summing proves (3). The same proof works at any common field and with inhomogeneous common fields in the slab.

**Theorem 3.** Let $p_L(K,h)$ be $L^{-3}\log Z$ on the periodic cube and $p(K,h)$ the infinite-volume pressure. If $2R+1<L$ and $1\le a<R$, then

$$
 \boxed{\quad 0\le p_L(K,h)-p(K,h)
 \le\frac{3\lceil L/a\rceil^2\,\delta_K(a,R)}{L^3}.\quad}
 \tag{4}
$$

**Proof.** For a torus of volume $V=k|S|$, doubling the length $k$ drops the pressure by

$$
 \frac{F_k-F_{2k}/2}{V}.
$$

This is nonnegative since the sum of squares of the normalized eigenvalue powers is at most the square of their sum. By (1)–(3) the drop is at most $M\delta_K(a,R)/(2V)$. Double each of the three sides in succession. At stage $j$ the starting cube has side $2^jL$. In all three steps the ratio $M/V$ is at most $2^{-j}\lceil L/a\rceil^2/L^3$, using the original patch and cube sizes at every stage. Indeed each already doubled transverse side doubles at most the number of patches along it and exactly doubles the volume. Summing over stages gives (4), since the periodic pressures converge to the bulk pressure by the usual surface-to-volume bound. No critical estimate enters (4).

For a given $L$ the right side can be minimized over $a,R$ or compared with the elementary bound $3K/L$ from cutting the wraparound edges for $h\ge0$ and using spin reversal otherwise. Evaluating even the finite quantities can still cost exponentially in the cross-sectional area.

## 3. The conditional input

The asymptotic results in Sections 3–5 assume the following critical lattice estimates for the homogeneous model. The first suffices for the upper bounds.

- **Separated odds.** For $1\le a<R/C_0$, $\delta_{K_c}(a,R)\le C(a/R)^\alpha$ with $\alpha>0$. This follows from the claims of Huang [2, Corollary 14.10, (14.21) and (7.1)]. The same comparison as in Lemma 2 applies to patches inside a full cube and to changes outside it, by conditioning on the shell. In particular, put $b=\delta_{K_c}(a,R)$. Two arbitrary shell assignments change the probability of any specified, possibly mixed, patch assignment by a factor in $[e^{-2b},e^{2b}]$. For clarity, with the two shell signs fixed, the ratio of assignment probabilities is increasing in the assignment by the FKG lattice condition. Its maximum-to-minimum ratio is at most $e^b$, so every ratio lies in $[e^{-b},e^b]$. To compare arbitrary shell assignments, first compare each to all minus. Each such ordered comparison has the same bound on its range by FKG. Averages over shell assignments preserve the resulting factor $e^{2b}$.

- **Pairs and plus boundary.** At $K_c,h=0$, let $G(x)$ be the infinite-volume pair correlation and $A_r=r^{-3}\sum_{x\in Q_r}G(x)$. Assume
  $$
  G(x)\asymp A_{1\vee\|x\|_\infty},\qquad
  c(R/r)^b\le A_r/A_R\le C(R/r)^d,
  \qquad 0<b\le d<2,
  $$
  for $R\ge r\ge1$. Also assume that the central spin mean in $Q_r$ with plus shell is at most $C\sqrt{A_r}$. See [2, (3.9), (7.1), Theorem 14.8]. Only a strict upper power below two is needed for integrability on a plane.

The preprint [2] has not been independently verified here. These assumptions refer to finite or infinite lattice estimates, without a conformal-limit assumption. The method of lifting local patches in periodic geometries also occurs in Goel [3, Lemma 2.1], in the analysis of critical Glauber dynamics. We use it for a different observable, the ratio of a transfer trace to a Perron power.

For $K\le K_c$ the first input implies $p_L(K,h)-p(K,h)\le C/L^3$ uniformly in real $h$, by taking $R=\lfloor L/4\rfloor$ and $a$ a sufficiently small fixed fraction of $R$. Monotonicity of the wired correlation gives $\delta_K\le\delta_{K_c}$. For a square transverse torus of side $L$ and $1\le k\le L$, use $R=\lfloor k/4\rfloor$ with the same ratio of patch to cube sizes. Equations (1) and (3) give

$$
 F_k\le C(L/k)^2.
 \tag{5}
$$

For bounded $k$ this follows from the dimension $2^{L^2}$. At $k=L$, (2) gives $-\log(\lambda_2/\lambda_1)\ge c/L$.

## 4. A lower bound from information between layers

**Theorem 4.** Under both inputs in Section 3, at $K_c,h=0$, the square periodic transfer matrix satisfies

$$
 \boxed{\qquad F_k\asymp(L/k)^2\quad(1\le k\le L),
 \qquad -\log(\lambda_2/\lambda_1)\asymp L^{-1}.\qquad}
 \tag{6}
$$

Consequently $p_L(K_c,0)-p(K_c,0)\asymp L^{-3}$.

**Proof.** Consider the stationary infinite cylinder with transverse side $L$. The law of its rows is the reversible Markov chain with one-step transition $T_{st}v_t/(\lambda_1 v_s)$ and stationary law $\pi_s=v_s^2$. This follows by sending the two temporal ends of a finite slab to infinity. Its spin means vanish by spin reversal. All constants below are independent of $L$ and $k$.

**A pair of patches.** For $1\le k\le c_0L$, let $X,Y$ be the spin sums on the same $k\times k$ square in layers 0 and $k$. We claim, for $c_0$ sufficiently small,

$$
 \mathbb E XY\ge c k^4 A_k,
 \qquad \mathbb E X^2=\mathbb E Y^2\le C k^4 A_k.
 \tag{7}
$$

Enclose both patches in a lifted lattice cube with a buffer of width comparable to $L$. For any two distinct sites on the patches, their infinite-lattice and cylinder pair expectations both lie between the free and plus-boundary pair expectations of this cube. For the lower comparison one can add bonds to the free cube by Griffiths' inequality and pass to the infinite limit. For the upper comparison use the zero-field FK representation with cluster weight two. Conditioning on all edges outside the cube induces a boundary partition dominated by full wiring. Connections through the exterior can be replaced by that wiring. The wired pair probability equals the plus-boundary spin pair expectation. This argument can first be taken on finite periodic cylinders and then passed to their limit.

By GHS the plus-state covariance is bounded by the free pair, since nonnegative boundary fields only decrease the covariance. The two plus means are $O(\sqrt{A_L})$ by the buffer and the second input. Thus the two geometries differ in their pairs by at most $CA_L$. Cross-patch distances in the maximum norm are $k$, so choosing $c_0$ small makes the error at most half the infinite pair. Within one patch, summing the upper bound costs $O(k^2 A_k)$ per starting site, using $d<2$ and counting planar shells. The diagonal term is covered since $k^2 A_k$ is bounded below. This proves (7).

With $k=\lfloor c_0 L\rfloor$, the normalized covariance of the two sums is at least a fixed positive constant. By the spectral representation of the Markov chain, it is at most $(\lambda_2/\lambda_1)^k$. Hence $-\log(\lambda_2/\lambda_1)\le C/L$. Together with Section 3 this proves the gap statement. In particular $F_m\ge\log(1+e^{-Cm/L})$, which suffices for the trace lower bound at $m$ comparable to $L$.

**Retained information.** For each pair of patches as in (7), write $U,V$ for their entire spin configurations. There is a fixed $\iota>0$ with $I(U;V)\ge\iota$, using natural logarithms. To see this, divide each sum by its standard deviation. The normalized fourth moments are at most three by the zero-field fourth-cumulant inequality, which also follows from GHS applied to a field on one patch. Clipping either normalized sum to $[-M,M]$ changes it by at most $\sqrt3/M$ in second norm. The clipped means remain zero by symmetry. For fixed sufficiently large $M$ the covariance stays uniformly positive by (7) and Cauchy–Schwarz. The product of the clipped sums is bounded by $M^2$, so the joint law has total variation distance bounded below from the product. Pinsker's inequality gives the assertion.

Choose a large integer $D$. For $k\le L/(8D)$ and $k\le c_0L$, select transverse $k\times k$ squares whose corners lie on a grid of step $4Dk$, using $\lfloor L/(4Dk)\rfloor$ choices per coordinate. They also have the prescribed separation across the periodic seam. Label their configurations in the two layers by $U_i,V_i$. All previous patches $U_{<i}$ lie outside the cube of radius $Dk$ about a corner of patch $i$. This cube lifts to the lattice. The separated odds input with the shell comparison in Section 3 gives

$$
 I(U_i;U_{<i})\le 2\delta_{K_c}(k,Dk)\le C D^{-\alpha}.
$$

Indeed, the probability of any assignment on patch $i$ conditioned on the previous patches is a mixture over the shell. Its ratio to the unconditional probability is bounded by $\exp(2\delta_{K_c}(k,Dk))$. Fix $D$ so that this cost is at most $\iota/2$. For the entire rows $R_0,R_k$, the chain rule for entropy and conditioning give

$$
 \begin{aligned}
 I(R_0;R_k)&\ge I((U_i)_i;(V_i)_i)\\
 &\ge \sum_i\big[I(U_i;V_i)-I(U_i;U_{<i})\big]
 \ge c(L/k)^2 .
 \end{aligned}
$$

The first inequality uses data processing. For the second, expand the entropy of the vector $U$ by the chain rule and bound each conditional entropy given $U_{<i}$ and the vector $V$ above by the entropy given $V_i$.

**Transfer trace.** The density of the two-row law with respect to $\pi\otimes\pi$ is $r(s,t)=(T^k)_{st}/(\lambda_1^k v_s v_t)$. Jensen's inequality under the joint law yields

$$
 I(R_0;R_k)\le\log\sum_{s,t}\pi_s\pi_t r(s,t)^2
 =\log\operatorname{Tr}[(T/\lambda_1)^{2k}]=F_{2k}.
 \tag{8}
$$

Since $F_k\ge F_{2k}$, this proves the trace lower bound for small $k/L$. The gap estimate treats the remaining fixed ratios, proving (6).

Finally the pressure of the torus exceeds the pressure of the corresponding infinite cylinder by $F_L/L^3$. The cylinder pressure is at least the bulk pressure. Indeed, at each finite length, extending both transverse periods by any integer factors decreases the pressure, by the same trace-power inequality as in Theorem 3. The resulting cylinders converge in pressure to the full lattice as the transverse widths diverge, by the surface-to-volume bound. This proves the lower pressure bound, completing the proof.

## 5. Counting low-lying transfer levels

**Corollary 5.** Under the hypotheses of Theorem 4 define the dimensionless energies and their counting function by

$$
 E_i=-L\log(\lambda_i/\lambda_1),\qquad
 N_L(E)=\#\{i:E_i\le E\}.
$$

There are constants $E_0,c_0,c,C>0$ such that

$$
 \boxed{\qquad c E^{2/3}\le \log N_L(E)\le C E^{2/3}
 \quad (E_0\le E\le c_0 L^3).\qquad}
 \tag{9}
$$

**Proof.** For $1\le k\le L$,

$$
 \log N_L(E)\le kE/L+F_k .
$$

Taking $k=\lceil LE^{-1/3}\rceil$ and using (6) gives the upper bound. For the lower bound take $m=\lceil B LE^{-1/3}\rceil$ with $B$ a fixed sufficiently large constant and $E_0$ chosen so $2m\le L$. Reduce $c_0$ if needed so the ceiling increases the scale by at most a factor two. Then

$$
 \sum_{E_i>E} e^{-2m E_i/L}
 \le \exp(F_m-mE/L)
 \le \exp\big[(C/B^2-B)E^{2/3}\big].
$$

Take $B^3>2C$. The whole sum is $\exp(F_{2m})\ge\exp(c' E^{2/3})$ by (6), with $c'>0$ depending on $B$. Subtracting the tail proves the lower bound after increasing $E_0$.

As a consequence, at criticality a relative operator-norm approximation to $T^L$ with error tolerance $e^{-E}$ needs and suffices to have rank $\exp(\Theta(E^{2/3}))$ in this range. Indeed the singular values relative to the top one are $e^{-E_i}$, and the optimal truncated spectral approximation keeps every level with $E_i<E$. For the lower estimate use $N_L(E/2)$ after doubling $E_0$. The same rank order holds for relative Frobenius error. Indeed $1\le\Vert(T/\lambda_1)^L\Vert_F^2=e^{F_{2L}}\le e^{F_L}=O(1)$, and the squared tail beyond $E_i>2E$ is at most $e^{-2E+F_L}$. Increasing the energy cutoff by a fixed constant suffices for the upper bound, and the operator-norm lower estimate applies with a constant shift in $E$. Reduce $c_0$ in the range if needed. This quantifies the number of modes. It does not give an efficient way to find them or to represent their vectors on the $2^{L^2}$ boundary states. The spectrum here belongs to the physical transfer matrix. It is distinct from the Strassen asymptotic spectrum and from the eigenvalues of a planar spin-pair matrix.

### Variable thickness

Let $r_\varepsilon(k)$ be the least rank for relative Frobenius error $\varepsilon\in(0,1)$ in $T^k$. Normalize by $\lambda_1^k$. The squared Frobenius norm is $e^{F_{2k}}$ while the largest singular value is one. The squared tail after $r$ terms is at most $e^{2F_k}/r$, since each omitted value is at most $e^{F_k}/r$ and their sum is at most $e^{F_k}$. The optimal truncated spectral approximation therefore gives the unconditional inequalities

$$
 (1-\varepsilon^2)e^{F_{2k}}\le r_\varepsilon(k)
 \le \left\lceil e^{2F_k-F_{2k}}/\varepsilon^2\right\rceil.
$$

Under the assumptions of Section 3, at criticality, for fixed tolerance and $k/L\to0$, $\log r_\varepsilon(k)\asymp (L/k)^2$. At thickness $L$ the rank stays bounded independently of the side. Thus a rank sufficient for a macroscopic slab can be exponentially inadequate for a single layer.

## 6. Exploratory calculation on small tori

The following floating-point calculation is independent of the conditional lattice estimates. Use $K=0.221654626$ as a numerical near-critical choice and $h=0$. The script `slab.py` uses NumPy and SciPy. It includes every eigenvalue with multiplicity. In units of $\exp(3KL^2)$ the transfer weights are

$$
 G_{st}=\exp\left[-K(w(s)+w(t))-2K\,d_H(s,t)\right],
$$

where $w$ counts in-layer disagreeing edges and $d_H$ is the Hamming distance. The group $H$ of translations and global spin flip acts by permutations commuting with $G$. In a character sector $\chi$, each orbit contributes one vector if the character is trivial on the stabilizer, zero otherwise. Indeed the normalized character projection of a representative $s$ of orbit size $m_s$ is $\sqrt{m_s}|H|^{-1}\sum_{g\in H}\chi(g)|gs\rangle$ in the former case. Between nonzero projected vectors the block entry is

$$
 \frac{\sqrt{m_s m_t}}{|H|}\sum_{g\in H}\chi(g)G_{s,gt}.
$$

Rotation and reflection symmetry of the square reduce the number of distinct momentum sectors to diagonalize. Including both flip parities leaves six blocks for $L=3$ and twelve for $L=4$. The largest dimensions are 32 and 2,108, respectively.

| $L$ | Full dimension | $p_L$ | $\log(\lambda_1)/L^2$ | $-L\log(\lambda_2/\lambda_1)$ | $F_L$ |
|---:|---:|---:|---:|---:|---:|
| 3 | 512 | 0.802821976550 | 0.793083226493 | 1.35317904 | 0.26294625 |
| 4 | 65,536 | 0.787933476847 | 0.783813741017 | 1.30267650 | 0.26366309 |

Minimum ranks for relative error in $T^L$ found by truncating the calculated spectrum are as follows.

| $\varepsilon$ | $L=3$ operator | $L=3$ Frobenius | $L=4$ operator | $L=4$ Frobenius |
|---:|---:|---:|---:|---:|
| $10^{-2}$ | 2 | 5 | 2 | 3 |
| $10^{-3}$ | 11 | 11 | 7 | 12 |
| $10^{-4}$ | 20 | 25 | 22 | 29 |
| $10^{-5}$ | 38 | 50 | 37 | 59 |
| $10^{-6}$ | 65 | 82 | 80 | 133 |

These numbers are exploratory, without rigorous rounding intervals. Two sizes at a fixed approximate coupling cannot determine a critical limit. The rank here concerns a single matrix split across a slab. It imposes no efficient tensor representation of the retained eigenvectors within either layer.

## Sources and scope

1. J. Ding, J. Song and R. Sun, [A new correlation inequality for Ising models with external fields](https://arxiv.org/abs/2107.09243), Theorem 1.1. Its uniformity in the background field allows the centering in Lemma 2.
2. T. C. Huang, [Construction of the three-dimensional Ising conformal field theory](https://hexagonmath.org/pdf/2612.02399v2), [Hexagon preprint v2](https://hexagonmath.org/2612.02399v2), posted 16 December 2026 (PDF dated 15 December), (3.9), (7.1), Theorems 14.4 and 14.8, §14.4.1 and Corollary 14.10. The comparison of conditional odds by a wired auxiliary spin in Lemma 2 is adapted from this work.
3. D. Goel, [Glauber Dynamics for the Critical 3D Ising Model Mixes in Polynomial Time](https://hexagonmath.org/pdf/2612.04548v1), preprint, §2, Lemma 2.1. This supplies a close precedent for lifting patches from a torus to an ordinary box.
4. R. B. Griffiths, C. A. Hurst and S. Sherman, [Concavity of magnetization of an Ising ferromagnet in a positive external field](https://doi.org/10.1063/1.1665211), J. Math. Phys. 11 (1970), 790–795. We use the field monotonicity of the covariance for the volume comparisons.
5. G. Grimmett, [The Random-Cluster Model](https://doi.org/10.1007/978-3-540-32891-9), Springer (2006), for the Ising coupling and the domain Markov property.

The estimates give scale laws and finite pressure bounds. They leave open convergence of $L^3(p_L-p)$, its possible universal amplitude after fixing the metric, and exact values for the critical coupling and spin exponent. No claim of priority is made.
