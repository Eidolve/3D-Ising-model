# The mixed Casimir force throughout the bounded magnetic window

At $K_c$ in the nearest-neighbour simple cubic ferromagnet take one aligned plus cap and one free cap. Let $u_q=F_{q+1}^{+0}-F_q^{+0}-p$ be the repulsive force in the conventions of [SlabBounds.md](SlabBounds.md). Denote the critical axial pair by $g(q)$ and set $h_q=(q^3\sqrt{g(q)})^{-1}$. For every fixed $H<\infty$ and all sufficiently large $q$,
$$
 \boxed{\qquad W_q:=\sum_{j\ge q}u_j\asymp_H q^{-2},\qquad
 u_q\asymp_H q^{-3}\qquad(0\le h\le H h_q).\qquad} \tag{1}
$$
The area limit is taken first. This includes $h=0$, where a comparison by removing the exterior field gives no lower bound. The corresponding estimates at strictly positive field in the massive limit are in [FilmMass.md, Section 5](FilmMass.md).

Use the critical bulk pair and plus-shell estimates of [FreeGap.md, (1)](FreeGap.md) and the following conditional odds consequence. In any finite free subgraph with arbitrary site fields and earlier pins, the conditional probability of an assignment on a patch of diameter at most $b$ varies by a factor $\exp(\pm C_a)$ when spins beyond distance $a b$ from the patch are changed. For each fixed $a>0$ the constant is finite, and $C_a\to0$ as $a\to\infty$. This follows from [Odds.md, (2)](Odds.md) under the same bulk hypotheses. No numerical exponent for this modulus is needed.

## 1. Two cuts reduce to one by conditioning on the plane

In a free transverse section of side $L$ and area $A=L^2$, take the central layer of a slab $-N,\ldots,N$, where $N>q$. Denote three laws on this layer by

* $P$ for the intact slab,
* $Q$ with the bonds between heights $q$ and $q+1$ deleted,
* $S$ with their reflections at heights $-q,-q-1$ deleted as well.

The one-sided weights multiply at a fixed layer configuration. Therefore $S\propto Q^2/P$ pointwise. For **any** subset $B$ of the layer, after fixing every other layer spin to a common assignment, the three conditional laws $p_B,r_B,s_B$ on $B$ satisfy
$$
 s_B=\frac{r_B^2/p_B}{\sum r_B^2/p_B}. \tag{2}
$$
This identity need not survive marginalization over unobserved spins elsewhere on the layer.

The ratio $P/Q$ is largest at the all-plus configuration. Indeed, at fixed layer configuration it is proportional to the expectation in the cut system of $\exp(K_c\sum_{xy\ \rm deleted}\sigma_x\sigma_y)$. Only the upper side and its disconnected continuation enter this expectation. The first upper layer has fields $h+K_c\sigma_x$. Replacing the fixed central spins by plus dominates the absolute values of all these fields. Each spin product has expectation bounded in absolute value by its expectation in the plus comparison system. For a direct proof take independent copies at the larger and original fields. Condition on the set where the two spins disagree. On each of that set and its complement the larger-field copy has doubled ferromagnetic couplings and nonnegative difference or sum fields, with no edges remaining between the sets. The sum and difference of the two product expectations are thus nonnegative by Griffiths. The exponential of the restored bonds expands with nonnegative spin coefficients, proving the maximum claim.

Consequently the relative entropy satisfies
$$
 D(P\Vert Q)\le\log\frac{P(+)}{Q(+)},\qquad
 \lim_{N\to\infty}\lim_{L\to\infty}\frac1A\log\frac{P(+)}{Q(+)}
 =W_q. \tag{3}
$$
For the limit, fixing the layer to plus factors the two sides. At fixed $N$ the area limit of the log ratio per site is
$F_N^{+0}-F_q^{+0}+F_{N+q+1}^{00}-F_{2N+1}^{00}$
as in [FilmMass.md, Section 5](FilmMass.md). This equals $\sum_{j=q}^{N-1}u_j+\sum_{j=N+q+1}^{2N}e_j^0$. The second sum vanishes by the uniform critical upper bound.

## 2. An observable separating the intact law from the double cut

Let $r=Dq$ with a fixed integer $D$ to be selected. In a central square of side $r$ form
$$
 X=\frac{\sum_x\sigma_x}{r^2\sqrt{g(r)}}.
$$
For $0\le h\le h_r$, in the infinite lattice $\operatorname{Var} X\ge c>0$ independently of $D$ by [FreeGap.md, (11)](FreeGap.md) at scale $r$. In the infinite transverse free slab of thickness $2q+1$, GHS and [FreeGap.md, (2)](FreeGap.md) imply
$$
 \operatorname{Var} X\le C\frac{q^2g(q)}{r^2g(r)}
 \le C'D^{p_+-2}.
$$
Fix $D$ large enough to make this at most $c/8$.

For $h_r\le h\le H h_q$, use the mean of the same statistic. By [FreeGap.md, (12)](FreeGap.md) at slab thickness $2q+1$ the mean difference obeys
$$
 E_{\rm bulk}X-E_{\rm slab}X
 \ge c_H h q^3 g(q)/\sqrt{g(r)}
 \ge c_{H,D}>0.
$$
Here $h_q/h_{2q+1}$ stays bounded and $r=Dq$ with $D$ fixed. In particular the smaller threshold $h_r$ in this display does not go to zero relative to $h_q$ as $q$ increases.

Throughout the whole window both means are uniformly bounded, by Griffiths and [FreeGap.md, (9)](FreeGap.md) at $q$. For either law the centred statistic has moment generating function bounded by $\exp(Ct^2)$ at real $t$, by integrating the variance twice. At every tilt the variance is bounded by the zero-field one by [Ding–Song–Sun, Corollary 1.3](https://arxiv.org/pdf/2107.09243#page=2), and $p_+<2$ bounds the normalized zero-field plane variance by summing over lattice rings. Thus for a sufficiently large fixed $b$, the clipped statistic $Y=\max(-b,\min(b,X))$ has variances or means differing by a fixed positive constant according to the two ranges.

Let $B$ be a concentric square of radius $M r$ in the central layer. Take $M$ a large fixed integer, $N>2Mr$ and the square far from the transverse sides. Even after conditioning the entire rest of the central layer to **any** fixed signs, the corresponding difference between $p_B$ and $s_B$ remains bounded below by a positive constant. Indeed condition on the outer neighbours of the surrounding cube of radius $Mr-1$, clipped to the surviving slab for the double cut, where only the lateral shell is needed. The neighbouring shell and the square of side $r$ have separation at least $(M-2)r$. By conditional odds all interior square laws obtained by varying the shell are close to each other in total variation as $M$ grows. Each reference infinite-volume marginal and each conditioned marginal is a mixture of these same laws for its geometry. The two bounded moments of $Y$ can therefore be compared uniformly. In particular
$$
 \|p_B-s_B\|_{\rm TV}\ge c_1>0. \tag{4}
$$

## 3. A positive entropy cost in every separated square

Fix all central spins outside $B$ as above. If the layers at $\pm q$ are fixed too, the law on $B$ is common to the intact and singly cut systems by nearest-neighbour separation. The odds estimate allows comparison between any two assignments on these layers even with the central pins retained. Their distance to $B$ is $q$ and its diameter is a fixed multiple of $q$. Averaging gives
$$
 C_*^{-1}\le r_B/p_B\le C_*,
$$
uniformly in all sizes and pins, with $C_*$ depending on the fixed $M,D$. Write $z=r_B/p_B$. Since $E_{p_B}z^2\ge1$, (2) gives
$$
 \|s_B-p_B\|_{\rm TV}
 \le E_{p_B}|z^2-1|
 \le 2(C_*+1)\,\|r_B-p_B\|_{\rm TV}.
$$
Hence (4) also separates $p_B,r_B$ by a constant $c_2>0$.

Pack the central plane with squares $B$ at mutual distances at least $JMr$, away from the lateral edges by $2Mr$. Reveal all spins off these squares first, then reveal one square at a time. At each step condition on a common earlier history. Fixing the unrevealed **other** squares to any signs changes the current conditional laws under $P$ and $Q$ by total variation less than $c_2/4$ each for $J$ sufficiently large, by conditional odds with the earlier pins retained. Thus the actual step has conditional total variation at least $c_2/2$. This is the step that permits use of (2) in a chain of observations.

Pinsker's inequality and the relative entropy chain rule now give $D(P\Vert Q)\ge c_3 A/q^2$ for large $L$ since there are at least $c_4 A/q^2$ squares. By (3), $W_q\ge c_3 q^{-2}$ uniformly for $0\le h\le H h_q$.

The sum identity and GHS in [SlabBounds.md](SlabBounds.md) give $2W_j\le\Delta_j(h)\le\Delta_j(0)\le Cj^{-2}$ at **all** nonnegative fields. Choose a fixed integer $B_0$ large enough that $W_{B_0q}\le W_q/2$ throughout the requested window. Monotonicity gives
$$
 u_q\ge\frac{W_q-W_{B_0q}}{(B_0-1)q}\ge c_H q^{-3}.
$$
The upper bound follows from the same tail estimate at half the thickness. This proves (1).

## 4. Resolving one missing half-space from a single layer

The proof also quantifies how well an observer of the layer can distinguish no cut, one cut and two cuts. For **every pair** $U,V$ of distinct laws among $P,Q,S$ in either order, and any fixed order $\alpha>0$, including KL at $\alpha=1$ and the maximum log ratio at $\alpha=\infty$, the Rényi divergence satisfies
$$
 D_\alpha(U\Vert V)\asymp_{\alpha,H} L^2/q^2
 \qquad (N\ge C_H q,\ L\ge C_H q,\ 0\le h\le Hh_q).
$$
Indeed (2) read backwards gives $p_B\propto r_B^2/s_B$, again with bounded ratios. Thus all three pairs have conditional total variation bounded below at the separated square steps. For any fixed $0<\alpha<1$, each such conditional pair has $\sum_i u_i^\alpha v_i^{1-\alpha}\le1-c_\alpha$. To see this merge the outcomes into the event attaining total variation and its complement, using Hölder and then compactness of the two separated binary laws. Summing the successive conditional products in reverse order gives a bound $\exp(-c_\alpha' L^2/q^2)$ for the full sum. This proves the lower bound for $\alpha<1$, and monotonicity in the order gives the others. For the upper bound reveal the entire plane in $O(L^2/q^2)$ adjacent squares of side at most $q$. At each step fix the two layers at heights $\pm q$ to obtain a common conditional law across geometries. The bounded odds estimate under earlier pins and averaging over those layers give bounded conditional log ratios. Summing proves the upper bound even at infinite order.
